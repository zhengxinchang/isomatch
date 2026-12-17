use crate::IndexArgs;
use crate::core::ptir::PTIR;
use crate::header::{IsomHeader, IsomRecord};
use crate::index::run_index;
use crate::merge::grouped_ptirs::{GroupedPTIR, write_gene_block};
use crate::merge::policy::MergePolicyUsed;
use crate::merge::policy::merge_tx_cluster;
use crate::region::{RegionDb, RegionType};
use crate::utils::OutputCleanup;
use crate::utils::check_index_ready;
use crate::utils::greetings2;
use crate::utils::print_json_block;
use crate::utils::require_file;
use crate::utils::save_json_block;
use crate::utils::warn_missing_seqids;
use crate::{MergeArgs, traits::ArgValidate};
use libgtf::gtf::Strand;
use libgtf::index::{ChromBlockReader, IndexReader, TxBase};

use ids::assign_global_ids;
use serde::Serialize;
use std::io::Write;
use std::io::{BufRead, BufReader, BufWriter};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;
use std::{
    collections::{BTreeMap, HashSet},
    fs::{self, File},
};

pub mod grouped_ptirs;
pub mod ids;
pub mod merge_error;
pub mod policy;
use anyhow::Context;
use anyhow::Result as AnyResult;
use anyhow::anyhow;
use flate2::Compression;
use flate2::write::GzEncoder;
use log::{error, info};
use merge_error::MergeError;
use rustc_hash::FxHashMap;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

impl ArgValidate for MergeArgs {
    fn validate(&self) {
        let mut error_msg = String::new();
        let mut has_error = false;

        require_file(
            "Reference FASTA",
            &self.ref_fa,
            &mut error_msg,
            &mut has_error,
        );

        let mut ref_fai = self.ref_fa.clone();
        ref_fai.add_extension("fai");
        require_file(
            "Reference FASTA index",
            &ref_fai,
            &mut error_msg,
            &mut has_error,
        );

        for input in &self.inputs {
            require_file("Input GTF", input, &mut error_msg, &mut has_error);
        }

        if let Some(guide_tss) = &self.guide_tss {
            require_file("TSS BED", guide_tss, &mut error_msg, &mut has_error);
        }

        if let Some(guide_tes) = &self.guide_tes {
            require_file("TES BED", guide_tes, &mut error_msg, &mut has_error);
        }

        if let Some(chrmap) = &self.chrmap {
            require_file("Chromosome map", chrmap, &mut error_msg, &mut has_error);
        }

        if has_error {
            error!("Error validating arguments: {}", error_msg);
            std::process::exit(1);
        }
    }
}

pub fn run_merge(args: MergeArgs) -> AnyResult<()> {
    if !args.quiet {
        greetings2(&args);
    }
    // open all files (isomx) into a vec
    args.validate();

    let mut param_path = args.out.clone();
    param_path.add_extension("merged_params.json");
    save_json_block(&param_path, &args)?;

    let n_inputs = args.inputs.len();
    let input_file_names = input_file_name_bytes(&args.inputs);
    if !args.quiet {
        info!("Loading {n_inputs} gtf(s)");
    }
    // auto indexing (logged even with --quiet)
    info!(
        "Checking input GTF indexes; missing/corrupted/outdated indexes will be created automatically."
    );

    // index each distinct GTF once, so two threads never write the same index
    let mut gtfs: Vec<&PathBuf> = Vec::new();
    for gtf in &args.inputs {
        if !gtfs.contains(&gtf) {
            gtfs.push(gtf);
        }
    }
    run_parallel(
        gtfs.len(),
        args.threads,
        || Ok(()),
        |_, gtf_idx| {
            let gtf = gtfs[gtf_idx];
            if !check_index_ready(gtf) {
                info!("Indexing {}", gtf.display());
                let mut index_args = IndexArgs {
                    input: gtf.clone(),
                    ref_fa: args.ref_fa.clone(),
                    seqfa: None,
                    out: None,
                    skip_missing_ref_chr: args.skip_missing_ref_chr,
                    index_buckets: args.index_buckets,
                    quiet: true,
                };
                run_index(&mut index_args)
                    .with_context(|| format!("Can not index GTF: {}", gtf.display()))?;
            }
            Ok(())
        },
    )?;

    let mut stats = MergeStats {
        source_files: n_inputs as u32,
        ..MergeStats::default()
    };

    let mut gtf_out_path = args.out.clone();
    gtf_out_path.add_extension("merged.gtf.gz");

    let mut merge_info_path = args.out.clone();
    merge_info_path.add_extension("merged_info.json");

    let mut present_absent_path = args.out.clone();
    present_absent_path.add_extension("present_absent.tsv.gz");

    let fhs = open_index_readers(&args.inputs)?;
    for reader in &fhs {
        if !reader.missing_seqids().is_empty() {
            warn_missing_seqids(reader);
        }
    }

    if !args.quiet {
        info!("Loading chromosome names");
    }
    // collect all chromsome from all files and build a unique list
    let mut chrom_names = Vec::new();
    let mut seen_chroms = HashSet::new();
    for reader in &fhs {
        for chrom_name in reader.chromosome_names() {
            if seen_chroms.insert(chrom_name.clone()) {
                chrom_names.push(chrom_name.clone());
            }
        }
    }
    // each merge thread opens its own readers
    drop(fhs);

    // load the guide files if provided

    let guide_tss_index = if let Some(tss_p) = args.guide_tss.clone() {
        Some(RegionDb::from_bed_path(
            tss_p,
            RegionType::Tss,
            &args.chrmap,
        )?)
    } else {
        None
    };

    let guide_tes_index = if let Some(tes_p) = args.guide_tes.clone() {
        Some(RegionDb::from_bed_path(
            tes_p,
            RegionType::Tes,
            &args.chrmap,
        )?)
    } else {
        None
    };

    let f = File::create(&gtf_out_path)?;
    let mut bufwriter = BufWriter::new(GzEncoder::new(f, Compression::default()));
    add_output_header(&mut bufwriter, &args)?;

    let track_out_path = PathBuf::from(format!("{}.track.tsv.gz", args.out.display()));
    let track_f = File::create(&track_out_path)?;
    let mut track_bufwriter = BufWriter::new(GzEncoder::new(track_f, Compression::default()));
    writeln!(
        track_bufwriter,
        "merged_tx_id\tmerged_gene_id\tmerged_start\tmerged_end\tmerged_strand\tmerged_exon_num\tjunction_policy\ttss_policy\ttes_policy\tsrc_tx_count_in_merged_group\tsrc_tx_id\tsrc_gene_id\ttotal_donor_diff\ttotal_acceptor_diff\tjunction_diff\tsrc_file_name"
    )?;

    // init present_absent writer
    let f = File::create(&present_absent_path)?;
    let mut present_absent_writer = BufWriter::new(GzEncoder::new(f, Compression::default()));
    present_absent_writer.write_all(
        b"merged_tx_id\tmerged_gene_id\tmerged_exon_num\tsrc_tx_count_in_merged_group",
    )?;
    for input_file_name in &input_file_names {
        present_absent_writer.write_all(b"\t")?;
        present_absent_writer.write_all(input_file_name)?;
    }
    present_absent_writer.write_all(b"\n")?;

    // per-chromosome intermediate files; removed on success and on error
    let mut tmp_dir = args.out.clone();
    tmp_dir.add_extension("merge_tmp");
    fs::create_dir(&tmp_dir).with_context(|| {
        format!(
            "Can not create temporary directory {}; remove it if it is left over from an earlier run",
            tmp_dir.display()
        )
    })?;
    let mut tmp_cleanup = OutputCleanup::new();
    tmp_cleanup.track_dir(tmp_dir.clone());

    // merge chromosomes in parallel, each with local gene/tx IDs starting from 1
    let chrom_results = run_parallel(
        chrom_names.len(),
        args.threads,
        || open_index_readers(&args.inputs),
        |readers, chrom_idx| {
            merge_one_chrom(
                chrom_idx,
                &chrom_names[chrom_idx],
                readers,
                &tmp_dir,
                &args,
                &input_file_names,
                &guide_tss_index,
                &guide_tes_index,
            )
        },
    )?;

    // concatenate in chromosome order, shifting local IDs by the counts of earlier chromosomes
    let mut gene_offset = 0u32;
    let mut tx_offset = 0u32;
    for (chrom_idx, chrom_result) in chrom_results.into_iter().enumerate() {
        for (ext, writer) in [
            ("gtf", &mut bufwriter),
            ("track", &mut track_bufwriter),
            ("pa", &mut present_absent_writer),
        ] {
            let tmp_path = chrom_tmp_path(&tmp_dir, chrom_idx, ext);
            let reader = BufReader::new(File::open(&tmp_path)?);
            restore_ids(reader, writer, gene_offset, tx_offset)
                .with_context(|| format!("Can not read {}", tmp_path.display()))?;
        }
        gene_offset += chrom_result.n_genes;
        tx_offset += chrom_result.n_txs;
        stats.absorb(chrom_result.stats);
    }

    finish_gz(bufwriter)?;
    finish_gz(track_bufwriter)?;
    finish_gz(present_absent_writer)?;

    stats.finalize();
    if !args.quiet {
        print_json_block("Merge summary", &stats);
        info!("Output file saved to: {}", gtf_out_path.to_string_lossy());
        info!("Track file saved to: {}", track_out_path.to_string_lossy());
        info!(
            "Present/absent matrix saved to: {}",
            present_absent_path.to_string_lossy()
        );
    }

    let mut merge_info_writer = File::create(&merge_info_path)?;

    let msg = serde_json::to_string_pretty(&stats)?;

    merge_info_writer.write_all(msg.as_bytes())?;
    merge_info_writer.flush()?;

    if !args.quiet {
        info!("Finished!");
    }
    Ok(())
}

/// Run `task(state, idx)` for idx in 0..n_tasks on up to `threads` threads; each thread
/// builds its own `state` with `init`. Results come back in task order. After a failure,
/// threads take no new tasks; the error is returned once all threads have finished.
fn run_parallel<S, T, I, F>(n_tasks: usize, threads: usize, init: I, task: F) -> AnyResult<Vec<T>>
where
    T: Send,
    I: Fn() -> AnyResult<S> + Sync,
    F: Fn(&mut S, usize) -> AnyResult<T> + Sync,
{
    let next_task = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let worker = || -> AnyResult<Vec<(usize, T)>> {
        let mut state = init()?;
        let mut done = Vec::new();
        while !failed.load(Ordering::Relaxed) {
            let idx = next_task.fetch_add(1, Ordering::Relaxed);
            if idx >= n_tasks {
                break;
            }
            done.push((idx, task(&mut state, idx)?));
        }
        Ok(done)
    };

    let per_worker: Vec<AnyResult<Vec<(usize, T)>>> = thread::scope(|scope| {
        let handles: Vec<_> = (0..threads.min(n_tasks))
            .map(|_| {
                scope.spawn(|| {
                    let result = worker();
                    if result.is_err() {
                        failed.store(true, Ordering::Relaxed);
                    }
                    result
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| {
                handle
                    .join()
                    .unwrap_or_else(|p| std::panic::resume_unwind(p))
            })
            .collect()
    });

    let mut results: Vec<Option<T>> = (0..n_tasks).map(|_| None).collect();
    for worker_result in per_worker {
        for (idx, value) in worker_result? {
            results[idx] = Some(value);
        }
    }
    Ok(results
        .into_iter()
        .map(|value| value.expect("every task runs when no thread fails"))
        .collect())
}

fn open_index_readers(inputs: &[PathBuf]) -> AnyResult<Vec<IndexReader>> {
    let mut fhs: Vec<IndexReader> = Vec::with_capacity(inputs.len());
    for (file_id, input_path) in inputs.iter().enumerate() {
        let mut index_path = input_path.clone();
        index_path.add_extension("isomx");

        let f = File::open(&index_path)
            .with_context(|| format!("Can not open index: {}", index_path.display()))?;

        let reader = match IndexReader::open(f, file_id) {
            Ok(reader) => reader,
            Err(e) => {
                return Err(anyhow!(
                    "Can not load index {}: {}, please rebuild the index.",
                    index_path.display(),
                    e
                ));
            }
        };

        fhs.push(reader);
    }
    Ok(fhs)
}

fn chrom_tmp_path(tmp_dir: &Path, chrom_idx: usize, ext: &str) -> PathBuf {
    tmp_dir.join(format!("{chrom_idx}.{ext}"))
}

fn finish_gz(writer: BufWriter<GzEncoder<File>>) -> std::io::Result<()> {
    writer
        .into_inner()
        .map_err(std::io::IntoInnerError::into_error)?
        .finish()?;
    Ok(())
}

struct ChromResult {
    n_genes: u32,
    n_txs: u32,
    stats: MergeStats,
}

/// Merge one chromosome into `<tmp_dir>/<chrom_idx>.{gtf,track,pa}`, with gene/tx IDs
/// written as local-ID placeholders (see `restore_ids`).
#[allow(clippy::too_many_arguments)]
fn merge_one_chrom(
    chrom_idx: usize,
    chrom_name: &str,
    fhs: &mut [IndexReader],
    tmp_dir: &Path,
    args: &MergeArgs,
    input_file_names: &[Vec<u8>],
    guide_tss_index: &Option<RegionDb>,
    guide_tes_index: &Option<RegionDb>,
) -> AnyResult<ChromResult> {
    if !args.quiet {
        info!("Merging chromosome {}", chrom_name);
    }
    let tmp_writer = |ext: &str| -> std::io::Result<BufWriter<File>> {
        Ok(BufWriter::new(File::create(chrom_tmp_path(
            tmp_dir, chrom_idx, ext,
        ))?))
    };
    let mut bufwriter = tmp_writer("gtf")?;
    let mut track_bufwriter = tmp_writer("track")?;
    let mut present_absent_writer = tmp_writer("pa")?;

    let mut stats = MergeStats::default();
    let mut global_gene_id = 0u32;
    let mut global_tx_id = 0u32;

    let mut chrom_block_readers: Vec<ChromBlockReader> = Vec::new();
    for reader in fhs.iter_mut() {
        if !reader.contains_chromosome(chrom_name) {
            continue;
        }
        chrom_block_readers.push(reader.get_chromosome_reader(chrom_name)?);
    }

    // k-way merge, build super cluster

    let mut kway_merger = KwayMerger::new(chrom_block_readers)?;

    let mut super_cluster: Vec<PTIR> = Vec::new();

    if let Some(first_ptir) = kway_merger.try_next()? {
        let mut cluster_max_end = first_ptir.end;
        super_cluster.push(first_ptir);

        while let Some(ptir) = kway_merger.try_next()? {
            if ptir.start <= cluster_max_end {
                cluster_max_end = cluster_max_end.max(ptir.end);
                super_cluster.push(ptir);
                continue;
            }

            process_super_cluster(
                chrom_name,
                &mut super_cluster,
                &mut global_gene_id,
                &mut global_tx_id,
                &mut stats,
                args,
                input_file_names,
                &mut bufwriter,
                &mut track_bufwriter,
                &mut present_absent_writer,
                guide_tss_index,
                guide_tes_index,
            )?;

            super_cluster.clear();
            cluster_max_end = ptir.end;
            super_cluster.push(ptir);
        }

        // process the last super cluster
        process_super_cluster(
            chrom_name,
            &mut super_cluster,
            &mut global_gene_id,
            &mut global_tx_id,
            &mut stats,
            args,
            input_file_names,
            &mut bufwriter,
            &mut track_bufwriter,
            &mut present_absent_writer,
            guide_tss_index,
            guide_tes_index,
        )?;
    }

    // flush explicitly: a write error at drop would be silently lost
    bufwriter.flush()?;
    track_bufwriter.flush()?;
    present_absent_writer.flush()?;

    Ok(ChromResult {
        n_genes: global_gene_id,
        n_txs: global_tx_id,
        stats,
    })
}

/// Copy `reader` to `writer`, replacing each ID placeholder `\0G<n>\0` / `\0T<n>\0`
/// (written by `write_gene_block` / `write_gtf_block`) with `n + gene_offset` / `n + tx_offset`.
/// NUL never occurs in GTF text, so source IDs such as `ISOMT_1` in ISOM_SRC are left untouched.
pub(crate) fn restore_ids(
    mut reader: impl BufRead,
    writer: &mut dyn Write,
    gene_offset: u32,
    tx_offset: u32,
) -> std::io::Result<()> {
    let invalid = |msg: String| std::io::Error::new(std::io::ErrorKind::InvalidData, msg);
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if reader.read_until(0, &mut buf)? == 0 {
            return Ok(());
        }
        let Some((&0, text)) = buf.split_last() else {
            // tail without a placeholder
            return writer.write_all(&buf);
        };
        writer.write_all(text)?;

        buf.clear();
        reader.read_until(0, &mut buf)?;
        let Some((&0, marker)) = buf.split_last() else {
            return Err(invalid("truncated ID placeholder".to_string()));
        };
        let (offset, digits) = match marker.split_first() {
            Some((b'G', digits)) => (gene_offset, digits),
            Some((b'T', digits)) => (tx_offset, digits),
            _ => {
                return Err(invalid(format!(
                    "invalid ID placeholder: {:?}",
                    String::from_utf8_lossy(marker)
                )));
            }
        };
        let id = std::str::from_utf8(digits)
            .ok()
            .and_then(|digits| digits.parse::<u32>().ok())
            .and_then(|id| id.checked_add(offset))
            .ok_or_else(|| {
                invalid(format!(
                    "invalid ID placeholder: {:?}",
                    String::from_utf8_lossy(marker)
                ))
            })?;
        write!(writer, "{id}")?;
    }
}

#[allow(clippy::too_many_arguments)]
pub fn process_super_cluster(
    chrom_name: &str,
    super_cluster: &mut [PTIR],
    global_gene_id: &mut u32,
    global_tx_id: &mut u32,
    stats: &mut MergeStats,
    args: &MergeArgs,
    input_file_names: &[Vec<u8>],
    bufwriter: &mut dyn Write,
    track_bufwriter: &mut dyn Write,
    present_absent_writer: &mut dyn Write,
    guide_tss: &Option<RegionDb>,
    guide_tes: &Option<RegionDb>,
) -> Result<(), MergeError> {
    // println!("super cluster size {}", super_cluster.len());
    // *global_scluster_id += 1;
    stats.observe_source_txs(super_cluster.len());
    // build junc cluster
    // cluter has same strand and junction number, which is the merge unit
    let mut clusters: std::collections::HashMap<
        (Strand, u16),
        Vec<usize>,
        rustc_hash::FxBuildHasher,
    > = FxHashMap::default();
    for (ptir_idx, ptir) in super_cluster.iter().enumerate() {
        let key: (Strand, u16) = (ptir.strand, ptir.n_exons);
        let cluster = clusters.entry(key).or_default();
        cluster.push(ptir_idx);
    }

    // make sure clusters are sorted by strand and then n_exon(desending).
    // then when a cluster has small exon, it can get next
    let mut cluster_items: Vec<_> = clusters.iter().collect();
    cluster_items.sort_by_key(|((strand, n_exons), _)| (*strand, std::cmp::Reverse(*n_exons)));

    // collect all grouped_ptirs

    let mut all_grouped_ptirs: Vec<GroupedPTIR> = Vec::new();

    // process each junc cluster
    for ((strand, n_exons), sclu_idxs) in cluster_items {
        let grpptirs = merge_tx_cluster(
            chrom_name,
            *n_exons,
            *strand,
            sclu_idxs,
            super_cluster,
            args,
            guide_tss,
            guide_tes,
        )?;

        for grpptir in grpptirs {
            all_grouped_ptirs.push(grpptir);
        }
    }

    assign_global_ids(&mut all_grouped_ptirs, global_gene_id, global_tx_id, args);

    // order genes by (strand, gene span), keeping transcripts of one gene contiguous
    let mut gene_spans: FxHashMap<u32, (u32, u32)> = FxHashMap::default();
    for grp in &all_grouped_ptirs {
        let span = gene_spans
            .entry(grp.gene_id())
            .or_insert((grp.start(), grp.end()));
        span.0 = span.0.min(grp.start());
        span.1 = span.1.max(grp.end());
    }
    all_grouped_ptirs.sort_by_key(|grp| {
        let (gene_start, gene_end) = gene_spans[&grp.gene_id()];
        (
            grp.strand(),
            gene_start,
            gene_end,
            grp.gene_id(),
            grp.start(),
            grp.end(),
        )
    });

    for gene_grps in all_grouped_ptirs.chunk_by(|left, right| left.gene_id() == right.gene_id()) {
        write_gene_block(
            chrom_name,
            gene_grps,
            super_cluster,
            bufwriter,
            track_bufwriter,
            present_absent_writer,
            input_file_names,
            args,
            stats,
        )?;
    }

    Ok(())
}

pub struct KwayMerger {
    readers: Vec<ChromBlockReader>,
    heap: BinaryHeap<Reverse<(TxBase, usize, usize)>>,
}

impl KwayMerger {
    fn new(mut readers: Vec<ChromBlockReader>) -> Result<Self, MergeError> {
        let mut heap: BinaryHeap<Reverse<(TxBase, usize, usize)>> = BinaryHeap::new();

        for (idx, reader) in readers.iter_mut().enumerate() {
            let file_id = reader.file_id();
            if let Some(tx_base) = reader.next_record()? {
                heap.push(Reverse((tx_base, file_id, idx)));
            }
        }

        Ok(Self { readers, heap })
    }

    fn try_next(&mut self) -> Result<Option<PTIR>, MergeError> {
        let Some(Reverse((tx_base, _file_id, vec_idx))) = self.heap.pop() else {
            return Ok(None);
        };

        let (next_tx_base, file_id) = {
            let state = &mut self.readers[vec_idx];
            (state.next_record()?, state.file_id())
        };

        if let Some(next_tx_base) = next_tx_base {
            self.heap.push(Reverse((next_tx_base, file_id, vec_idx)));
        }

        let ptir = PTIR::from_tx_base(
            tx_base,
            file_id,
            self.readers[vec_idx].junction_pool(),
            self.readers[vec_idx].splice_site_pool(),
            self.readers[vec_idx].string_pool(),
        );

        Ok(Some(ptir))
    }
}

fn input_file_name_bytes(inputs: &[PathBuf]) -> Vec<Vec<u8>> {
    inputs
        .iter()
        .map(|input| {
            let file_name = input.file_name().unwrap_or_else(|| input.as_os_str());
            os_str_bytes(file_name)
        })
        .collect()
}

#[cfg(unix)]
fn os_str_bytes(value: &std::ffi::OsStr) -> Vec<u8> {
    use std::os::unix::ffi::OsStrExt;

    value.as_bytes().to_vec()
}

#[cfg(not(unix))]
fn os_str_bytes(value: &std::ffi::OsStr) -> Vec<u8> {
    value.to_string_lossy().as_bytes().to_vec()
}

const MERGE_FORMATS: &[(&str, &str)] = &[
    ("ISOM_EXONS", "number of exons for this transcript"),
    (
        "ISOM_TX_CNT",
        "number of merged transcripts in this gene; written on gene lines only",
    ),
    (
        "ISOM_COUNT",
        "number of source transcripts merged into this output transcript",
    ),
    (
        "ISOM_SAMPLE_CNT",
        "number of input samples represented in this output transcript",
    ),
    (
        "ISOM_SAMPLE_FREQ",
        "fraction of input samples represented in this output transcript",
    ),
    (
        "ISOM_SRC",
        "vertical line separated source transcript records in the form S#:tx_id:gene_id:start:end:tx_type:donor_diff:acceptor_diff:(junction_number,left_offset,right_offset),(junction_number,left_offset,right_offset)... Only junctions with coordinate differences will be shown.",
    ),
    (
        "ISOM_REPR_POLICY",
        "representative selection policies recorded as SJ_POLICY:TSS_POLICY:TES_POLICY, with NA for non-applicable fields",
    ),
];

pub fn add_output_header(bufwriter: &mut dyn Write, args: &MergeArgs) -> AnyResult<()> {
    let mut header = IsomHeader::default();
    header.ensure_version();
    for (idx, input) in args.inputs.iter().enumerate() {
        header.push(IsomRecord::new(
            "SAMPLE",
            &[
                ("id", &format!("S{}", idx + 1)),
                ("input", &input.to_string_lossy()),
            ],
        ));
    }
    for (id, desc) in MERGE_FORMATS {
        if *id == "ISOM_SRC" && args.chop {
            continue;
        }
        header.set_format(id, desc);
    }
    header.push_command();
    header.write(bufwriter)?;

    Ok(())
}

#[derive(Debug, Default, Serialize)]
pub struct MergeStats {
    pub source_files: u32,
    pub total_tx_cnt: u32,
    pub merged_tx_cnt: u32,
    pub merged_multi_exons_tx_cnt: u32,
    pub merged_mono_exon_tx_cnt: u32,
    pub tss_guide_cnt: u32,
    pub tss_guide_pct: f64,
    pub tes_guide_cnt: u32,
    pub tes_guide_pct: f64,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub source_tx_cnt_per_merged_tx: BTreeMap<u32, u32>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub sample_cnt_per_merged_tx: BTreeMap<u32, u32>,
}

impl MergeStats {
    fn observe_source_txs(&mut self, tx_count: usize) {
        self.total_tx_cnt += tx_count as u32;
    }

    fn observe_merged_tx(&mut self, grpptir: &GroupedPTIR) {
        self.merged_tx_cnt += 1;

        if grpptir.n_exon() <= 1 {
            self.merged_mono_exon_tx_cnt += 1;
        } else {
            self.merged_multi_exons_tx_cnt += 1;
        }

        if matches!(grpptir.used_tss_policy(), MergePolicyUsed::Guide(_)) {
            self.tss_guide_cnt += 1;
        }

        if matches!(grpptir.used_tes_policy(), MergePolicyUsed::Guide(_)) {
            self.tes_guide_cnt += 1;
        }

        *self
            .source_tx_cnt_per_merged_tx
            .entry(grpptir.total_count())
            .or_insert(0) += 1;
    }

    fn observe_merged_sample_cnt(&mut self, sample_count: usize) {
        *self
            .sample_cnt_per_merged_tx
            .entry(sample_count as u32)
            .or_insert(0) += 1;
    }

    /// Add the counts of one chromosome; `source_files` and the percentages are set by the caller.
    fn absorb(&mut self, other: MergeStats) {
        let MergeStats {
            source_files: _,
            total_tx_cnt,
            merged_tx_cnt,
            merged_multi_exons_tx_cnt,
            merged_mono_exon_tx_cnt,
            tss_guide_cnt,
            tss_guide_pct: _,
            tes_guide_cnt,
            tes_guide_pct: _,
            source_tx_cnt_per_merged_tx,
            sample_cnt_per_merged_tx,
        } = other;
        self.total_tx_cnt += total_tx_cnt;
        self.merged_tx_cnt += merged_tx_cnt;
        self.merged_multi_exons_tx_cnt += merged_multi_exons_tx_cnt;
        self.merged_mono_exon_tx_cnt += merged_mono_exon_tx_cnt;
        self.tss_guide_cnt += tss_guide_cnt;
        self.tes_guide_cnt += tes_guide_cnt;
        for (key, cnt) in source_tx_cnt_per_merged_tx {
            *self.source_tx_cnt_per_merged_tx.entry(key).or_insert(0) += cnt;
        }
        for (key, cnt) in sample_cnt_per_merged_tx {
            *self.sample_cnt_per_merged_tx.entry(key).or_insert(0) += cnt;
        }
    }

    fn finalize(&mut self) {
        if self.merged_tx_cnt == 0 {
            self.tss_guide_pct = 0.0;
            self.tes_guide_pct = 0.0;
            return;
        }

        self.tss_guide_pct =
            (self.tss_guide_cnt as f64 * 100.0 / self.merged_tx_cnt as f64 * 10000.0).round()
                / 10000.0;
        self.tes_guide_pct =
            (self.tes_guide_cnt as f64 * 100.0 / self.merged_tx_cnt as f64 * 10000.0).round()
                / 10000.0;
    }
}

#[cfg(test)]
mod tests {
    use super::restore_ids;

    fn restore(input: &[u8], gene_offset: u32, tx_offset: u32) -> std::io::Result<String> {
        let mut out = Vec::new();
        restore_ids(input, &mut out, gene_offset, tx_offset)?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn restore_ids_applies_offsets() {
        let input = b"gene_id \"ISOMG_\0G1\0\"; transcript_id \"ISOMT_\0T2\0\";\n";
        assert_eq!(
            restore(input, 10, 100).unwrap(),
            "gene_id \"ISOMG_11\"; transcript_id \"ISOMT_102\";\n"
        );
        assert_eq!(
            restore(input, 0, 0).unwrap(),
            "gene_id \"ISOMG_1\"; transcript_id \"ISOMT_2\";\n"
        );
    }

    #[test]
    fn restore_ids_handles_adjacent_placeholders_and_plain_text() {
        assert_eq!(restore(b"\0T3\0\0G4\0", 1, 2).unwrap(), "55");
        // source IDs without NUL markers are copied as is
        let plain = b"ISOM_SRC \"S1:ISOMT_7:ISOMG_3\";\n";
        assert_eq!(
            restore(plain, 5, 5).unwrap(),
            String::from_utf8_lossy(plain)
        );
        assert_eq!(restore(b"", 5, 5).unwrap(), "");
    }

    #[test]
    fn restore_ids_rejects_bad_placeholders() {
        assert!(restore(b"ISOMT_\0T12", 0, 0).is_err()); // truncated
        assert!(restore(b"ISOMT_\0X1\0", 0, 0).is_err()); // unknown kind
        assert!(restore(b"ISOMT_\0T\0", 0, 0).is_err()); // no digits
        assert!(restore(b"ISOMT_\0T1a\0", 0, 0).is_err()); // not a number
        assert!(restore(b"ISOMT_\0T4294967295\0", 0, 1).is_err()); // overflow
    }
}
