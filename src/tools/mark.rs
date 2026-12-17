//! mark transcirpts based on critera

use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufRead, BufWriter, Write},
    path::Path,
};

use anyhow::Result as AnyResult;
use flate2::{Compression, write::GzEncoder};
use libgtf::gtf::attribute;
use log::{info, warn};
use rustc_hash::FxHashMap;
use serde::Serialize;

use crate::{
    IndexArgs, MarkArgs,
    classify::query_ptir::QueryPTIRManager,
    core::tx_type::TxType,
    index::run_index,
    region::{RegionDb, RegionType},
    tools::tools_error::ToolError,
    traits::ArgValidate,
    utils::{
        check_index_ready, greetings2, open_file_bufread, parse_header_value, print_json_block,
        require_file, write_command_header,
    },
};
use libgtf::gtf::Strand;

/// attributes owned by mark; removed from transcript lines before new values are written.
const MARK_ATTRS: &[&str] = &[
    "ISOM_OVLP_GENE",
    "ISOM_TX_TYPE",
    "ISOM_SPAN",
    "ISOM_TX_LEN",
    "ISOM_JUNC_CA",
    "ISOM_CA_RATIO",
];

const MARK_HEADERS: &[(&str, &str)] = &[
    (
        "ISOM_OVLP_GENE",
        "reference genes overlapping the transcript span on any strand, in the form N:gene_id,gene_id,",
    ),
    (
        "ISOM_TX_TYPE",
        "splice site canonicality of this transcript: ALL_CA, PRT_CA, NOT_CA or MONO",
    ),
    (
        "ISOM_SPAN",
        "genomic span of this transcript (end - start + 1)",
    ),
    ("ISOM_TX_LEN", "sum of exon lengths of this transcript"),
    ("ISOM_EXONS", "number of exons for this transcript"),
    (
        "ISOM_JUNC_CA",
        "canonicality of each junction from left to right in genomic order, 1: canonical, 0: non-canonical; NA for mono-exon transcripts",
    ),
    (
        "ISOM_CA_RATIO",
        "fraction of canonical junctions; NA for mono-exon transcripts",
    ),
];

impl ArgValidate for MarkArgs {
    fn validate(&self) {
        let mut error_msg = String::new();
        let mut has_error = false;

        require_file("Input GTF", &self.input, &mut error_msg, &mut has_error);
        if let Some(track_file) = &self.track_file {
            require_file("Reference GTF", track_file, &mut error_msg, &mut has_error);
        }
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

        if has_error {
            log::error!("Error validating arguments: {}", error_msg);
            std::process::exit(1);
        }
    }
}

/// transcript features loaded from the isomatch index
struct TxFeat {
    tx_type: TxType,
    n_exons: u16,
    tx_len: u32,
    /// canonicality of each junction, genomic order; empty for mono-exon
    junc_ca: Vec<bool>,
}

pub fn run_mark(args: &MarkArgs) -> AnyResult<()> {
    greetings2(&args);
    args.validate();

    info!(
        "Checking input GTF index; missing/corrupted/outdated index will be created automatically."
    );
    if !check_index_ready(&args.input) {
        info!("Indexing {}", args.input.display());
        let mut index_args = IndexArgs {
            input: args.input.clone(),
            ref_fa: args.ref_fa.clone(),
            seqfa: None,
            out: None,
            skip_missing_ref_chr: args.skip_missing_ref_chr,
            quiet: true,
        };
        run_index(&mut index_args)?;
    }

    info!("Loading transcript features from index");
    let tx_feats = load_tx_feats(&args.input)?;

    let gene_db = match &args.track_file {
        Some(path) => Some(RegionDb::from_gtf_gene(path, RegionType::Gene, &None)?),
        None => None,
    };

    let mut tsv_path = args.out.clone();
    tsv_path.add_extension("mark.tsv.gz");
    let tsv_file = File::create(&tsv_path)?;
    let mut tsv_writer = BufWriter::new(GzEncoder::new(tsv_file, Compression::default()));
    writeln!(
        tsv_writer,
        "transcript_id\tgene_id\tn_exons\tspan\ttx_len\ttx_type\tjunction_canonical\tcanonical_ratio\toverlapped_gene_count\toverlapped_gene_strand_type_count\toverlapped_gene_strands\toverlapped_genes"
    )?;

    let mut gtf_path = args.out.clone();
    gtf_path.add_extension("mark.gtf.gz");
    let gtf_file = File::create(&gtf_path)?;
    let mut gtf_writer = BufWriter::new(GzEncoder::new(gtf_file, Compression::default()));

    let mut reader = open_file_bufread(&args.input)?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut tx_count = 0usize;
    let mut overlapped_tx_count = 0usize;
    let mut missing_in_index_count = 0usize;
    let mut seen_header_ids: Vec<String> = Vec::new();
    let mut header_written = false;

    while reader.read_line(&mut line)? != 0 {
        line_no += 1;
        let raw = line.trim_end();
        if raw.is_empty() || raw.starts_with('#') {
            if raw.starts_with("##ISOM <FORMAT>")
                && let Some(id) = parse_header_value(raw, "ID")
            {
                seen_header_ids.push(id);
            }
            writeln!(gtf_writer, "{raw}")?;
            line.clear();
            continue;
        }

        if !header_written {
            write_mark_headers(&mut gtf_writer, &seen_header_ids, gene_db.is_some())?;
            header_written = true;
        }

        let fields: Vec<&str> = raw.split('\t').collect();
        if fields.len() < 9 {
            return Err(ToolError::FailedParseGTF {
                reason: format!("line {line_no}: expected 9 columns, got {}", fields.len()),
            }
            .into());
        }
        if fields[2] != "transcript" {
            writeln!(gtf_writer, "{raw}")?;
            line.clear();
            continue;
        }

        tx_count += 1;
        let start = fields[3].parse::<u32>()?;
        let end = fields[4].parse::<u32>()?;
        let tx_id =
            attribute(fields[8], "transcript_id").ok_or_else(|| ToolError::FailedParseGTF {
                reason: format!("line {line_no}: missing transcript_id"),
            })?;
        let gene_id = attribute(fields[8], "gene_id").unwrap_or_default();

        let feat = tx_feats.get(&(fields[0].to_string(), tx_id.to_string()));
        if feat.is_none() {
            missing_in_index_count += 1;
        }
        let span = (end - start + 1).to_string();
        let n_exons = feat.map_or("NA".to_string(), |f| f.n_exons.to_string());
        let tx_len = feat.map_or("NA".to_string(), |f| f.tx_len.to_string());
        let tx_type = feat.map_or("NA".to_string(), |f| f.tx_type.to_string());
        let junc_ca = feat.map_or("NA".to_string(), |f| format_junc_ca(&f.junc_ca));
        let ca_ratio = feat.map_or("NA".to_string(), |f| format_ca_ratio(&f.junc_ca));

        let mut gene_hits = BTreeSet::new();
        let mut gene_ids = BTreeSet::new();
        let mut strands = BTreeSet::new();
        if let Some(gene_db) = &gene_db {
            for hit in gene_db.query_overlaps_range_all_strands(fields[0], start, end) {
                strands.insert(strand_label(hit.strand));
                gene_ids.insert(hit.id.clone());
                gene_hits.insert(format!(
                    "{}:{}:{}",
                    hit.id,
                    hit.name,
                    strand_label(hit.strand)
                ));
            }
            if !gene_hits.is_empty() {
                overlapped_tx_count += 1;
            }
        }

        let mut attrs = strip_gtf_attrs(fields[8], MARK_ATTRS);
        if gene_db.is_some() {
            attrs = append_gtf_attr(&attrs, "ISOM_OVLP_GENE", &format_ovlp_gene(&gene_ids));
        }
        attrs = append_gtf_attr(&attrs, "ISOM_TX_TYPE", &tx_type);
        attrs = append_gtf_attr(&attrs, "ISOM_SPAN", &span);
        attrs = append_gtf_attr(&attrs, "ISOM_TX_LEN", &tx_len);
        if attribute(fields[8], "ISOM_EXONS").is_none() {
            attrs = append_gtf_attr(&attrs, "ISOM_EXONS", &n_exons);
        }
        attrs = append_gtf_attr(&attrs, "ISOM_JUNC_CA", &junc_ca);
        attrs = append_gtf_attr(&attrs, "ISOM_CA_RATIO", &ca_ratio);

        write!(gtf_writer, "{}", fields[..8].join("\t"))?;
        writeln!(gtf_writer, "\t{attrs}")?;

        let (gene_count, strand_type_count) = if gene_db.is_some() {
            (gene_hits.len().to_string(), strands.len().to_string())
        } else {
            ("NA".to_string(), "NA".to_string())
        };
        writeln!(
            tsv_writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            tx_id,
            gene_id,
            n_exons,
            span,
            tx_len,
            tx_type,
            junc_ca,
            ca_ratio,
            gene_count,
            strand_type_count,
            join_strs_or_na(strands),
            join_strings_or_na(gene_hits),
        )?;
        line.clear();
    }
    if !header_written {
        write_mark_headers(&mut gtf_writer, &seen_header_ids, gene_db.is_some())?;
    }
    gtf_writer.flush()?;
    tsv_writer.flush()?;

    if missing_in_index_count > 0 {
        warn!(
            "{} transcripts were not found in the index (e.g. skipped seqids); index-derived fields are NA",
            missing_in_index_count
        );
    }

    let stats = MarkStats {
        transcript_count: tx_count,
        overlapped_transcript_count: gene_db.as_ref().map(|_| overlapped_tx_count),
    };
    print_json_block("Mark stats", &stats);

    let mut stats_path = args.out.clone();
    stats_path.add_extension("mark_stats.json");
    std::fs::write(&stats_path, serde_json::to_string_pretty(&stats)?)?;

    info!("GTF saved to: {}", gtf_path.display());
    info!("TSV saved to: {}", tsv_path.display());
    info!("Stats saved to: {}", stats_path.display());
    info!("Finished!");

    Ok(())
}

/// load per-transcript features keyed by (chrom, transcript_id)
fn load_tx_feats(gtf: &Path) -> AnyResult<FxHashMap<(String, String), TxFeat>> {
    let mut manager = QueryPTIRManager::open(gtf)?;
    let mut feats = FxHashMap::default();
    let mut dup_count = 0usize;
    while let Some(query) = manager.next_record()? {
        let feat = TxFeat {
            tx_type: *query.tx_type(),
            n_exons: query.n_exons(),
            tx_len: query.exons_vec().iter().map(|(s, e)| e - s + 1).sum(),
            junc_ca: query
                .base
                .splice_site_vec
                .as_ref()
                .map(|sites| sites.iter().map(|site| site.is_canonical()).collect())
                .unwrap_or_default(),
        };
        let key = (query.chr_name.clone(), query.base.source_txid.clone());
        if feats.insert(key, feat).is_some() {
            dup_count += 1;
        }
    }
    if dup_count > 0 {
        warn!(
            "{} duplicated (seqid, transcript_id) found in index; the last one is used",
            dup_count
        );
    }
    Ok(feats)
}

fn write_mark_headers(
    writer: &mut dyn Write,
    seen_ids: &[String],
    has_ref_gtf: bool,
) -> std::io::Result<()> {
    for (id, desc) in MARK_HEADERS {
        if (*id == "ISOM_OVLP_GENE" && !has_ref_gtf) || seen_ids.iter().any(|s| s == id) {
            continue;
        }
        writeln!(
            writer,
            "##ISOM <FORMAT> ID=\"{id}\"; Description=\"{desc}\";"
        )?;
    }
    write_command_header(writer)
}

fn format_junc_ca(junc_ca: &[bool]) -> String {
    if junc_ca.is_empty() {
        return "NA".to_string();
    }
    junc_ca
        .iter()
        .map(|&ca| if ca { "1" } else { "0" })
        .collect::<Vec<_>>()
        .join(",")
}

fn format_ca_ratio(junc_ca: &[bool]) -> String {
    if junc_ca.is_empty() {
        return "NA".to_string();
    }
    let n_ca = junc_ca.iter().filter(|&&ca| ca).count();
    format!("{:.4}", n_ca as f64 / junc_ca.len() as f64)
}

/// remove attributes whose key is in `keys`
fn strip_gtf_attrs(attrs: &str, keys: &[&str]) -> String {
    attrs
        .split(';')
        .map(str::trim)
        .filter(|attr| !attr.is_empty())
        .filter(|attr| !keys.contains(&attr.split_whitespace().next().unwrap_or("")))
        .map(|attr| format!("{attr};"))
        .collect::<Vec<_>>()
        .join(" ")
}

#[derive(Debug, Serialize)]
struct MarkStats {
    transcript_count: usize,
    overlapped_transcript_count: Option<usize>,
}

fn strand_label(strand: Strand) -> &'static str {
    match strand {
        Strand::Plus => "+",
        Strand::Minus => "-",
        Strand::Unknown => "Unk",
    }
}

fn join_strs_or_na(values: BTreeSet<&str>) -> String {
    if values.is_empty() {
        "NA".to_string()
    } else {
        values.into_iter().collect::<Vec<_>>().join(",")
    }
}

fn format_ovlp_gene(gene_ids: &BTreeSet<String>) -> String {
    if gene_ids.is_empty() {
        return "0:".to_string();
    }
    format!(
        "{}:{},",
        gene_ids.len(),
        gene_ids.iter().cloned().collect::<Vec<_>>().join(",")
    )
}

fn append_gtf_attr(attrs: &str, key: &str, value: &str) -> String {
    let attrs = attrs.trim_end().trim_end_matches(';').trim_end();
    format!("{attrs}; {key} \"{value}\";")
}

fn join_strings_or_na(values: BTreeSet<String>) -> String {
    if values.is_empty() {
        "NA".to_string()
    } else {
        values.into_iter().collect::<Vec<_>>().join(",")
    }
}
