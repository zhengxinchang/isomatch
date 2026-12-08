//! regroup isomatch merged transcripts into genes by source gene IDs

use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{BufRead, BufWriter, Write},
    path::{Path, PathBuf},
};

use flate2::{Compression, write::GzEncoder};
use libgtf::gtf::attribute;
use log::info;
use serde::Serialize;

use crate::{
    RegroupGeneArgs,
    tools::{
        revert::{parse_sources, require_attr, track_col},
        tools_error::ToolError,
    },
    traits::ArgValidate,
    utils::{
        greetings2, is_isomatch_merged_gtf, open_file_bufread, print_json_block, require_file,
    },
};

impl ArgValidate for RegroupGeneArgs {
    fn validate(&self) {
        let mut error_msg = String::new();
        let mut has_error = false;

        require_file("Input GTF", &self.input, &mut error_msg, &mut has_error);

        if let Some(track_file) = &self.track_file {
            require_file("Track TSV", track_file, &mut error_msg, &mut has_error);
        }

        if let Some(present_absent) = &self.present_absent {
            require_file(
                "Present/absent TSV",
                present_absent,
                &mut error_msg,
                &mut has_error,
            );
        }

        match is_isomatch_merged_gtf(&self.input) {
            Ok(true) => {}
            Ok(false) => {
                error_msg.push_str(&format!(
                    "\nInput has no matching ISOM schema header: {:?}",
                    self.input
                ));
                has_error = true;
            }
            Err(err) => {
                error_msg.push_str(&format!(
                    "\nCan not inspect input GTF header {:?}: {}",
                    self.input, err
                ));
                has_error = true;
            }
        }

        if has_error {
            panic!("{}", error_msg);
        }
    }
}

pub fn run_regroup_gene(args: &RegroupGeneArgs) -> Result<(), ToolError> {
    greetings2(&args);
    args.validate();

    // only used for transcripts without ISOM_SRC, i.e. merge --chop
    let track_src_gene_ids = match &args.track_file {
        Some(track_file) => Some(read_track_src_gene_ids(track_file)?),
        None => None,
    };

    let gtf_path = out_path(&args.out, "regrouped.gtf.gz");
    let mut gtf_writer = gz_writer(&gtf_path)?;
    let mut stats = RegroupStats::default();
    info!("Regrouping GTF");
    let gene_ids = regroup_gtf(
        &mut open_file_bufread(&args.input)?,
        &mut gtf_writer,
        track_src_gene_ids.as_ref(),
        &mut stats,
    )?;
    gtf_writer.flush()?;
    info!("Regrouped GTF saved to: {}", gtf_path.display());

    for (in_path, suffix) in [
        (&args.track_file, "regrouped.track.tsv.gz"),
        (&args.present_absent, "regrouped.present_absent.tsv.gz"),
    ] {
        let Some(in_path) = in_path else {
            continue;
        };
        let tsv_path = out_path(&args.out, suffix);
        let mut tsv_writer = gz_writer(&tsv_path)?;
        rewrite_gene_col(&mut open_file_bufread(in_path)?, &mut tsv_writer, &gene_ids)?;
        tsv_writer.flush()?;
        info!("Regrouped TSV saved to: {}", tsv_path.display());
    }

    print_json_block("Regroup stats", &stats);
    let stats_path = out_path(&args.out, "regroup_stats.json");
    std::fs::write(&stats_path, serde_json::to_string_pretty(&stats)?)?;

    info!("Stats saved to: {}", stats_path.display());
    info!("Finished!");
    Ok(())
}

#[derive(Debug, Default, Serialize)]
struct RegroupStats {
    merged_tx_count: usize,
    isom_gene_count: usize,
    regrouped_gene_count: usize,
    gene_line_count: usize,
    tx_kept_isom_gene_id: usize,
    tx_with_multi_src_gene_id: usize,
    gene_id_with_multi_gene_lines: usize,
}

/// One merged transcript with its exon lines; gene_id is already rewritten.
struct TxBlock {
    strand: String,
    start: u32,
    end: u32,
    gene_id: String,
    lines: Vec<String>,
}

fn out_path(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = prefix.to_path_buf();
    path.add_extension(suffix);
    path
}

fn gz_writer(path: &Path) -> Result<BufWriter<GzEncoder<File>>, ToolError> {
    Ok(BufWriter::new(GzEncoder::new(
        File::create(path)?,
        Compression::default(),
    )))
}

/// merged_tx_id -> source gene IDs, from the track TSV
fn read_track_src_gene_ids(track_file: &Path) -> Result<HashMap<String, Vec<String>>, ToolError> {
    let mut reader = open_file_bufread(track_file)?;
    let mut line = String::new();
    if reader.read_line(&mut line)? == 0 {
        return Err(ToolError::ReadMergedGTFFailed {
            reason: format!("Track file is empty: {}", track_file.display()),
        });
    }

    let header: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    let merged_tx_idx = track_col(&header, "merged_tx_id")?;
    let src_gene_idx = track_col(&header, "src_gene_id")?;
    let max_idx = merged_tx_idx.max(src_gene_idx);

    let mut out: HashMap<String, Vec<String>> = HashMap::new();
    line.clear();
    while reader.read_line(&mut line)? != 0 {
        let cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
        if cols.len() > max_idx {
            out.entry(cols[merged_tx_idx].to_string())
                .or_default()
                .push(cols[src_gene_idx].to_string());
        }
        line.clear();
    }

    Ok(out)
}

/// Rewrite the merged GTF with source gene IDs as gene_id and rebuilt gene lines.
/// Returns merged_tx_id -> new gene_id.
fn regroup_gtf(
    reader: &mut dyn BufRead,
    writer: &mut dyn Write,
    track_src_gene_ids: Option<&HashMap<String, Vec<String>>>,
    stats: &mut RegroupStats,
) -> Result<HashMap<String, String>, ToolError> {
    let mut gene_ids = HashMap::new();
    let mut isom_gene_ids = HashSet::new();
    let mut gene_line_counts: HashMap<String, usize> = HashMap::new();
    let mut done_chroms = HashSet::new();
    let mut chrom = String::new();
    let mut blocks: Vec<TxBlock> = Vec::new();
    let mut in_header = true;
    let mut line = String::new();
    let mut line_no = 0usize;

    while reader.read_line(&mut line)? != 0 {
        line_no += 1;
        if line.starts_with('#') {
            if in_header {
                writer.write_all(line.as_bytes())?;
            }
            line.clear();
            continue;
        }
        if in_header {
            writeln!(
                writer,
                "##ISOM <FORMAT> ID=\"ISOM_GENE_ID\"; Description=\"isomatch merged gene ID (ISOMG_{{n}}) before tools regroup-gene\";"
            )?;
            let command = std::env::args_os()
                .map(|arg| {
                    arg.to_string_lossy()
                        .replace('\\', "\\\\")
                        .replace('"', "\\\"")
                })
                .collect::<Vec<_>>()
                .join(" ");
            writeln!(writer, "##ISOM <COMMAND> cmd={}", command)?;
            in_header = false;
        }

        let cols: Vec<&str> = line
            .trim_end_matches(['\r', '\n'])
            .splitn(9, '\t')
            .collect();
        if cols.len() < 9 {
            return Err(ToolError::ReadMergedGTFFailed {
                reason: format!("Line {line_no} has fewer than 9 columns"),
            });
        }

        if cols[0] != chrom {
            write_chrom(writer, &chrom, &mut blocks, &mut gene_line_counts)?;
            done_chroms.insert(chrom);
            chrom = cols[0].to_string();
            if done_chroms.contains(&chrom) {
                return Err(ToolError::ReadMergedGTFFailed {
                    reason: format!("Chromosome {chrom} is not contiguous at line {line_no}"),
                });
            }
        }

        let attrs = cols[8];
        match cols[2] {
            "transcript" => {
                let tx_id = require_attr(attrs, "transcript_id", line_no)?;
                let isom_gene_id = require_attr(attrs, "gene_id", line_no)?;

                let mut src_gene_ids = match attribute(attrs, "ISOM_SRC") {
                    Some(isom_src) => parse_sources(isom_src, line_no)?
                        .into_iter()
                        .map(|src| src.gene_id)
                        .collect(),
                    None => track_src_gene_ids
                        .ok_or_else(|| ToolError::ReadMergedGTFFailed {
                            reason: format!(
                                "No ISOM_SRC at line {line_no}; provide the track file with -t"
                            ),
                        })?
                        .get(tx_id)
                        .cloned()
                        .unwrap_or_default(),
                };
                src_gene_ids.retain(|gene_id| !gene_id.is_empty());
                src_gene_ids.sort_unstable();
                src_gene_ids.dedup();

                let gene_id = if src_gene_ids.is_empty() {
                    stats.tx_kept_isom_gene_id += 1;
                    isom_gene_id.to_string()
                } else {
                    if src_gene_ids.len() > 1 {
                        stats.tx_with_multi_src_gene_id += 1;
                    }
                    src_gene_ids.join(",")
                };

                let new_attrs = attrs
                    .replacen(
                        &format!("gene_id \"{isom_gene_id}\""),
                        &format!("gene_id \"{gene_id}\""),
                        1,
                    )
                    .replacen(
                        &format!("transcript_id \"{tx_id}\""),
                        &format!("transcript_id \"{tx_id}\"; ISOM_GENE_ID \"{isom_gene_id}\""),
                        1,
                    );

                stats.merged_tx_count += 1;
                isom_gene_ids.insert(isom_gene_id.to_string());
                gene_ids.insert(tx_id.to_string(), gene_id.clone());
                blocks.push(TxBlock {
                    strand: cols[6].to_string(),
                    start: cols[3].parse::<u32>()?,
                    end: cols[4].parse::<u32>()?,
                    gene_id,
                    lines: vec![format!("{}\t{new_attrs}", cols[..8].join("\t"))],
                });
            }
            "exon" => {
                let Some(block) = blocks.last_mut() else {
                    return Err(ToolError::ReadMergedGTFFailed {
                        reason: format!("Exon before transcript at line {line_no}"),
                    });
                };
                let isom_gene_id = require_attr(attrs, "gene_id", line_no)?;
                let new_attrs = attrs.replacen(
                    &format!("gene_id \"{isom_gene_id}\""),
                    &format!("gene_id \"{}\"", block.gene_id),
                    1,
                );
                block
                    .lines
                    .push(format!("{}\t{new_attrs}", cols[..8].join("\t")));
            }
            // gene lines are rebuilt
            _ => {}
        }

        line.clear();
    }
    write_chrom(writer, &chrom, &mut blocks, &mut gene_line_counts)?;

    stats.isom_gene_count = isom_gene_ids.len();
    stats.regrouped_gene_count = gene_line_counts.len();
    stats.gene_line_count = gene_line_counts.values().sum();
    stats.gene_id_with_multi_gene_lines = gene_line_counts.values().filter(|&&n| n > 1).count();

    Ok(gene_ids)
}

/// Write the transcripts of one chromosome grouped into genes by (strand, gene_id).
/// Genes are sorted by start, transcripts within a gene by start.
fn write_chrom(
    writer: &mut dyn Write,
    chrom: &str,
    blocks: &mut Vec<TxBlock>,
    gene_line_counts: &mut HashMap<String, usize>,
) -> Result<(), ToolError> {
    let mut genes: HashMap<(&str, &str), Vec<&TxBlock>> = HashMap::new();
    for block in blocks.iter() {
        genes
            .entry((block.strand.as_str(), block.gene_id.as_str()))
            .or_default()
            .push(block);
    }

    let mut genes: Vec<(u32, u32, &str, &str, Vec<&TxBlock>)> = genes
        .into_iter()
        .map(|((strand, gene_id), mut txs)| {
            txs.sort_by_key(|tx| (tx.start, tx.end));
            let start = txs.iter().map(|tx| tx.start).min().unwrap_or(0);
            let end = txs.iter().map(|tx| tx.end).max().unwrap_or(0);
            (start, end, strand, gene_id, txs)
        })
        .collect();
    genes.sort_by(|a, b| (a.0, a.1, a.2, a.3).cmp(&(b.0, b.1, b.2, b.3)));

    for (start, end, strand, gene_id, txs) in genes {
        writeln!(
            writer,
            "{chrom}\tisomatch\tgene\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{gene_id}\"; ISOM_TX_CNT \"{}\";",
            txs.len()
        )?;
        for tx in txs {
            for line in &tx.lines {
                writeln!(writer, "{line}")?;
            }
        }
        *gene_line_counts.entry(gene_id.to_string()).or_default() += 1;
    }

    blocks.clear();
    Ok(())
}

/// Replace the merged_gene_id column of a merge TSV by merged_tx_id.
fn rewrite_gene_col(
    reader: &mut dyn BufRead,
    writer: &mut dyn Write,
    gene_ids: &HashMap<String, String>,
) -> Result<(), ToolError> {
    let mut line = String::new();
    if reader.read_line(&mut line)? == 0 {
        return Ok(());
    }
    let header: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
    let tx_idx = track_col(&header, "merged_tx_id")?;
    let gene_idx = track_col(&header, "merged_gene_id")?;
    writer.write_all(line.as_bytes())?;

    line.clear();
    while reader.read_line(&mut line)? != 0 {
        let mut cols: Vec<&str> = line.trim_end_matches(['\r', '\n']).split('\t').collect();
        if cols.len() <= tx_idx.max(gene_idx) {
            return Err(ToolError::ReadMergedGTFFailed {
                reason: format!("TSV line has too few columns: {}", line.trim_end()),
            });
        }
        let gene_id = gene_ids
            .get(cols[tx_idx])
            .ok_or_else(|| ToolError::ReadMergedGTFFailed {
                reason: format!(
                    "{} in TSV is not in the merged GTF; TSV and GTF must come from the same merge run",
                    cols[tx_idx]
                ),
            })?;
        cols[gene_idx] = gene_id;
        writeln!(writer, "{}", cols.join("\t"))?;
        line.clear();
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##ISOM <VERSION> schema=\"x\";\n";

    fn tx(chrom: &str, start: u32, end: u32, gene: &str, tx: &str, src: Option<&str>) -> String {
        let src = src
            .map(|s| format!(" ISOM_SRC \"{s}\";"))
            .unwrap_or_default();
        format!(
            "{chrom}\tisomatch\ttranscript\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tx}\"; ISOM_EXONS \"1\";{src}\n\
             {chrom}\tisomatch\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tx}\"; exon_number \"1\";\n"
        )
    }

    fn run(gtf: &str, track: Option<&HashMap<String, Vec<String>>>) -> (String, RegroupStats) {
        let mut out = Vec::new();
        let mut stats = RegroupStats::default();
        regroup_gtf(&mut gtf.as_bytes(), &mut out, track, &mut stats).unwrap();
        (String::from_utf8(out).unwrap(), stats)
    }

    #[test]
    fn regroups_by_source_gene_ids() {
        // ISOMG_1 holds geneA and geneB; geneA is also split into ISOMG_2;
        // T3 merges two source genes; T4 has no source gene id
        let gtf = format!(
            "{HEADER}chr1\tisomatch\tgene\t100\t400\t.\t+\t.\tgene_id \"ISOMG_1\"; ISOM_TX_CNT \"2\";\n{}{}{}{}{}",
            tx(
                "chr1",
                100,
                300,
                "ISOMG_1",
                "T1",
                Some("S1:a1:geneA:100:300:MONO:0:0:no_diff")
            ),
            tx(
                "chr1",
                200,
                400,
                "ISOMG_1",
                "T2",
                Some("S1:b1:geneB:200:400:MONO:0:0:no_diff")
            ),
            tx(
                "chr1",
                500,
                600,
                "ISOMG_2",
                "T5",
                Some("S2:a2:geneA:500:600:MONO:0:0:no_diff")
            ),
            tx(
                "chr1",
                700,
                800,
                "ISOMG_3",
                "T3",
                Some(
                    "S1:c1:geneC:700:800:MONO:0:0:no_diff|S2:d2:geneD:700:800:MONO:0:0:no_diff|S3:c3:geneC:700:800:MONO:0:0:no_diff"
                )
            ),
            tx(
                "chr2",
                100,
                200,
                "ISOMG_4",
                "T4",
                Some("S1:e1::100:200:MONO:0:0:no_diff")
            ),
        );
        let (out, stats) = run(&gtf, None);
        let lines: Vec<&str> = out.lines().collect();

        assert_eq!(lines[0], HEADER.trim_end());
        assert!(lines[1].starts_with("##ISOM <FORMAT> ID=\"ISOM_GENE_ID\""));
        assert!(lines[2].starts_with("##ISOM <COMMAND> cmd="));
        assert_eq!(
            lines[3],
            "chr1\tisomatch\tgene\t100\t600\t.\t+\t.\tgene_id \"geneA\"; ISOM_TX_CNT \"2\";"
        );
        assert!(
            lines[4].contains("gene_id \"geneA\"; transcript_id \"T1\"; ISOM_GENE_ID \"ISOMG_1\";")
        );
        assert!(lines[5].contains("\texon\t") && lines[5].contains("gene_id \"geneA\""));
        assert!(lines[6].contains("transcript_id \"T5\"; ISOM_GENE_ID \"ISOMG_2\""));
        assert!(lines[8].contains("\tgene\t200\t400\t") && lines[8].contains("gene_id \"geneB\""));
        assert!(
            lines[11].contains("\tgene\t700\t800\t")
                && lines[11].contains("gene_id \"geneC,geneD\"")
        );
        assert!(
            lines[14].starts_with("chr2\tisomatch\tgene\t")
                && lines[14].contains("gene_id \"ISOMG_4\"")
        );
        assert_eq!(out.matches("\tgene\t").count(), 4);

        assert_eq!(stats.merged_tx_count, 5);
        assert_eq!(stats.isom_gene_count, 4);
        assert_eq!(stats.regrouped_gene_count, 4);
        assert_eq!(stats.gene_line_count, 4);
        assert_eq!(stats.tx_kept_isom_gene_id, 1);
        assert_eq!(stats.tx_with_multi_src_gene_id, 1);
        assert_eq!(stats.gene_id_with_multi_gene_lines, 0);
    }

    #[test]
    fn same_gene_id_on_two_chroms_gets_two_gene_lines() {
        let gtf = format!(
            "{HEADER}{}{}",
            tx(
                "chrX",
                100,
                200,
                "ISOMG_1",
                "T1",
                Some("S1:a:PAR1:100:200:MONO:0:0:no_diff")
            ),
            tx(
                "chrY",
                100,
                200,
                "ISOMG_2",
                "T2",
                Some("S1:b:PAR1:100:200:MONO:0:0:no_diff")
            ),
        );
        let (out, stats) = run(&gtf, None);
        assert_eq!(
            out.matches("\tgene\t100\t200\t.\t+\t.\tgene_id \"PAR1\"")
                .count(),
            2
        );
        assert_eq!(stats.regrouped_gene_count, 1);
        assert_eq!(stats.gene_line_count, 2);
        assert_eq!(stats.gene_id_with_multi_gene_lines, 1);
    }

    #[test]
    fn chopped_gtf_uses_track_or_fails() {
        let gtf = format!("{HEADER}{}", tx("chr1", 100, 200, "ISOMG_1", "T1", None));
        let track = HashMap::from([(
            "T1".to_string(),
            vec![
                "geneB".to_string(),
                "geneA".to_string(),
                "geneB".to_string(),
            ],
        )]);
        let (out, _) = run(&gtf, Some(&track));
        assert!(out.contains("gene_id \"geneA,geneB\"; ISOM_TX_CNT \"1\";"));

        let mut stats = RegroupStats::default();
        assert!(regroup_gtf(&mut gtf.as_bytes(), &mut Vec::new(), None, &mut stats).is_err());
    }

    #[test]
    fn non_contiguous_chrom_fails() {
        let gtf = format!(
            "{HEADER}{}{}{}",
            tx(
                "chr1",
                100,
                200,
                "ISOMG_1",
                "T1",
                Some("S1:a:g1:100:200:MONO:0:0:no_diff")
            ),
            tx(
                "chr2",
                100,
                200,
                "ISOMG_2",
                "T2",
                Some("S1:b:g2:100:200:MONO:0:0:no_diff")
            ),
            tx(
                "chr1",
                300,
                400,
                "ISOMG_3",
                "T3",
                Some("S1:c:g3:300:400:MONO:0:0:no_diff")
            ),
        );
        let mut stats = RegroupStats::default();
        assert!(regroup_gtf(&mut gtf.as_bytes(), &mut Vec::new(), None, &mut stats).is_err());
    }

    #[test]
    fn rewrite_gene_col_replaces_only_gene_column() {
        let tsv = "merged_tx_id\tmerged_gene_id\tx\nT1\tISOMG_1\ta\nT2\tISOMG_1\tb\n";
        let gene_ids = HashMap::from([
            ("T1".to_string(), "geneA".to_string()),
            ("T2".to_string(), "geneB".to_string()),
        ]);
        let mut out = Vec::new();
        rewrite_gene_col(&mut tsv.as_bytes(), &mut out, &gene_ids).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "merged_tx_id\tmerged_gene_id\tx\nT1\tgeneA\ta\nT2\tgeneB\tb\n"
        );

        let missing = "merged_tx_id\tmerged_gene_id\nT9\tISOMG_9\n";
        assert!(rewrite_gene_col(&mut missing.as_bytes(), &mut Vec::new(), &gene_ids).is_err());
    }
}
