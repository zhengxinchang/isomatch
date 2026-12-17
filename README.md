<!-- [![GitHub Downloads](https://img.shields.io/github/downloads/zhengxinchang/isomatch/total.svg?style=social&logo=github&label=Download)](https://github.com/zhengxinchang/isomatch/releases) -->

# IsoMatch  <img src="./img/logo.png" align="right" alt="" width=180 />

IsoMatch is a command-line tool for merging, classifying, and benchmarking transcript annotations in GTF format while preserving sample support and source-transcript provenance.

**Why use IsoMatch?**

1. Track source samples throughout transcript merging and classification, linking sample support to structural classification.
2. Run much faster and use less memory than existing tools, scaling to thousands of samples.
3. Explicitly control splice-junction, TSS, and TES matching without absorbing shorter transcripts into longer ones.
4. Evaluate transcript sets against ground truth using the F1 score.

Check out the [examples](docs/examples.md) for usage scenarios.

**Publication:** 
Xinchang Zheng,  Sonia Garcia-Ruiz,  Yilei Fu,  Emil K Gustavsson,  Mina Ryten,  Fritz J Sedlazeck, IsoMatch enables population-scale transcript integration and reveals reference-dependent isoform novelty, Biorxiv, doi: https://doi.org/10.64898/2026.10.09.758114

# Overview

![](./img/isomatch-fig1.png)

**Overview of IsoMatch.**
A) Unified workflow for transcript integration, classification, and sample-support tracking.
B) Per-GTF indexes store transcript structures (.isomx) and attributes (.isoms).
C) Transcripts are merged by strand, splice-junction chain, and transcript ends using configurable tolerances and optional TSS/TES guides.
D) Merged GTFs retain sample support and source-transcript provenance.

![](./img/isomatch-perf.png)

**IsoMatch scalability.** Peak memory and CPU time for merging 10–163 ENCODE GTF files (vs. StringTie, TAMA and GffCompare) and for classification (vs. SQANTI3) on a 64-GB RAM workstation. See the publication for details.

# Installation

1. Download the latest release binary from the [GitHub releases page](https://github.com/zhengxinchang/isomatch/releases)
2. Unpack the archive
3. Grant executable permission if needed on Linux or macOS: `chmod +x isomatch`. On macOS, if the downloaded binary is quarantined, remove the quarantine attribute: `xattr -d com.apple.quarantine isomatch`
4. Run `./isomatch --help` to see usage instructions

The examples below assume `isomatch` is on your `PATH`. Otherwise, use `./isomatch` from the directory containing the binary, or its full path.

# Quick start

```
# merge GTFs from several samples; indexes (<input>.isomx/.isoms) are built automatically
isomatch merge --ref-fa ref.fa -o merged sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz
# outputs: merged.merged.gtf.gz  merged.track.tsv.gz  merged.present_absent.tsv.gz ...

# classify the merged transcripts against a reference annotation
isomatch classify --ref-fa ref.fa --ref-gtf reference.gtf.gz -o merged_vs_ref merged.merged.gtf.gz
# outputs: merged_vs_ref.classification.txt.gz  merged_vs_ref.annotated.gtf.gz ...

# evaluate transcript sets against a ground-truth GTF (-o takes a directory)
isomatch bench --ref-fa ref.fa -g truth.gtf.gz -o bench_out query1.gtf.gz query2.gtf.gz
```

For `merge` and `classify`, `-o` takes an output prefix; for `bench`, it takes an output directory. The reference FASTA needs a `.fai` index (`samtools faidx ref.fa`).

To try all nine commands with bundled synthetic data, runnable commands and expected results, follow the [toy example](toy_ex/README.md). See [examples](docs/examples.md) for common analysis scenarios, from merging and classification to expression matrices and splice-site filtering.

By default, multi-exon merging uses exact splice-junction matching for canonical transcripts and allows 3 bp donor/acceptor deviations for non-canonical transcripts. Both TSS and TES are used to refine groups, with 50 bp thresholds; mono-exon merging uses a minimum reciprocal overlap of 0.9. See [merge matching parameters](docs/merge.md#stage-4-splice-junction-wobble-matching-core-merge-step) and [terminal refinement](docs/merge.md#stage-5-terminal-refinement) for details.

# Subcommands

| Command | What it does | Docs |
|---------|--------------|------|
| `index` | Build `.isomx`/`.isoms` indexes and per-GTF statistics; run automatically by other commands when needed | [merge](docs/merge.md#stage-1-index-building-isomatch-index) |
| `merge` | Merge GTFs from many samples into one catalog that keeps sample support and source provenance | [merge](docs/merge.md) |
| `classify` | Classify transcripts against a reference annotation, similar to SQANTI3 | [classify](docs/classify.md) |
| `bench` | Evaluate GTFs against a ground truth with one-to-one matching (precision, recall, F1) | [bench](docs/bench.md) |
| `tools chop` | Remove `ISOM_*` or other attributes from a GTF | [tools](docs/tools.md#isomatch-tools-chop) |
| `tools valtable` | Build a merged-transcript × sample matrix of a source GTF attribute (e.g. TPM) | [tools](docs/tools.md#isomatch-tools-valtable) |
| `tools mark` | Mark transcripts with splice-site canonicality, span, length, exon count and overlapping reference genes | [tools](docs/tools.md#isomatch-tools-mark) |
| `tools revert` | Rebuild per-sample GTFs from a merged GTF | [tools](docs/tools.md#isomatch-tools-revert) |
| `tools regroup-gene` | Regroup merged transcripts into genes by source gene IDs | [tools](docs/tools.md#isomatch-tools-regroup-gene) |

# Merged GTF at a glance

Merged transcripts are named `ISOMT_{n}` and grouped into genes `ISOMG_{n}`. Each `transcript` line carries:

| Attribute | Description |
|-----------|-------------|
| `ISOM_SAMPLE_CNT` | Number of input samples supporting the transcript |
| `ISOM_SAMPLE_FREQ` | Fraction of input samples supporting the transcript |
| `ISOM_COUNT` | Number of source transcripts merged into it |
| `ISOM_SRC` | Source transcripts with their sample index and differences from the representative (omitted with `merge --chop`) |

Genes are defined by transcript structure, not by source `gene_id`; use `tools regroup-gene` to group by source gene IDs. `merged.present_absent.tsv.gz` shows which samples contain each transcript, and `merged.track.tsv.gz` maps each merged transcript to its source transcripts. See [merge output files](docs/merge.md#output-files) for full formats.

# Classification at a glance

`isomatch classify` assigns each transcript a SQANTI3-style structural category against the reference annotation:

| Category | Meaning |
|----------|---------|
| `full-splice_match` (FSM) | Same junction chain as a reference transcript |
| `incomplete-splice_match` (ISM) | Junction chain is a consecutive part of a reference transcript |
| `novel_in_catalog` (NIC) | New combination of known junctions or splice sites |
| `novel_not_in_catalog` (NNC) | At least one novel splice site |
| `fusion`, `moreJunctions` | Associated with more than one reference gene |
| `genic` | Overlaps a reference gene without matching its splice chain |
| `antisense`, `genic_intron`, `intergenic` | No same-strand gene hit: opposite-strand overlap, inside an intron, or no overlap |
| `bad_query_transcript` | Query transcript without strand |

The splice-chain definitions above describe multi-exon transcripts. Mono-exon transcripts are classified using exon overlap, containment, and intron-retention rules; see [classification rules](docs/classify.md#classification-rules).

`merged_vs_ref.classification.txt.gz` has one row per transcript with its category and subcategory, the best reference gene and transcript, TSS/TES distances, matched junctions and exons, canonical splice status and optional CAGE/polyA support. `merged_vs_ref.annotated.gtf.gz` adds `ISOM_CATEGORY`, `ISOM_SUBCATEGORY`, `ISOM_REF_TX_ID`, `ISOM_REF_GENE_ID` and `ISOM_REF_GENE_NAME` to each transcript. Classifying a merged GTF keeps its sample attributes, so sample support and category sit on the same line. See [classify](docs/classify.md) for rules and subcategories.

# Documentation

- [Examples](docs/examples.md): analysis scenarios step by step
- [Merge](docs/merge.md): usage, merging algorithm and output formats
- [Merge gene assignment](docs/merge_gene_assignment.md): how `ISOMG_{n}` genes are defined
- [Classify](docs/classify.md): usage, classification rules and outputs
- [Classification policy](docs/isomatch_classification_policy.md): differences from SQANTI3
- [Bench](docs/bench.md): presets, matching rules and outputs
- [Tools](docs/tools.md): chop, valtable, mark, revert and regroup-gene
- [GTF header](docs/gtf_header.md): `##ISOM` header lines and processing history
- [Evidence BED files](docs/evidence_bed.md): TSS/TES guide files for human GRCh38
