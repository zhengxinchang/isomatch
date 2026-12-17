<!-- [![GitHub Downloads](https://img.shields.io/github/downloads/zhengxinchang/isomatch/total.svg?style=social&logo=github&label=Download)](https://github.com/zhengxinchang/isomatch/releases) -->

# IsoMatch  <img src="./img/logo.png" align="right" alt="" width=180 />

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

**IsoMatch scalability for transcript merging and classification.**
(A, B) Peak memory and CPU runtime for merging 10–163 ENCODE GTF files using IsoMatch, StringTie, TAMA, and GffCompare on a 64-GB RAM workstation.
(C, D) Corresponding classification benchmarks for IsoMatch and SQANTI3, shown on logarithmic scales. Parentheses indicate transcript counts in millions; missing points denote incomplete runs. RSS: resident set size.

# Subcommands and workflow

- `isomatch index`: Build indexes for reading GTF files and generate summary statistics.
  Automatically called by `merge` and `classify` if needed.
- `isomatch merge`: Merge multiple GTF files into a single merged GTF file, using the reference FASTA for sequence information.
- `isomatch classify`: Classify query transcripts against a reference GTF, similar to SQANTI3 QC.
- `isomatch bench`: Evaluate query GTFs against a reference GTF with one-to-one transcript matching (TP/FP/FN, precision, recall, F1). See [docs/bench.md](docs/bench.md).
- `isomatch tools`: Run GTF manipulation utilities:
  - `chop`: Remove selected GTF attributes, commonly used to strip isomatch-added annotations from output GTF files.
  - `valtable`: Extract a per-transcript attribute value (e.g., TPM) from source GTFs and assemble it into a matrix aligned to the merged GTF transcript order.
  - `mark`: Mark transcripts with splice site canonicality, span/length, exon count and overlapping reference genes.
  - `revert`: Reconstruct per-sample source-like GTFs from an isomatch merged GTF.
  - `regroup-gene`: Put source gene IDs into `gene_id` and regroup merged transcripts into genes by them for downstream analyses, e.g. after merging reference annotations.

# Installation

1. Download the latest release binary from the [GitHub releases page](https://github.com/zhengxinchang/isomatch/releases)
2. Unpack the archive
3. Grant executable permission if needed: Linux: `chmod +x isomatch`, MacOS: `xattr -d com.apple.quarantine isomatch`
4. Run `./isomatch --help` to see usage instructions

# Examples

### Merge
```
# download the isomatch binary from the latest release page

# optional pre-indexing; merge can auto-index the same inputs if needed
isomatch index --ref-fa ref.fa sample1.gtf.gz
isomatch index --ref-fa ref.fa sample2.gtf.gz
isomatch index --ref-fa ref.fa sample3.gtf.gz

# merge with default parameters (-o takes a prefix, not a filename)
# merge checks <input>.isomx and <input>.isoms; missing/stale indexes are rebuilt
isomatch merge --ref-fa ref.fa -o merged sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz
# outputs: merged.merged.gtf.gz  merged.track.tsv.gz  merged.present_absent.tsv.gz
#          merged.merged_info.json  merged.merged_params.json

# merge with guide-based terminal selection
isomatch merge --ref-fa ref.fa -o merged \
    --guide-tss human.grch38.tss.bed --guide-tes human.grch38.tes.bed \
    sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz

# merge with wobble splice junction matching
isomatch merge --ref-fa ref.fa -o merged \
    -d 3 -a 3 -u 3 \
    -D 5 -A 5 -U 5 \
    sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz

# merge with smaller GTF output; disables tools revert
isomatch merge --ref-fa ref.fa -o merged --chop \
    sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz

# collapse by exact junction chain: no splice wobble, transcript ends never split groups,
# and mono-exon transcripts merge only with identical ends
isomatch merge --ref-fa ref.fa -o collapsed \
    --ignore-canonical --terminal-refine none --mono-ovlp 1.0 \
    sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz
```

### Classify
```
# classify query transcripts against a reference annotation
# classify also checks/rebuilds query and reference indexes
isomatch classify --ref-fa ref.fa --ref-gtf reference.gtf.gz \
    -o query_vs_ref query.gtf.gz
# outputs: query_vs_ref.classification.txt.gz  query_vs_ref.annotated.gtf.gz
#          query_vs_ref.classify_info.json  query_vs_ref.classify_params.json
```

### Bench
```
# evaluate query GTFs against a reference GTF (-o takes a directory)
isomatch bench --ref-fa ref.fa -g reference.gtf.gz -o bench_out query1.gtf.gz query2.gtf.gz
# outputs: bench_out/results_summary.tsv  results_summary.json  results_all.json
#          bench_out/Q1/{tp-query,fp,tp-ref,fn}.gtf.gz ...

# score splicing structure only (multi-exon ends ignored), e.g. for short-read assemblies
isomatch bench --preset junction --ref-fa ref.fa -g reference.gtf.gz -o bench_junction query1.gtf.gz
```

# How isomatch merges transcripts

## Design Principles

The core idea of `isomatch merge` is: **the intron chain defines transcript identity; TSS and TES distinguish isoforms sharing the same chain.**

Unlike intron chain collapse only tools, isomatch:

1. Uses splice junction matching (with configurable wobble tolerance) as the primary merge criterion;
2. Further splits transcripts with identical splice chains by TSS/TES distance thresholds;
3. Treats canonical (GT-AG/GC-AG/AT-AC) and non-canonical splice sites separately, with independent wobble parameters;
4. Supports third-party terminal evidence (e.g., refTSS, PolyA site databases) to guide representative TSS/TES selection.

---

<details>
<summary><strong>Read details</strong></summary>


## Pipeline Overview

```
Multiple GTF inputs
        │
        ▼
[1] isomatch index: each GTF + reference FASTA → .isomx and .isoms indexes
        │
        ▼
[2] K-way merge + genomic coordinate overlap → Super Cluster (per-chromosome locus)
        │
        ▼
[3] Group by (strand, exon count) → Junction Cluster
        │
        ├─ canonical (ALLC)
        ├─ non-canonical (PRTC / NOTC)
        └─ mono-exon (MONO)
        │
        ▼
[4] Splice junction wobble matching → initial groups
        │
        ▼
[5] Terminal Refine: further split groups by TSS/TES distance
        │
        ▼
[6] Representative transcript selection (splice junction / TSS / TES policy)
        │
        ▼
Output GTF (with ISOM_SRC / ISOM_COUNT / ISOM_REPR_POLICY annotations)
```

---

## Stage-by-Stage Details

### Stage 1: Index Building (isomatch index)

Each input GTF is preprocessed together with the reference FASTA into `.isomx` and `.isoms` index files. GTF input may be unordered; isomatch aggregates exon records by `transcript_id` and sorts transcripts internally. Each transcript is stored with its chromosome, strand, coordinates, exon count, splice junctions, and transcript type:

- `ALLC`: all splice sites are canonical (GT-AG, GC-AG, AT-AC)
- `PRTC`: partially canonical splice sites
- `NOTC`: no canonical splice sites
- `MONO`: single-exon transcript, no splice sites

---

### Stage 2: Super Cluster Construction

For each chromosome, transcripts from all input files are streamed in coordinate order and grouped into **super clusters** — sets of transcripts that overlap each other on the genome, equivalent to a locus.

---

### Stage 3: Junction Cluster Grouping

Within each super cluster, transcripts are further partitioned by `(strand, n_exons)` into **junction clusters**.

This guarantees merge homogeneity: transcripts with different exon counts or on different strands are never merged together.

---

### Stage 4: Splice Junction Wobble Matching (core merge step)

#### 4a. Canonical transcript merging

Transcripts of type `ALLC` are grouped using a **Union-Find** algorithm with wobble matching:

- For any pair of transcripts, each corresponding junction's donor and acceptor coordinates are compared;
- If all junctions fall within the wobble thresholds, the two transcripts are unioned into the same group.

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--wob-d` | Max donor-site deviation (canonical) | 0 bp |
| `--wob-a` | Max acceptor-site deviation (canonical) | 0 bp |
| `--wob-u` | Splice-site wobble for unstranded transcripts (canonical) | 0 bp |

By default, canonical transcripts require **exact junction matches** (donor/acceptor wobble = 0).

#### 4b. Non-canonical transcript merging

`PRTC` / `NOTC` transcripts first attempt to be **absorbed into an existing canonical group**: each non-canonical transcript is compared against every canonical group's representative junction chain using the nc-wobble parameters, and assigned to the best-matching group (lowest total junction deviation).

Non-canonical transcripts that cannot be absorbed are then grouped among themselves using the same Union-Find approach with nc-wobble parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--wob-d-nc` | Max donor-site deviation (non-canonical) | 3 bp |
| `--wob-a-nc` | Max acceptor-site deviation (non-canonical) | 3 bp |
| `--wob-u-nc` | Splice-site wobble for unstranded transcripts (non-canonical) | 3 bp |

With `--ignore-canonical`, canonical and non-canonical transcripts are merged together using `--wob-d/-a/-u` and `--terminal-refine`/`--tss-wob`/`--tes-wob`; all `*-nc` parameters are ignored.

#### 4c. Mono-exon transcript merging

`MONO` transcripts are merged based on **reciprocal overlap**:

$$\text{reciprocal overlap} = \min\!\left(\frac{|A \cap B|}{|A|},\ \frac{|A \cap B|}{|B|}\right)$$

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--mono-ovlp` | Minimum reciprocal overlap threshold | 0.9 |

---

### Stage 5: Terminal Refinement

After initial junction-based grouping, groups are further **split by TSS and TES distance**. This ensures that transcripts sharing the same intron chain but with substantially different transcription start or end sites are kept as distinct isoforms.

Algorithm: transcripts within a group are sorted by TSS/TES; the first transcript sets the anchor. Each subsequent transcript is compared to the current anchor — if the distance exceeds the threshold, a new group begins:

```math
\lvert \mathrm{TSS}_{\mathrm{curr}} - \mathrm{TSS}_{\mathrm{anchor}} \rvert \leq \tau_{\mathrm{TSS}}
\quad \text{and/or, depending on mode} \quad
\lvert \mathrm{TES}_{\mathrm{curr}} - \mathrm{TES}_{\mathrm{anchor}} \rvert \leq \tau_{\mathrm{TES}}
```

Here, $`\tau_{\mathrm{TSS}}`$ and $`\tau_{\mathrm{TES}}`$ correspond to `--tss-wob` and `--tes-wob` (or `--tss-wob-nc` and `--tes-wob-nc` for non-canonical transcripts).

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--terminal-refine` | Refine mode (`none`/`tss`/`tes`/`both`) for canonical transcripts | `both` |
| `--tss-wob` | Max TSS deviation within a group (canonical) | 50 bp |
| `--tes-wob` | Max TES deviation within a group (canonical) | 50 bp |
| `--terminal-refine-nc` | Refine mode for non-canonical transcripts | `both` |
| `--tss-wob-nc` | Max TSS deviation within a group (non-canonical) | 50 bp |
| `--tes-wob-nc` | Max TES deviation within a group (non-canonical) | 50 bp |

---

### Stage 6: Representative Transcript Selection

Each merged group outputs one representative transcript. Selection is performed independently for three dimensions:

#### Splice junctions

Each intron's representative coordinates are chosen independently:

| Policy | Description |
|--------|-------------|
| `major` (default) | Most frequent junction pair; falls back to `longer` on tie |
| `longer` | Shortest intron, i.e. longest flanking exons (the "longer transcript" convention) |
| `shorter` | Longest intron, i.e. shortest flanking exons |

Controlled by `--splice-policy` (default `major`).

#### TSS and TES

| Policy | TSS meaning | TES meaning |
|--------|-------------|-------------|
| `major` (default) | Most frequent TSS; falls back to most upstream on tie | Most frequent TES; falls back to most downstream on tie |
| `longer` | Most upstream TSS | Most downstream TES |
| `shorter` | Most downstream TSS | Most upstream TES |

Controlled by `--tss-policy` and `--tes-policy` (both default to `major`).

#### Guide-based terminal selection

When `--guide-tss` and/or `--guide-tes` BED files are provided (e.g., refTSS, PolyA site databases), terminal selection is biased toward positions supported by external evidence:

1. Each TSS/TES position in the group is queried against the guide database within `±flank` bp (default 10 bp);
2. Candidates with the highest number of guide evidence hits are retained;
3. Majority vote is applied among those candidates; ties fall back to the `longer` policy.

When a guide hit is used, the corresponding policy column records one of three values:

| Value | Meaning |
|-------|---------|
| `guide_definitive` | All guide-supported candidates pointed to the same position; guide alone determines the choice |
| `guide_majority` | Multiple guide-supported candidates; majority vote picked one winner |
| `guide_longer` | Guide-supported candidates were tied after majority vote; fell back to the `longer` rule |

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--guide-tss` | TSS evidence BED file | none |
| `--guide-tes` | TES evidence BED file | none |
| `--guide-tss-flank` | TSS evidence query flank radius | 10 bp |
| `--guide-tes-flank` | TES evidence query flank radius | 10 bp |

#### Mono-exon boundary selection

Representative boundaries of mono-exon groups (see Stage 4c) are chosen with the same guide-aware `--tss-policy` / `--tes-policy` terminal selection described above.

---

</details>

## Output Files

For a run with `-o <prefix>`, five files are written:

| File | Description |
|------|-------------|
| `<prefix>.merged.gtf.gz` | Merged transcripts in GTF format (gzip-compressed) |
| `<prefix>.track.tsv.gz` | One-to-one mapping of merged → source transcripts (gzip-compressed TSV) |
| `<prefix>.present_absent.tsv.gz` | Presence/absence matrix for merged transcripts across source files (gzip-compressed TSV) |
| `<prefix>.merged_info.json` | Run statistics (source file count, merged transcript counts, guide usage, etc.) |
| `<prefix>.merged_params.json` | Parsed merge parameters |

Use `--chop` to omit `ISOM_SRC` from `<prefix>.merged.gtf.gz` and reduce GTF size. The track TSV is still written, but the merged GTF cannot be used with `isomatch tools revert`.

`gene_id` is always `ISOMG_{n}`. Genes are defined by transcript structure, so one source gene can span several isomatch genes and one isomatch gene can hold several source genes. To group transcripts by source gene IDs instead, use [`isomatch tools regroup-gene`](#isomatch-tools-regroup-gene). The source gene IDs of each merged transcript are also in the `src_gene_id` column of the track TSV (written even with `--chop`), for example:

```
zcat merged.track.tsv.gz | awk -F'\t' 'NR>1{print $1"\t"$12}' | sort -u
```

In `<prefix>.merged_info.json`, `*_pct` values are percentages on a 0-100 scale rounded to four decimal places. `sample_cnt_per_merged_tx` reports the number of merged transcripts for each distinct sample count.

---

## Output GTF Format

Each merged gene starts with a `gene` line spanning all of its merged transcripts, followed by the `transcript` and `exon` lines of those transcripts. The `gene` line carries `gene_id` and `ISOM_TX_CNT` (number of merged transcripts in the gene). See [docs/merge_gene_assignment.md](docs/merge_gene_assignment.md) for how genes are defined.

Each merged transcript record in the output GTF includes the following extra attributes on the `transcript` line:

| Attribute | Description |
|-----------|-------------|
| `ISOM_EXONS` | Number of exons |
| `ISOM_COUNT` | Number of source transcripts merged into this record |
| `ISOM_SAMPLE_CNT` | Number of input samples represented in this record |
| `ISOM_SAMPLE_FREQ` | Fraction of all input samples represented in this record, rounded to two decimal places |
| `ISOM_SRC` | `\|`-separated list of source transcripts, each formatted as `S{sample_index}:{tx_id}:{gene_id}:{start}:{end}:{tx_type}:{donor_diff}:{acceptor_diff}:{junction_diffs}`; omitted when `merge --chop` is used |
| `ISOM_REPR_POLICY` | Representative selection policies as `SJ_POLICY:TSS_POLICY:TES_POLICY`; `SJ_POLICY` is `NA` for mono-exon transcripts |

The `junction_diffs` field in `ISOM_SRC` records only junctions that differ from the representative, in the format `(junction_number,left_offset,right_offset)`. `junction_number` is 1-based. Junctions with no difference are omitted and shown as `no_diff`.

Policy values for all policy fields: `major`, `longer`, `shorter`, `guide_definitive`, `guide_majority`, `guide_longer`.

---

## Track TSV Format

`<prefix>.track.tsv.gz` has one row per (merged transcript, source transcript) pair. Columns:

| Column | Description |
|--------|-------------|
| `merged_tx_id` | Merged transcript ID (`ISOMT_{n}`) |
| `merged_gene_id` | Merged gene ID (`ISOMG_{n}`) |
| `merged_start` | Merged transcript left genomic boundary |
| `merged_end` | Merged transcript right genomic boundary |
| `merged_strand` | Strand (`+`, `-`, or `.`) |
| `merged_exon_num` | Number of exons in the merged transcript |
| `junction_policy` | Splice junction representative policy used; `NA` for mono-exon transcripts |
| `tss_policy` | TSS representative policy used (strand-aware) |
| `tes_policy` | TES representative policy used (strand-aware) |
| `src_tx_count_in_merged_group` | Total number of source transcripts merged into this record |
| `src_tx_id` | Source transcript ID |
| `src_gene_id` | Source gene ID |
| `total_donor_diff` | Sum of donor-site deviations between source and representative junctions |
| `total_acceptor_diff` | Sum of acceptor-site deviations between source and representative junctions |
| `junction_diff` | Per-junction coordinate differences in `(junction_number,left_offset,right_offset)` format; `no_diff` if identical |
| `src_file_name` | File name of the input GTF containing the source transcript |

`junction_policy`, `tss_policy`, and `tes_policy` are the same for all rows sharing the same `merged_tx_id`, and match the strand-aware `SJ_POLICY:TSS_POLICY:TES_POLICY` value of `ISOM_REPR_POLICY` in the merged GTF.

## Present/Absent TSV Format

`<prefix>.present_absent.tsv.gz` has one row per merged transcript. Columns:

| Column | Description |
|--------|-------------|
| `merged_tx_id` | Merged transcript ID (`ISOMT_{n}`) |
| `merged_gene_id` | Merged gene ID (`ISOMG_{n}`) |
| `merged_exon_num` | Number of exons in the merged transcript |
| `src_tx_count_in_merged_group` | Total number of source transcripts merged into this record |
| one column per input GTF | Named by the input file name; `1` if that input contributes at least one source transcript, otherwise `0` |

# How isomatch classifies transcripts

## Design Principles

The core idea of isomatch classify is: **compare each query transcript against the reference annotation, choose the best transcript-level hit, then report SQANTI3-style structural categories with sequence context.**

isomatch classify:

1. Uses reference junctions, splice sites, exons, and gene spans as catalog evidence;
2. Classifies multi-exon transcripts primarily by ordered splice-junction relationships;
3. Handles mono-exon transcripts by exon overlap, containment, and intron-retention evidence;
4. Adds strand-aware TSS/TES differences, optional CAGE/polyA guide evidence, and FASTA-derived TES sequence context.

---

<details>
<summary><strong>Read details</strong></summary>

## Classify Pipeline Overview

```
Query GTF + Reference GTF + Reference FASTA
        │
        ▼
[1] Load query indexes (.isomx/.isoms), reference index (.isomx), and reference genome sequence
        │
        ▼
[2] For each query transcript: collect global reference catalog evidence
    (known junctions, known splice sites, known introns, antisense overlaps)
        │
        ▼
[3] Find overlapping reference transcripts on the same strand
        │
        ▼
[4] Compare query vs each reference transcript
    ├─ exact junction chain      → FSM
    ├─ consecutive subset chain  → ISM
    ├─ known junction/site usage → NIC or NNC
    └─ exon/gene overlap         → genic classes
        │
        ▼
[5] Select the primary hit per gene, then the best overall hit
        │
        ▼
[6] Refine multi-gene, antisense, genic-intron, and intergenic cases
        │
        ▼
[7] Add FASTA sequence context around TES and optional CAGE/polyA guide evidence
        │
        ▼
Output classification table, annotated GTF, and summary JSON
```

---

## Classification Rules

For multi-exon query transcripts, isomatch compares the ordered junction chain to each overlapping reference transcript:

| Relationship | Main category |
|--------------|---------------|
| Same junction chain | `full-splice_match` |
| Query junction chain is a consecutive subset of reference | `incomplete-splice_match` |
| Novel combination using known junctions or splice sites from the same gene | `novel_in_catalog` |
| At least one novel splice site | `novel_not_in_catalog` |
| Exon overlap without splice-chain evidence | `genic` |

FSM subcategories are determined by strand-aware TSS/TES differences. The match threshold is controlled by `--fsm-end-match-bp` (default 50 bp).

For mono-exon query transcripts, isomatch uses exon overlap against reference transcripts:

| Relationship | Main category |
|--------------|---------------|
| Overlaps a mono-exon reference transcript | `full-splice_match` |
| Fully contained in a reference exon | `incomplete-splice_match` |
| Spans a known reference intron | `novel_in_catalog` |
| Otherwise overlaps a same-strand gene | `genic` |

If no same-strand hit is found, isomatch falls back to `antisense`, `genic_intron`, or `intergenic`, based on opposite-strand overlap and known intron containment.

---

</details>

## Classify Output

For a run with `-o <prefix>`, the following files are written:

| File | Description |
|------|-------------|
| `<prefix>.classification.txt.gz` | Per-transcript classification and sequence-context metrics (gzip-compressed TSV table) |
| `<prefix>.annotated.gtf.gz` | Query transcript/exon GTF annotated with classification attributes |
| `<prefix>.classify_info.json` | Run statistics (query/reference counts, category/subcategory counts, guide support, etc.) |
| `<prefix>.classify_params.json` | Parsed classify parameters |

The annotated GTF preserves query transcript/exon structures and adds or refreshes `ISOM_REF_TX_ID`, `ISOM_REF_GENE_ID`, `ISOM_REF_GENE_NAME`, `ISOM_CATEGORY`, and `ISOM_SUBCATEGORY`.

Key output fields include query transcript information, structural category/subcategory, selected reference gene/transcript, TSS/TES differences, matched junction/exon counts, canonical splice status, CAGE/polyA guide support, and downstream TES A content.

In `<prefix>.classify_info.json`, `*_pct` values and `structural_category_pct` values are percentages on a 0-100 scale rounded to four decimal places.


# isomatch Tools

## isomatch tools chop

`chop` removes attributes from a GTF while preserving the first eight GTF columns and comments. By default, it removes `ISOM_*` attributes and keeps standard identifiers such as `gene_id` and `transcript_id`.

The `##ISOM <FORMAT>` header lines of removed attributes are dropped as well; other header lines, including `##ISOM <VERSION>` and `##ISOM <SAMPLE>`, are kept, and the chop command is appended as `##ISOM <COMMAND>`.

```
isomatch tools chop -o cleaned merged.merged.gtf.gz
# outputs: cleaned.chopped.gtf.gz
```

| Item | Description |
|------|-------------|
| Input | GTF or gzip-compressed GTF |
| Output | `<prefix>.chopped.gtf.gz` |

Key parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `-o, --out` | Output prefix | required |
| `-m, --mode` | Attribute removal mode: `isomatch` removes only `ISOM_*` attributes; `all` removes all attributes except kept ones | `isomatch` |
| `-k, --keep` | Comma-separated extra attributes to keep | `gene_id,transcript_id` are always kept |
| `-c, --keep-check-case` | Match attribute names case-sensitively | case-insensitive matching |

## isomatch tools valtable

`valtable` reads a merged GTF produced by `isomatch merge`, looks up the source transcripts recorded in each `ISOM_SRC` attribute, extracts a specified GTF attribute value from the original source GTFs, and writes a matrix with one row per merged transcript and one column per source file.

```
isomatch tools valtable \
    -m merged.merged.gtf.gz \
    -o expr \
    -a TPM \
    sample1.gtf.gz sample2.gtf.gz sample3.gtf.gz
# outputs: expr.valtable.tsv.gz  expr.valtable_stats.json
```

Each source GTF is matched to its corresponding sample in the merged GTF by filename. Source files whose filenames do not appear in the merged GTF `##ISOM <SAMPLE>` headers are skipped with a warning. Transcripts in the source GTF that are not recorded in the merged GTF are counted in the stats but do not affect the output.

| Item | Description |
|------|-------------|
| Input | Merged GTF (gzip or plain) + one or more source GTFs (gzip or plain) |
| Output | `<prefix>.valtable.tsv.gz`, `<prefix>.valtable_stats.json` |

Key parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `-m, --merged-gtf` | Merged GTF produced by `isomatch merge` | required |
| `-o, --out` | Output prefix | required |
| `-a, --attr` | GTF attribute name to extract from source transcripts (case-sensitive) | required |
| `-d, --default-val` | Value used when a transcript has no entry in a source file | `0.0` |
| (positional) | One or more source GTF files | required |

`<prefix>.valtable.tsv.gz` is a tab-separated matrix: the first column is `transcript_id` (merged transcript IDs in their original order), and each subsequent column is named after the source GTF filename.

`<prefix>.valtable_stats.json` records the number of merged transcripts, the list of source samples found in the merged GTF header, and per-file extraction counts (`extracted`, `attr_missing`, `src_tx_not_in_merged`).

## isomatch tools mark

`mark` adds per-transcript features to the transcript lines of a GTF. Splice site canonicality, exon count and transcript length are taken from the isomatch index of the input GTF, which is built automatically when it is missing or outdated. Overlapping reference genes are marked only when `--ref-gtf` is given.

```
isomatch tools mark \
    --ref-fa ref.fa \
    --ref-gtf reference.gtf.gz \
    -o marked \
    query.gtf.gz
# outputs: marked.mark.gtf.gz  marked.mark.tsv.gz  marked.mark_stats.json
```

Attributes added to transcript lines:

| Attribute | Description |
|-----------|-------------|
| `ISOM_TX_TYPE` | `ALL_CA` (all junctions canonical), `PRT_CA` (some), `NOT_CA` (none) or `MONO` (mono-exon). Canonical junctions are GT-AG, GC-AG and AT-AC |
| `ISOM_SPAN` | Genomic span, `end - start + 1` |
| `ISOM_TX_LEN` | Sum of exon lengths |
| `ISOM_EXONS` | Number of exons; added only when the attribute is absent |
| `ISOM_JUNC_CA` | Canonicality of each junction from left to right in genomic order, `1` canonical, `0` non-canonical, e.g. `1,1,0`; `NA` for mono-exon transcripts |
| `ISOM_CA_RATIO` | Fraction of canonical junctions with 4 decimals; `NA` for mono-exon transcripts |
| `ISOM_OVLP_GENE` | Reference genes overlapping the transcript span on any strand, formatted as `count:gene_id1,gene_id2,`; only with `--ref-gtf` |

Existing values of these attributes are replaced, so `mark` can be rerun on its own output. Transcripts absent from the index (e.g. on seqids skipped by `--skip-missing-ref-chr`) get `NA` for index-derived values.

`<prefix>.mark.tsv.gz` has a fixed set of columns: `transcript_id`, `gene_id`, `n_exons`, `span`, `tx_len`, `tx_type`, `junction_canonical`, `canonical_ratio`, `overlapped_gene_count`, `overlapped_gene_strand_type_count`, `overlapped_gene_strands`, `overlapped_genes`. Empty values are `NA`; the four overlap columns are `NA` without `--ref-gtf`.

| Item | Description |
|------|-------------|
| Input | Query GTF (gzip or plain), reference FASTA, optional reference GTF |
| Output | `<prefix>.mark.gtf.gz`, `<prefix>.mark.tsv.gz`, `<prefix>.mark_stats.json` |

Key parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `-r, --ref-fa` | Reference FASTA (with `.fai`) used for splice site canonicality | required |
| `-g, --ref-gtf` | Reference GTF used to find overlapping genes | none |
| `--skip-missing-ref-chr` | Skip transcripts on seqids absent from the reference FASTA when indexing | off |
| `-o, --out` | Output prefix | required |
| (positional) | Input GTF | required |

## isomatch tools revert

`revert` reads a merged GTF produced by `isomatch merge` and reconstructs one source-like GTF for each sample recorded in the merged GTF `##ISOM <SAMPLE>` headers. It requires the merged GTF to contain `ISOM_SRC`, so it cannot be used on GTFs produced with `merge --chop`. Output transcript and exon records include `ISOM_TX_ID`, which records the merged transcript ID they came from.

```
isomatch tools revert \
    -o reverted_gtfs \
    merged.merged.gtf.gz
# outputs: reverted_gtfs/sample1.gtf.gz  reverted_gtfs/sample2.gtf.gz ...  reverted_gtfs/revert_stats.json
```

By default, reverted records use the merged `gene_id` (`ISOMG_*`). Provide the merge track file to restore source `gene_id` values from the `src_gene_id` column.

```
isomatch tools revert \
    -t merged.track.tsv.gz \
    -o reverted_gtfs \
    merged.merged.gtf.gz
```

| Item | Description |
|------|-------------|
| Input | Merged GTF produced by `isomatch merge` (gzip or plain) |
| Output | One GTF per sample in the output directory, plus `revert_stats.json` |

Key parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `-o, --out` | Output directory | required |
| `-t, --track-file` | Track TSV from `isomatch merge`, used to restore source `gene_id` values | use merged `gene_id` |
| `--gz` | Output gzip-compressed GTFs even when source filenames are not gzipped | follow source filename suffix |

`revert_stats.json` records the number of merged transcripts read, source transcript/exon records written, output GTFs created, and per-file output counts.

## isomatch tools regroup-gene

`regroup-gene` rewrites a merged GTF so that `gene_id` holds the source gene IDs instead of the isomatch gene IDs (`ISOMG_{n}`), and regroups the transcripts into genes by these IDs. Use it when downstream analyses should work with source gene IDs. Merging reference annotations is one such case: when GENCODE, RefSeq and CHESS are merged, for example, the combined `gene_id` lists the gene from each annotation that supports the merged transcript (such as `CHS.81,DVL1,ENSG00000107404.22`), so the source genes behind each merged gene are explicit.

```
isomatch tools regroup-gene \
    -t merged.track.tsv.gz \
    -p merged.present_absent.tsv.gz \
    -o regrouped \
    merged.merged.gtf.gz
# outputs: regrouped.regrouped.gtf.gz  regrouped.regrouped.track.tsv.gz
#          regrouped.regrouped.present_absent.tsv.gz  regrouped.regroup_stats.json
```

- Each merged transcript gets as `gene_id` the deduplicated, sorted, comma-separated source gene IDs of its source transcripts, read from `ISOM_SRC`, or from the track TSV when the GTF was made with `merge --chop`. A transcript with no source gene ID keeps its `ISOMG_{n}`.
- The original isomatch gene ID is kept in the `ISOM_GENE_ID` attribute of each `transcript` line. All other attributes and the exon lines are unchanged.
- `gene` lines are rebuilt: transcripts on the same chromosome and strand with the same `gene_id` form one gene. A `gene_id` on several chromosomes or strands gets one `gene` line on each. Genes are sorted by start within each chromosome.
- When given, the track and present/absent TSVs are written with only the `merged_gene_id` column replaced.

| Parameter | Description | Default |
|-----------|-------------|---------|
| `-o, --out` | Output prefix | required |
| `-t, --track-file` | Track TSV from `isomatch merge`; rewritten, and required when the merged GTF has no `ISOM_SRC` | not written |
| `-p, --present-absent` | Present/absent TSV from `isomatch merge`; rewritten | not written |

`regroup_stats.json` records the number of merged transcripts, isomatch genes and regrouped genes, `gene` lines written, transcripts that kept `ISOMG_{n}`, transcripts with more than one source gene ID, and `gene_id` values written on more than one `gene` line.

# Output naming

See [docs/output_changes_since_0.6.1.md](docs/output_changes_since_0.6.1.md) for the current output naming convention and a short mapping from the previous two commits to the current output files.
