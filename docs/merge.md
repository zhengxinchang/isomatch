# How isomatch merges transcripts

## Usage

```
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

Guide BED files for human GRCh38 (refTSS for TSS, PolyASite for TES) are listed in [evidence_bed.md](evidence_bed.md).

## Design Principles

The core idea of `isomatch merge` is: **the intron chain defines transcript identity; TSS and TES distinguish isoforms sharing the same chain.**

Unlike intron chain collapse only tools, isomatch:

1. Uses splice junction matching (with configurable wobble tolerance) as the primary merge criterion;
2. Further splits transcripts with identical splice chains by TSS/TES distance thresholds;
3. Treats canonical (GT-AG/GC-AG/AT-AC) and non-canonical splice sites separately, with independent wobble parameters;
4. Supports third-party terminal evidence (e.g., refTSS, PolyA site databases) to guide representative TSS/TES selection.

---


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

`gene_id` is always `ISOMG_{n}`. Genes are defined by transcript structure, so one source gene can span several isomatch genes and one isomatch gene can hold several source genes. To group transcripts by source gene IDs instead, use [`isomatch tools regroup-gene`](tools.md#isomatch-tools-regroup-gene). The source gene IDs of each merged transcript are also in the `src_gene_id` column of the track TSV (written even with `--chop`), for example:

```
zcat merged.track.tsv.gz | awk -F'\t' 'NR>1{print $1"\t"$12}' | sort -u
```

In `<prefix>.merged_info.json`, `*_pct` values are percentages on a 0-100 scale rounded to four decimal places. `sample_cnt_per_merged_tx` reports the number of merged transcripts for each distinct sample count.

### Threads and temporary files

`--threads` (default 4) sets how many inputs are checked and auto-indexed at once and how many chromosomes are merged at once. Output content, order and IDs do not depend on the thread count. The output is compressed by one thread, so on already-indexed inputs most of the run time can be compression.

`--index-buckets` (default 32, range 1-512) sets how many temporary buckets are used to sort a GTF while it is indexed; the same option exists in `index`, `classify`, `tools mark` and `bench`. The index is identical for any value. Each bucket is loaded into memory whole, so peak indexing memory is roughly the total size of the GTF's transcript lines divided by the bucket count. This is small for typical sample and annotation GTFs, but GTFs with very long attributes, such as isomatch merge output with `ISOM_SRC`, can need much more: one merge output with 33 GB of transcript lines needed about 1 GB with 32 buckets and 150 MB with 256. Use more buckets for such inputs.

Open files: each indexing task keeps `--index-buckets` files open, and merge builds up to `--threads` indexes at once, so it opens about `--threads` × `--index-buckets` files (128 by default); their memory adds up too. Each merge thread also keeps about 2 files open per input. Many systems limit a process to 1024 open files. If a run fails with "Too many open files":

- check the limit with `ulimit -n`;
- lower `--index-buckets` or `--threads`, or
- raise the limit in the same shell before running, e.g. `ulimit -n 65536`. The value cannot exceed the hard limit shown by `ulimit -Hn`; raising the hard limit needs an administrator (for example in `/etc/security/limits.conf`).

Chromosomes are merged into uncompressed files under `<prefix>.merge_tmp/`, which is deleted when the run ends, also on error. If the run is killed, remove the directory before running again: merge stops if it already exists.

---

## Output GTF Format

Each merged gene starts with a `gene` line spanning all of its merged transcripts, followed by the `transcript` and `exon` lines of those transcripts. The `gene` line carries `gene_id` and `ISOM_TX_CNT` (number of merged transcripts in the gene). See [merge_gene_assignment.md](merge_gene_assignment.md) for how genes are defined.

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
