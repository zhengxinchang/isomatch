
# What you can do with isomatch

Suppose you start with 20 independent RNA-seq GTF files from two biological
conditions, for example 10 condition-A samples and 10 condition-B samples:

```
A1.gtf.gz A2.gtf.gz ... A10.gtf.gz
B1.gtf.gz B2.gtf.gz ... B10.gtf.gz
```

isomatch lets you move from per-sample transcript calls to a unified,
sample-aware isoform catalog, then reuse that catalog for downstream comparison,
annotation, expression, and provenance checks.

## Need: inspect each GTF before merging

Use `isomatch index` to build indexes and write per-file statistics.

```
isomatch index --ref-fa ref.fa A1.gtf.gz
```

The generated `<input>.index_info.json` summarizes the input GTF, including
transcript counts, strand distribution, mono-exon versus multi-exon composition,
canonical versus non-canonical splice-site composition, and missing reference
sequence IDs.

## Need: build one unified isoform catalog from all 20 samples

Use `isomatch merge` on all GTFs. This collapses matching transcripts across
samples while preserving source provenance.

```
isomatch merge --ref-fa ref.fa -o merged \
    A1.gtf.gz A2.gtf.gz ... A10.gtf.gz \
    B1.gtf.gz B2.gtf.gz ... B10.gtf.gz
```

Key outputs:

| Output | Use it for |
|--------|------------|
| `merged.merged.gtf.gz` | Unified transcript catalog with `ISOM_COUNT`, `ISOM_SAMPLE_CNT`, `ISOM_SAMPLE_FREQ`, and source-tracking attributes |
| `merged.track.tsv.gz` | One-to-one mapping from each merged transcript back to its source transcript IDs |
| `merged.present_absent.tsv.gz` | Presence/absence matrix showing which merged isoforms occur in which samples |
| `merged.merged_info.json` | Merge-level summary statistics |

## Need: use known TSS/TES evidence to choose transcript ends

Pass TSS and TES BED files (e.g. refTSS and PolyASite for human, see
[evidence_bed.md](evidence_bed.md)) to `isomatch merge`. Representative
transcript ends are then biased toward positions supported by the evidence.

```
isomatch merge --ref-fa ref.fa -o merged \
    --guide-tss refTSS.hg38.bed --guide-tes polyasite.hg38.bed \
    A1.gtf.gz ... B10.gtf.gz
```

The policy used for each transcript is recorded in `ISOM_REPR_POLICY`. See
[merge.md](merge.md#guide-based-terminal-selection) for how guides are used.

## Need: compare isoform presence between condition A and condition B

Use the `merged.present_absent.tsv.gz` matrix from `isomatch merge`. Each row is
a merged isoform and each sample column records whether that isoform was observed
in the original GTF.

This table is the simplest starting point for questions such as:

- isoforms found only in condition A or only in condition B
- isoforms recurrent in most samples of one condition
- isoforms shared by both conditions but with different sample frequencies

## Need: connect merged isoforms back to the original transcript calls

Use `merged.track.tsv.gz` from `isomatch merge`, or inspect the `ISOM_SRC`
attribute in `merged.merged.gtf.gz`.

This answers provenance questions such as:

- which original transcript IDs were merged into `ISOMT_123`
- which source GTFs contributed to a merged isoform
- how much each source transcript differs from the representative splice
  junctions

## Need: attach TPM, FPKM, CPM, or another GTF attribute to the merged catalog

Use `isomatch tools valtable` with the merged GTF and the original source GTFs.

```
isomatch tools valtable \
    -m merged.merged.gtf.gz \
    -o tpm \
    -a TPM \
    A1.gtf.gz A2.gtf.gz ... A10.gtf.gz \
    B1.gtf.gz B2.gtf.gz ... B10.gtf.gz
```

The output `tpm.valtable.tsv.gz` is a merged-transcript-by-sample matrix aligned
to the unified catalog. Change `-a TPM` to `FPKM`, `CPM`, or any other
transcript-level attribute present in your source GTFs.

## Need: identify known, novel, antisense, or intergenic isoforms

Use `isomatch classify` to compare the unified catalog against a reference
annotation.

```
isomatch classify --ref-fa ref.fa --ref-gtf reference.gtf.gz \
    -o merged_vs_ref merged.merged.gtf.gz
```

Key outputs:

| Output | Use it for |
|--------|------------|
| `merged_vs_ref.classification.txt.gz` | SQANTI3-style structural category table |
| `merged_vs_ref.annotated.gtf.gz` | Unified GTF annotated with reference gene/transcript IDs and classification labels |
| `merged_vs_ref.classify_info.json` | Category counts and classification summary statistics |

## Need: label splice-site canonicality, length and overlapping genes

Use `isomatch tools mark` to add per-transcript features without full
classification.

```
isomatch tools mark \
    --ref-fa ref.fa \
    --ref-gtf reference.gtf.gz \
    -o merged_marked \
    merged.merged.gtf.gz
```

Each transcript line in `merged_marked.mark.gtf.gz` gets:

| Attribute | Meaning |
|-----------|---------|
| `ISOM_TX_TYPE` | `ALL_CA` (all junctions canonical), `PRT_CA` (some), `NOT_CA` (none) or `MONO` (mono-exon) |
| `ISOM_JUNC_CA` | Canonicality of each junction from left to right, e.g. `1,1,0` |
| `ISOM_CA_RATIO` | Fraction of canonical junctions |
| `ISOM_SPAN`, `ISOM_TX_LEN` | Genomic span and sum of exon lengths |
| `ISOM_OVLP_GENE` | Reference genes overlapping the transcript (only with `--ref-gtf`) |

The same values are in `merged_marked.mark.tsv.gz`, one row per transcript.
`--ref-gtf` is optional; without it the overlap columns are `NA`.

## Need: keep only isoforms with canonical splice sites

Filter the `mark` output. To keep multi-exon transcripts whose junctions are
all canonical, plus mono-exon transcripts:

```
zcat merged_marked.mark.gtf.gz | awk -F'\t' '
  /^#/ {print; next}
  $3 == "transcript" {keep = ($9 ~ /ISOM_TX_TYPE "(ALL_CA|MONO)"/)}
  $3 != "gene" && keep' | gzip > merged.canonical.gtf.gz
```

This relies on each transcript line coming before its exon lines, as in
isomatch output, and drops `gene` lines because their spans would no longer
match. To list IDs instead, e.g. all-canonical transcripts of at least 300 bp:

```
zcat merged_marked.mark.tsv.gz | awk -F'\t' 'NR > 1 && $6 == "ALL_CA" && $5 >= 300 {print $1}' > long_canonical.txt
```

## Need: group merged isoforms by source gene IDs

`isomatch merge` names genes `ISOMG_{n}` by transcript structure. When
downstream analyses should use the source gene IDs, for example after merging
GENCODE, RefSeq and CHESS, use `isomatch tools regroup-gene`.

```
isomatch tools regroup-gene \
    -t merged.track.tsv.gz \
    -p merged.present_absent.tsv.gz \
    -o regrouped \
    merged.merged.gtf.gz
```

In `regrouped.regrouped.gtf.gz`, `gene_id` lists the source gene IDs of each
transcript (e.g. `CHS.81,DVL1,ENSG00000107404.22`) and the isomatch gene ID is
kept in `ISOM_GENE_ID`. The track and present/absent TSVs are rewritten to
match.

## Need: get per-sample GTFs back from the merged catalog

Use `isomatch tools revert` to write one GTF per input sample, containing that
sample's source transcripts. Each record keeps the merged transcript it belongs
to in `ISOM_TX_ID`.

```
isomatch tools revert -t merged.track.tsv.gz -o reverted merged.merged.gtf.gz
```

With `-t`, records get their original `gene_id` back. `revert` needs
`ISOM_SRC`, so it does not work on output of `merge --chop`.

## Need: share a GTF without isomatch attributes

Use `isomatch tools chop` before passing the GTF to tools that do not expect
extra attributes.

```
isomatch tools chop -o merged_clean merged.merged.gtf.gz
```

By default all `ISOM_*` attributes are removed. Use `-k ISOM_SAMPLE_CNT` to
keep selected attributes, or `-m all` to remove every attribute except
`gene_id`, `transcript_id` and those given with `-k`.

## Need: check how a GTF was produced

Every isomatch command that writes a GTF appends its command line to the
header, so the processing history travels with the file.

```
zcat merged_marked.mark.gtf.gz | grep '^##ISOM <COMMAND>'
```

```
##ISOM <COMMAND> cmd=isomatch merge --ref-fa ref.fa -o merged A1.gtf.gz ...
##ISOM <COMMAND> cmd=isomatch tools mark --ref-fa ref.fa --ref-gtf reference.gtf.gz -o merged_marked merged.merged.gtf.gz
```

See [gtf_header.md](gtf_header.md) for all header lines.

## Need: evaluate transcript sets against a ground truth

Use `isomatch bench` to score one or more GTFs, e.g. results of different
pipelines, against a truth GTF with one-to-one transcript matching.

```
isomatch bench --ref-fa ref.fa -g truth.gtf.gz -o bench_out pipeline1.gtf.gz pipeline2.gtf.gz
```

`bench_out/results_summary.tsv` reports TP, FP, FN, precision, recall and F1
for each input. Use `--preset junction` to score splice structure only. See
[bench.md](bench.md).

## Need: analyze the overlap between source GTFs

Use the `merged.present_absent.tsv.gz` matrix to plot upset plots, Venn diagrams, or other visualizations of isoform sharing across samples.

