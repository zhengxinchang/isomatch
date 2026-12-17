# isomatch tools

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
| `--index-buckets` | Temporary buckets for sorting the GTF when indexing; more buckets use less memory but open more files (see [merge](merge.md#threads-and-temporary-files)) | 32 |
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
