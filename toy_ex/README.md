# IsoMatch toy example

Synthetic data: one 24 kb chromosome, 27 reference transcripts and 62 query
transcripts across three samples. FASTA indexes are included. TPM values and
TSS/TES evidence are simulated; no downloads are needed.

## Run

From the repository root:

```bash
cargo build --release
bash toy_ex/run.sh
```

All results are written to **`toy_ex/output/`**. Rerunning replaces generated
outputs, including the two benchmark directories. GTF indexes are built beside
the inputs automatically. To use a downloaded binary, change `BIN` below or in
[run.sh](run.sh) to its absolute path.

To run commands individually, start from the repository root:

```bash
cd toy_ex
BIN=../target/release/isomatch
mkdir -p output

# Build an index and merge the three samples.
"$BIN" index --ref-fa ref.fa.gz sample1.gtf.gz
"$BIN" merge --ref-fa ref.fa.gz -o output/merged sample{1,2,3}.gtf.gz
"$BIN" merge --ref-fa ref.fa.gz -o output/guided \
  --guide-tss tss.bed --guide-tes tes.bed sample{1,2,3}.gtf.gz

# Classify each original sample and the merged catalog.
for sample in sample1 sample2 sample3; do
  "$BIN" classify --ref-fa ref.fa.gz --ref-gtf ref.gtf.gz \
    --guide-tss tss.bed --guide-tes tes.bed \
    --guide-tss-flank 10 --guide-tes-flank 10 \
    -o "output/$sample" "$sample.gtf.gz"
done
"$BIN" classify --ref-fa ref.fa.gz --ref-gtf ref.gtf.gz \
  -o output/merged_classify output/merged.merged.gtf.gz

# Mark features and extract simulated TPM values.
"$BIN" tools mark --ref-fa ref.fa.gz --ref-gtf ref.gtf.gz \
  -o output/marked sample1.gtf.gz
"$BIN" tools valtable -m output/merged.merged.gtf.gz \
  -a TPM -d NA -o output/tpm sample{1,2,3}.gtf.gz

# Restore source structures, regroup genes, and strip ISOM_* attributes.
"$BIN" tools revert -t output/merged.track.tsv.gz \
  -o output/reverted output/merged.merged.gtf.gz
"$BIN" tools regroup-gene -t output/merged.track.tsv.gz \
  -p output/merged.present_absent.tsv.gz \
  -o output/regrouped output/merged.merged.gtf.gz
"$BIN" tools chop -o output/clean output/merged.merged.gtf.gz

# Evaluate both presets; reruns replace the previous benchmark outputs.
for preset in default junction; do
  "$BIN" bench --ref-fa ref.fa.gz -g ref.gtf.gz --preset "$preset" \
    --overwrite -o "output/bench_$preset" sample{1,2,3}.gtf.gz
done
```

## Expected results

| Command | Main output (`output/` unless noted) | Expected result |
|---|---|---|
| `index` | Index and statistics beside `sample1.gtf.gz` | 32 transcripts |
| `merge` | `merged.merged.gtf.gz`, `.track.tsv.gz`, `.present_absent.tsv.gz` | 62 sources → 45 merged transcripts: 33 multi-exon, 12 mono-exon |
| `merge` with guides | `guided.merged.gtf.gz` | Positive guide locus: 8000–8400 → 8030–8370; negative locus: 2000–2450 → 2030–2420; opposite-strand control unchanged |
| `classify` | `sample*.classification.txt.gz`, `merged_classify.classification.txt.gz` and annotated GTFs | Original samples cover all 11 categories; merged output has 45 rows |
| `tools mark` | `marked.mark.tsv.gz`, `marked.mark.gtf.gz` | 32 transcripts; all four types: `ALL_CA`, `PRT_CA`, `NOT_CA`, `MONO` |
| `tools valtable` | `tpm.valtable.tsv.gz` | 45 rows × 3 sample columns; the group containing `s1_fsm_refA1` has `7.5`, `0`, `NA` |
| `tools revert` | `reverted/sample*.gtf.gz` | Restore 32, 21 and 9 source transcripts, including coordinates and source gene IDs; TPM is not restored |
| `tools regroup-gene` | `regrouped.regrouped.gtf.gz` and companion TSVs | Use source gene IDs; the six isoforms from `shared_source_gene` form one gene |
| `tools chop` | `clean.chopped.gtf.gz` | Preserve structures and identifiers; remove `ISOM_*` attributes |
| `bench` | `bench_default/results_summary.tsv`, `bench_junction/results_summary.tsv` | F1 values below, at `w=0` |

| Sample | Default F1 | Junction F1 |
|---|---:|---:|
| sample1 | 0.576271 | 0.586207 |
| sample2 | 0.416667 | 0.553191 |
| sample3 | 0.166667 | 0.285714 |

Merged classification counts: FSM 25, ISM 5, NIC 4, NNC 3, intergenic 2;
antisense, genic, genic_intron, fusion, moreJunctions and bad_query_transcript
have one each. Per-query expected categories and default merge groups are in
[cases.tsv](cases.tsv).

Matching boundaries: acceptor shifts of 2/3 bp merge, 4 bp stays separate;
TSS/TES shifts of 49/50 bp merge, 51 bp stays separate; mono-exon reciprocal
overlap of 0.89 stays separate, while 0.90/0.91 merge.

For `valtable`, the last non-missing value wins when multiple sources from the
same sample map to one merged transcript; values are not summed. `NA` represents
an absent transcript or missing TPM. The `guide` row has `1.0`, `1.0`, `NA`.
