#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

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
