## Changes

- `tools mark` now adds per-transcript features to transcript lines: `ISOM_TX_TYPE` (ALL_CA/PRT_CA/NOT_CA/MONO), `ISOM_SPAN`, `ISOM_TX_LEN`, `ISOM_EXONS` (if absent), `ISOM_JUNC_CA` (per-junction canonicality, left to right) and `ISOM_CA_RATIO`. The input is indexed automatically. `--ref-fa` is now required and `--ref-gtf` is optional (`ISOM_OVLP_GENE` is written only when it is given). The TSV is renamed to `<prefix>.mark.tsv.gz` with fixed columns, using `NA` for empty values. Rerunning `mark` replaces existing values.
- `##ISOM` headers are written in a fixed order: VERSION, SAMPLE, FORMAT (in the order added), then COMMAND. Every command that rewrites a GTF appends its command line, including `mark` and `chop`. Rerunning a command no longer duplicates FORMAT lines (e.g. `regroup-gene`). The VERSION line now ends with `;`.
- `tools chop` also removes the FORMAT header lines of the attributes it removes. VERSION and SAMPLE lines are kept.
- `merge --chop` no longer declares `ISOM_SRC` in the header.
- `tools revert` and `tools regroup-gene` now reject inputs that are not merged GTFs (no SAMPLE header), e.g. classify output of a plain GTF. `revert` also rejects inputs without `ISOM_SRC` before reading the body.
- `revert` and `valtable` now fail on a malformed `##ISOM <SAMPLE>` line: a missing `id` or `input`, an `id` that is not `S<n>`, or a duplicated `id`. Previously `revert` silently overwrote duplicated ids and `valtable` skipped the bad line with a warning. `valtable` now also reads input paths that contain escaped quotes.
