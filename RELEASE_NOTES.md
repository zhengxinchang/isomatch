## Changes

- `merge` now runs auto-indexing and per-chromosome merging in parallel (`--threads`, default 4) with output identical to a single-threaded run, and every command that builds indexes takes `--index-buckets` (default 32) to trade memory for open files (see `docs/merge.md`).
- `tools mark` now writes per-transcript features (`ISOM_TX_TYPE`, `ISOM_SPAN`, `ISOM_TX_LEN`, `ISOM_EXONS`, `ISOM_JUNC_CA`, `ISOM_CA_RATIO`) to transcript lines and `<prefix>.mark.tsv.gz`, requires `--ref-fa` and makes `--ref-gtf` optional.
- `##ISOM` headers are written in a fixed order without duplicated or stale FORMAT lines, `tools revert` and `tools regroup-gene` reject inputs that are not merged GTFs, and `revert` and `valtable` fail on malformed SAMPLE lines.
