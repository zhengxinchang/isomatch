# isomatch GTF header

GTFs written by isomatch carry `##ISOM <TAG>` header lines. They record which program wrote the file, the input samples, the meaning of `ISOM_*` attributes, and the commands that produced the file.

```
##ISOM <VERSION> version="0.9.1"; program="isomatch"; schema="1";
##ISOM <SAMPLE> id="S1"; input="sample1.gtf.gz";
##ISOM <SAMPLE> id="S2"; input="sample2.gtf.gz";
##ISOM <FORMAT> ID="ISOM_EXONS"; Description="number of exons for this transcript";
##ISOM <FORMAT> ID="ISOM_SRC"; Description="...";
##ISOM <FORMAT> ID="ISOM_TX_TYPE"; Description="...";
##ISOM <COMMAND> cmd=isomatch merge --ref-fa ref.fa -o merged sample1.gtf.gz sample2.gtf.gz
##ISOM <COMMAND> cmd=isomatch tools mark -r ref.fa -o marked merged.merged.gtf.gz
```

| Tag | Written by | Meaning |
|-----|------------|---------|
| `VERSION` | `merge`; `classify` if missing | Program version and header schema |
| `SAMPLE` | `merge` | Input GTF of each sample; `S{n}` is the sample index used in `ISOM_SRC` |
| `FORMAT` | every command that adds `ISOM_*` attributes | ID and description of each attribute |
| `COMMAND` | every command that writes a GTF | Full command line; one line per command |

Rules:

- Lines are written in the order VERSION, SAMPLE, FORMAT, then COMMAND. FORMAT lines keep the order in which they were added, so they follow the processing steps. COMMAND lines form the processing history, oldest first.
- A command keeps the header lines of its input and adds its own. Rerunning a command replaces its FORMAT lines instead of duplicating them.
- `tools chop` removes the FORMAT lines of the attributes it removes. `merge --chop` does not declare `ISOM_SRC`.
- Other `#` lines (e.g. `##gff-version`) are kept before the `##ISOM` lines. Unknown `##ISOM` tags are kept unchanged.
- `tools revert` and `tools regroup-gene` accept only merged GTFs: a VERSION line with a matching schema and at least one SAMPLE line. `revert` and `tools valtable` fail when SAMPLE lines are missing or one has a missing `id` or `input`, an `id` that is not `S<n>`, or a duplicated `id`.

To see how a GTF was produced:

```
zcat merged.mark.gtf.gz | grep '^##ISOM <COMMAND>'
```
