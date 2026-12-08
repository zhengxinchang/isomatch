# How isomatch merge assigns genes

After merging, `isomatch merge` groups the merged transcripts (`ISOMT_{n}`) into
genes (`ISOMG_{n}`). Genes are defined only by transcript structure: source
`gene_id` values are never used.

## Steps

Genes are built separately for each locus (super cluster) and, within it, for each
strand (`+`, `-`, `.`). Transcripts on different strands are never in the same gene.

1. **Overlap blocks.** Transcripts are sorted by start and chained while their
   spans (introns included) overlap by at least 1 bp. A gene never crosses a block.
2. **Splice-site connectivity.** Within a block, two multi-exon transcripts are
   linked if they share at least one splice-site coordinate (exact match, no
   wobble; representative junctions are used). Linked transcripts form connected
   groups. Transcripts that share no splice site with any other transcript,
   including all mono-exon transcripts, are left **unassigned**.
3. **Read-through split.** Each connected group with at least 3 transcripts is
   checked for a coverage valley, where coverage is the number of transcript spans
   over each position. A valley is a local minimum whose coverage is at most half
   of the lower of the highest coverage on its left and on its right (that lower
   peak must be at least 2). The deepest valley is used, and the widest if there is
   a tie. The group is cut once, at the valley midpoint:
   - transcripts ending before the cut form one gene;
   - transcripts starting at or after the cut form another gene;
   - transcripts spanning the cut (read-through transcripts) form a third gene.

   If either side would be empty, the group is not split.
4. **Assign unassigned transcripts.** Each unassigned transcript joins the gene
   whose exon footprint (union of its transcripts' exons) it overlaps most, if
   that overlap is at least `--gene-assign-min-overlap` percent of the
   transcript's exonic length. If two genes tie for the largest overlap, the
   transcript stays unassigned. Footprints are computed before any transcript is
   added, so the result does not depend on processing order. Read-through genes
   from step 3 do not take part.
5. **Group the rest.** Remaining unassigned transcripts are linked when their
   exon overlap is at least `--unassigned-group-min-overlap` percent of the
   exonic length of both transcripts. Links chain: if A links to B and B to C,
   all three are one gene even when A and C do not overlap. Each resulting group,
   including a single transcript, is a gene.

```
                              cut
                               |
gene A tx1     ===--===--===
gene A tx2     ===-----===
gene A tx3        ===--===
gene B tx1                         ===--===--===
gene B tx2                            ===--===
gene B tx3                         ===-----===
read-through   ===--===------------===--===
coverage       3-4             1   3-4
```

In this example the read-through transcript shares splice sites with genes A and
B, so step 2 puts all seven transcripts in one connected group. Step 3 finds the
coverage-1 valley, cuts there, and returns gene A, gene B and a separate gene for
the read-through transcript.

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--gene-assign-min-overlap` | Minimum percent of an unassigned transcript's exonic length that must overlap a gene's exon footprint (step 4) | 80 |
| `--unassigned-group-min-overlap` | Minimum reciprocal exon-overlap percent for grouping the remaining unassigned transcripts (step 5) | 20 |

Both take integers from 0 to 100.

## What this means for the output

- One source gene can become several isomatch genes (for example, after a
  read-through split, or when its transcripts share no splice site and overlap
  too little). Several source genes on the same strand can also become one
  isomatch gene if their transcripts share a splice site.
- `gene_id` is always `ISOMG_{n}`. The source gene IDs of each merged transcript
  are in the `src_gene_id` column of the track TSV.
- Mono-exon transcripts never join a gene through splice sites. They join a
  gene only by exon overlap (step 4) or form their own genes (step 5).
- Gene numbers are unique within a run but do not strictly follow genomic order.
- Each gene is written as one `gene` line spanning all of its transcripts,
  followed by those transcripts. Within a locus, genes are ordered by strand,
  then by gene start and end.
