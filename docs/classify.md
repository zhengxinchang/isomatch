# How isomatch classifies transcripts

## Usage

```
# classify query transcripts against a reference annotation
# classify also checks/rebuilds query and reference indexes
isomatch classify --ref-fa ref.fa --ref-gtf reference.gtf.gz \
    -o query_vs_ref query.gtf.gz
# outputs: query_vs_ref.classification.txt.gz  query_vs_ref.annotated.gtf.gz
#          query_vs_ref.classify_info.json  query_vs_ref.classify_params.json
```

Differences from SQANTI3 are listed in [isomatch_classification_policy.md](isomatch_classification_policy.md).


## Design Principles

The core idea of isomatch classify is: **compare each query transcript against the reference annotation, choose the best transcript-level hit, then report SQANTI3-style structural categories with sequence context.**

isomatch classify:

1. Uses reference junctions, splice sites, exons, and gene spans as catalog evidence;
2. Classifies multi-exon transcripts primarily by ordered splice-junction relationships;
3. Handles mono-exon transcripts by exon overlap, containment, and intron-retention evidence;
4. Adds strand-aware TSS/TES differences, optional CAGE/polyA guide evidence, and FASTA-derived TES sequence context.

---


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
