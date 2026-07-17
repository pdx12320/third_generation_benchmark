# Comparability decision

## Decision

**Primary classification: B — comparable only after transcript mapping/filtering.**

The BAMs share one contig signature (1 observed), and IsoQuant has a fixed-reference, per-file annotated-transcript matrix. However, Bambu abundance is tied to a study-specific extended annotation and FLAIR quantify uses a study-specific collapsed master catalog. Their raw rows are therefore not category A.

The discovery/extended catalogs are separately **category C — whole-pipeline concordance only**. They must not be mixed into primary known-transcript quantification.

## Conditions required before comparison

1. Confirm the exact canonical FASTA/GTF compatibility with BAM contigs and tool logs.
2. Build transcript mappings by exact versioned ID, unambiguous version-normalized ID, and exact exon-chain coordinates.
3. Restrict the primary universe to known, unambiguous mapping levels 1–3.
4. Use matching complete-case sample/tool results and comparable count-derived quantities.
5. Keep novel, terminal-tolerance, ambiguous, and unmapped transcripts in separate universes.

## Not established

- Exact Bambu and FLAIR versions/commands.
- That all tools were originally run with byte-identical annotations.
- Transcript-level ground truth.
- Quantification accuracy or a legitimate tool-selector target.
