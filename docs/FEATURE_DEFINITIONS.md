# Transcript structure feature definitions

## Coordinate and sequence conventions

All genomic coordinates come from the canonical GENCODE v49 GTF and are interpreted as 1-based closed intervals. Exons are sorted in genomic order and overlapping duplicate intervals within a transcript are merged before length calculations. Transcript length is the sum of merged exon lengths, not genomic span. Introns are the bases strictly between adjacent exons. Sequence is fetched from the canonical GRCh38 no-alt FASTA through its `.fai` index.

`NA` means a feature is not defined or not annotated; it is never silently replaced with biological zero. GC fraction is `(G + C) / (A + C + G + T)` across transcript exons; ambiguous bases are excluded from the denominator. Strand complementation does not change GC fraction.

## Per-transcript features

- `transcript_length`: sum of merged exon lengths.
- `exon_count`: number of merged exon intervals.
- `intron_count`: `exon_count - 1`.
- `mean/median/min/max_exon_length`: summaries of closed-interval exon lengths.
- `mean/median/min/max_intron_length`: summaries of bases between adjacent exons; `NA` for single-exon transcripts.
- `gc_fraction`: exon-sequence GC fraction as defined above.
- `single_exon_transcript`: `yes` when the merged exon count is one.
- `transcript_biotype`: canonical GTF `transcript_type`, falling back to `gene_type`; otherwise `NA`.
- `cds_length`: union length of annotated CDS intervals; `NA` when no CDS feature exists.
- `five_prime_utr_length` and `three_prime_utr_length`: union lengths of explicit canonical GTF `five_prime_utr` and `three_prime_utr` features; `NA` when the corresponding feature is absent. Generic UTR features are not guessed into 5′/3′ classes.

## Gene-relative features

Sibling means another canonical transcript with exactly the same versioned `gene_id`.

- `gene_isoform_count`: number of canonical transcripts assigned to the gene.
- `relative_length_within_gene`: transcript length divided by the longest transcript length in that gene.
- `shared_tss_count`: number of *other* sibling transcripts with the same exact strand-aware TSS. TSS is the lowest exon start on `+` and highest exon end on `-`.
- `shared_pas_count`: number of *other* siblings with the same exact strand-aware PAS. PAS is the highest exon end on `+` and lowest exon start on `-`.
- `unique_exon_count`: number of exact exon-coordinate intervals occurring in only one transcript of the gene.
- `total_junction_count`: number of adjacent exon junctions in the transcript.
- `unique_junction_count`: number of exact donor–acceptor coordinate pairs occurring in only one transcript of the gene.
- `unique_junction_fraction`: unique junction count divided by total junction count; `NA` for single-exon transcripts.
- `maximum_shared_junction_fraction_with_sibling`: maximum, over siblings, of exact shared junction count divided by the focal transcript's junction count. It is directional, is zero when no junction is shared, and is `NA` for a single-exon focal transcript or a gene without siblings.
- `maximum_exon_chain_similarity_with_sibling`: maximum exon-coordinate-set Jaccard similarity over siblings: `|exons_focal ∩ exons_sibling| / |exons_focal ∪ exons_sibling|`. Ordered splice junctions remain separately represented; no transcripts are merged by this similarity. It is `NA` for a gene without siblings.
- `intron_retention_candidate`: `yes` when a focal exon fully contains an intron interval used by another sibling; otherwise `no`. This is a coordinate-based candidate flag, not validated biological intron retention.

## Implementation scope

The first implementation intentionally excludes transcriptome-wide sequence alignment, paralog similarity, genome-wide mappability, and global unique-k-mer calculations. These potentially expensive features are not needed to validate the coordinate-based pipeline.
