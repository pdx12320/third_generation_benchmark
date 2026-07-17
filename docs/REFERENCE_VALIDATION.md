# Canonical reference validation

## Decision

The canonical genome is the local 195-contig GRCh38 no-alt analysis FASTA,
paired with the local GENCODE v49 (Ensembl 115) GTF. The configuration is
recorded in `config/reference.yaml`.

## Verified evidence

- All 22 BAMs share one sequence-dictionary signature and contain 195 `@SQ`
  records.
- BAM `@PG` records name
  `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` as the minimap2 reference.
- The selected FASTA index has the same 195 contigs and lengths as the BAM
  header, including `chr1` length 248,956,422 and `chrEBV`.
- The alternative `GRCh38.primary_assembly.genome.fa` has 194 contigs, lacks
  `chrEBV`, and uses different names for non-primary sequences; it is not the
  BAM alignment reference.
- All seven IsoQuant commands name the same GRCh38 no-alt FASTA and
  `gencode.v49.annotation.gtf` and completed successfully.
- The local GTF header identifies GRCh38, GENCODE version 49, Ensembl 115,
  dated 2025-07-08.

## Interpretation and limitations

This evidence identifies the BAM/IsoQuant reference combination. Exact Bambu
and FLAIR commands were not found, so their use of a byte-identical GTF remains
unproven. Their abundance catalogs will be mapped to this canonical reference;
unambiguous exact ID/coordinate matches will form the primary known-transcript
universe. This limitation does not justify downloading or substituting another
annotation.

Coordinates in reference tables are GTF 1-based closed intervals. Transcript
length is the sum of exon lengths, not genomic span. Versioned IDs are canonical;
unversioned IDs are supplemental and are never used when ambiguous.
