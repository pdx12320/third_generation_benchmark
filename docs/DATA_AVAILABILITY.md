# Data availability and repository inclusion policy

## Included

This repository includes compact, reviewable scientific outputs:

- BAM and abundance QC summaries;
- sample-tool completion status;
- transcript mapping summaries;
- pairwise concordance metrics;
- structure-disagreement model coefficients;
- figures in PDF and PNG;
- deterministic analysis scripts and artificial test fixtures.

## Intentionally not included

The following files were generated in the working analysis but are omitted from GitHub because they are large, derived at transcript resolution, or tied to the local compute environment:

```text
reference_transcripts.tsv.gz                 approximately 10 MB
transcript_structure_features.tsv.gz         approximately 22 MB
transcript_id_mapping.tsv.gz                 approximately 50 MB
abundance_long_raw.tsv.gz                    approximately 134 MB
abundance_long_standardized.tsv.gz           approximately 202 MB
transcript_tool_disagreement.tsv.gz          approximately 61 MB
```

BAM/BAI, FASTQ, FASTA/GTF reference copies, RDS objects, raw tool directories, logs, temporary files, and command histories containing local paths are also excluded.

## Provenance

The analysis used ENCODE-accessioned long-read samples. Accession-level QC is available in [`../results/tables/bam_qc_summary.tsv`](../results/tables/bam_qc_summary.tsv). Reference compatibility was assessed against GRCh38 no-alt and GENCODE v49; the repository does not redistribute those third-party references.

The omitted derived tables can be regenerated with the scripts in [`../scripts`](../scripts) when the source results, sample manifest, canonical FASTA/GTF, and writable output directories are supplied explicitly.

Raw abundance units must remain distinct. Counts, reported TPM/CPM, recomputed CPM, and isoform fractions must not be compared as if interchangeable.
