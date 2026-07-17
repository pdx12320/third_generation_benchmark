# Current-state audit

## Scope and method

Read-only audit of the declared project root. Existing BAM/BAI, GTF, abundance, RDS, and tool outputs were not modified. BAM validation used `samtools quickcheck`, header inspection, and `samtools flagstat`. Full checksums of BAM files were intentionally not calculated.

## Observed facts

- Files inventoried outside WORKDIR: 569.
- BAM files: 22; matching same-name BAI files: 22.
- BAMs passing quickcheck, index presence, and coordinate-sort checks: 22 of 22.
- Distinct BAM contig signatures: 1.
- Samples reconstructed from Bambu headers and local ENCODE metadata: 22.
- Existing samtools version used: samtools 1.22.1.
- IsoQuant logs report version 3.12.2 and successful pipeline completion; exact Bambu and FLAIR versions/commands were not found in project-local files.
- IsoQuant used GRCh38 no-alt FASTA and GENCODE v49 with `--complete_genedb`, per-study multi-BAM input, `--data_type nanopore`, and model construction enabled.
- Bambu count matrices have `TXNAME`, `GENEID`, and accession-named sample columns, plus study-specific `extended_annotations.gtf` files.
- FLAIR contains per-sample collapse products and per-study master/quantify matrices; master IDs are catalog-specific and need coordinate-aware mapping.

## Tool completion counts

- Bambu complete: 22; partial/invalid: 0.
- FLAIR complete: 22; partial/invalid: 0.
- IsoQuant complete: 22; partial/invalid: 0.

## Matrix format checks

| Tool | Studies inspected | Negative values | Non-numeric abundance values | Fractional values |
|---|---:|---:|---:|---:|
| bambu | 7 | 0 | 0 | 841092 |
| flair | 7 | 0 | 0 | 0 |
| isoquant | 7 | 0 | 0 | 0 |

## Important warnings

- 23 empty files were observed, including the BED conversion directory and `gencode.v49.annotation.bed12`; these are not used as evidence of BAM corruption.
- The local metadata is incomplete for platform, protocol, and replicate on many accessions; blanks were preserved rather than inferred.
- Local metadata mentions ERCC/SIRV for some samples, but no concentration or mixture truth file has yet been established.
- Bambu/FLAIR provenance is incomplete: exact versions, commands, and annotation parameters were not found locally.
- Existing tool outputs include discovery/collapse. They must not be represented as direct fixed-reference quantification without filtering/mapping.

## Assumptions and provisional interpretations

- Study membership is taken from accession columns in Bambu matrices and corroborated by FLAIR/IsoQuant study outputs.
- `GRCh38` is inferred only when BAM headers contain `chr1` length 248,956,422; full genome-build compatibility still requires FASTA/GTF coordinate validation.
- Output presence plus a matching sample column is computational completeness, not scientific validation.

## Validation artifacts

See `manifests/file_manifest.tsv`, `manifests/bam_manifest.tsv`, `manifests/sample_manifest.tsv`, `manifests/tool_run_manifest.tsv`, `tables/qc/bam_qc_summary.tsv`, and `tables/qc/tool_output_audit.tsv`.
