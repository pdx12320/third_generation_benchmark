# Ground-truth audit

## Decision

No valid transcript-level ground truth was identified in the local project metadata. All seven biological studies are therefore classified as **no truth** for quantification-error modeling. Mentions or names alone do not establish spike-in concentrations or mixture truth.

## Search scope and evidence

The audit was limited to `PROJECT_ROOT`, excluded the generated work directory, inspected candidate filenames and headers of small local text tables, and did not scan unrelated personal directories.

Candidate keyword evidence: local `encode_fastq_summary.csv` metadata (keyword in small text header)

## Consequence

The ENCODE data may support cross-tool concordance, replicate stability when replicate identity is documented, and structure-associated disagreement. They cannot support accuracy, regret, or a trained tool selector. No tool-estimated abundance will be treated as truth.
