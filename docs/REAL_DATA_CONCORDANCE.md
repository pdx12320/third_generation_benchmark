# Real-data cross-tool concordance

## Scientific scope

These biological data do not provide validated transcript-level ground truth. Results are therefore called cross-tool concordance, disagreement, and (where metadata permits) replicate stability. Agreement is not accuracy, and the majority or mean of tools is not biological truth.

## Primary universe

The analysis uses, within each study, the intersection of transcripts mapped unambiguously by mapping levels 1–3 for all three tools. This is a category-B mapped/filtered comparison, not raw category-A fixed-catalog quantification. Study-specific common-transcript counts were: Study1=13003, Study2=15270, Study3=19532, Study4=31750, Study5=21390, Study6=16816, Study7=35824.

## Abundance and pseudocounts

Counts were converted independently for each tool/sample to CPM using the full positive library sum. Pairwise log differences were evaluated with fixed 0.1 CPM and half the minimum nonzero CPM in each comparison. Raw counts, reported TPM/CPM, and recomputed CPM remain distinct fields.

## Replicate limitation

Local replicate fields are blank. Samples were not assumed to be replicates merely because they share a study or condition, so replicate-stability metrics are reported as not estimable.

## Outputs

- Pairwise metric rows: 393.
- Transcript/sample/tool-pair disagreement rows: 1421274.
