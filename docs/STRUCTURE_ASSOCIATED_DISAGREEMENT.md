# Structure-associated cross-tool disagreement

## Scope

The outcome is absolute pairwise log2 CPM difference, not quantification error. No claim is made that a structural feature makes a tool more accurate. The biological samples lack transcript-level truth.

## Models

Two prespecified linear models were fitted: (A) structure-only and (B) structure plus mean cross-tool abundance. Both include study and tool-pair fixed effects. Standard errors use a gene-clustered sandwich covariance so repeated samples/tool pairs and sibling isoforms are not treated as independent.

Missing coordinate features were not silently set to observed zero: single-exon junction fraction and no-sibling similarity use explicit missing indicators alongside zero-valued placeholders. Model summaries: structure_only: n=1421274, genes=15847, missing=0, RMSE=2.091; structure_plus_abundance: n=1421274, genes=15847, missing=0, RMSE=2.046.

## Interpretation

Effect direction and 95% cluster-robust intervals are reported in the output table. Comparison of structure-only with abundance-adjusted estimates is essential because low abundance is a major confounder. These are associations with disagreement, not accuracy effects.
