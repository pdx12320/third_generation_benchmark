# Reproducibility notes

## Historical environment

The benchmark ran with the versions recorded in [`SOFTWARE_VERSIONS.md`](SOFTWARE_VERSIONS.md), including Python 3.6.8, pandas 1.1.5, NumPy 1.18.3, SciPy 1.4.1, scikit-learn 0.22.2.post1, and matplotlib 3.2.1.

Create the recorded environment and run the lightweight suite:

```bash
conda env create -f envs/python_environment.yml
conda activate structure-aware-benchmark
python tests/test_core.py -v
```

Python 3.6 is end-of-life. The environment file is retained for historical fidelity rather than as a recommendation for new deployments.

## Script behavior

- Entry points use explicit command-line arguments and expose `--help`.
- Shell entry points use `set -euo pipefail`.
- Large outputs are generated via temporary files and installed idempotently.
- Raw transcript identifiers and abundance values are preserved.
- Ambiguous transcript mappings are excluded rather than forced.
- The primary comparison uses unambiguous known-reference mappings.
- Machine-learning helpers enforce gene-grouped partitions and test for gene leakage.

## Validation performed

The final server run completed five tests:

1. transcript ID normalization;
2. structural feature extraction on an artificial gene model;
3. exact mapping and ambiguous mapping exclusion;
4. Bambu, FLAIR, and IsoQuant parser fixtures;
5. gene-grouped split leakage detection.

All required compressed result tables passed `gzip -t`. The compact GitHub tables are plain TSV and are checked for consistent field counts by [`../workflow/validate_release.sh`](../workflow/validate_release.sh).

## Performance correction

The initial concordance implementation performed a reverse-duplicate check by scanning every previously accepted mapping, producing O(n²) behavior. The published `scripts/analyze_concordance.py` is the optimized version and uses a reverse set for constant-time duplicate lookup. A Study1 pilot loaded the expected 562,416 primary mappings in 6.34 seconds; the full concordance then completed in approximately five minutes.
