# Software versions

Versions were obtained from commands or local provenance; unknown values are reported as unknown rather than inferred.

| Software | Version | Evidence / use |
|---|---:|---|
| Python | 3.6.8 | `python3 --version`; benchmark scripts |
| pandas | 1.1.5 | `python3 -m pip show`; available, parsers use standard-library streaming instead |
| numpy | 1.18.3 | `pip show`; concordance and association scripts |
| scipy | 1.4.1 | `pip show`; Pearson/Spearman calculations |
| scikit-learn | 0.22.2.post1 | `pip show`; recorded for future truth-gated modeling, not used to train a model |
| matplotlib | 3.2.1 | `pip show`; figure generation |
| samtools | 1.22.1 | `samtools --version`; audit checks |
| minimap2 | 2.30-r1287 | BAM `@PG` provenance; existing alignment only, not rerun |
| IsoQuant | 3.12.2 | seven local IsoQuant logs/commands |
| Bambu | unknown | Exact command/version not found in project logs or scripts; not invented |
| FLAIR | unknown | Exact command/version not found in project logs or scripts; not invented |
| gffcompare | 0.12.10 | Installed in the nanopore environment but not used by this mapping implementation |
| R | not used | No R analysis was run in this continuation; therefore no R environment file is created |

The existing tool environments were not updated or replaced, and no dependency was installed.
