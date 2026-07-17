# Structure-aware long-read transcript quantification benchmark

This repository contains the reproducible code, compact result tables, figures, and scientific audit from a benchmark of **Bambu**, **FLAIR**, and **IsoQuant** on 22 long-read RNA-seq samples from seven studies.

The scientific question is not merely which tool ranks first globally. The benchmark asks whether transcript structure and identifiability are systematically associated with cross-tool quantification disagreement, as groundwork for future truth-based, tool-specific error prediction.

## Scope and completed work

- Audited 22 coordinate-sorted, indexed GRCh38 BAM files; all passed integrity checks.
- Verified complete computational output for 66 sample-tool combinations.
- Established GENCODE v49 as the canonical annotation and built features for 507,365 transcripts from 78,691 genes.
- Parsed Bambu, FLAIR, and IsoQuant separately while preserving raw identifiers and abundance units.
- Mapped tool-specific catalogs to a shared known-reference universe without forcing ambiguous mappings.
- Compared tools using recomputed within-tool/sample CPM and gene-internal isoform proportions.
- Modeled structure-associated **disagreement**, with gene-clustered uncertainty and explicit abundance adjustment.
- Audited LRGASP and truth provenance.

No alignment or quantifier was rerun for this release. No tool output, majority vote, short-read result, or cross-tool mean was treated as biological truth.

## Main results

The primary universe was restricted to transcripts mapped unambiguously by all three tools, yielding 13,003–35,824 transcripts per study. The analysis produced 393 pairwise summary rows and 1,421,274 transcript/sample/tool-pair disagreement rows.

| Tool pair | Median Spearman | Median absolute log2 CPM difference | Median zero/nonzero disagreements |
|---|---:|---:|---:|
| Bambu–FLAIR | 0.698 | 0.391 | 2,714 |
| Bambu–IsoQuant | 0.687 | 0.602 | 2,918 |
| FLAIR–IsoQuant | 0.736 | 0.468 | 1,799 |

After abundance adjustment, longer transcripts, higher exon counts, and more isoforms per gene were positively associated with cross-tool disagreement. Unique-junction fraction and maximum sibling exon-chain similarity had negative conditional coefficients in the fitted multivariable model. These are associations with disagreement—not evidence that any tool is more accurate.

![Pairwise Spearman correlation heatmap](figures/pairwise_spearman_heatmap.png)

![Disagreement versus gene isoform count](figures/disagreement_vs_gene_isoform_count.png)

Full coefficients and gene-clustered 95% intervals are in [`results/tables/structure_disagreement_associations.tsv`](results/tables/structure_disagreement_associations.tsv).

## Comparability decision

The raw outputs are not a direct fixed-catalog comparison:

- Bambu used study-specific extended catalogs.
- FLAIR used collapse plus quantify on study-level master catalogs.
- IsoQuant used annotation-guided quantification with discovery.

The defensible primary analysis is therefore **Category B: comparable after explicit mapping and filtering**. Unfiltered discovery-mode results remain whole-pipeline concordance only. See [`docs/COMPARABILITY_DECISION.md`](docs/COMPARABILITY_DECISION.md).

## Truth and LRGASP status

Studies 4–7 (12 of 22 BAMs) are real LRGASP datasets: WTC11, H1 definitive endoderm, H1 PacBio cDNA, and H1 ONT cDNA. The Study7 ONT files belong to ENCSR016IKV; an earlier local manifest associated them with the PacBio accession ENCSR271KEJ.

The real samples contained SIRV-Set 4 in principle, but the analyzed BAMs use a 195-contig GRCh38 no-alt reference without SIRV/ERCC spike-in contigs. Consequently, the published biological-sample results cannot be used as SIRV validation. The separately released LRGASP simulation and truth files were not part of this run.

Accordingly, this repository does **not** contain a trained tool selector, observed tool-specific error table, regret analysis, or transcript-level recommendation. See [`docs/LRGASP_PROVENANCE_AUDIT.md`](docs/LRGASP_PROVENANCE_AUDIT.md) and [`docs/GROUND_TRUTH_GAP.md`](docs/GROUND_TRUTH_GAP.md).

## Repository layout

```text
scripts/          reusable audit, parsing, mapping, feature, analysis, and plotting code
tests/            lightweight artificial fixtures and regression tests
envs/             recorded Python environment
workflow/         safe validation entry point
results/tables/   compact QC, concordance, mapping, and association summaries
figures/          PDF and PNG figures
docs/             audit, methods, interpretation, limitations, and final status
```

Large transcript-level tables and source sequencing data are intentionally not committed. Their schemas, provenance, and deterministic generating scripts are documented in [`docs/DATA_AVAILABILITY.md`](docs/DATA_AVAILABILITY.md).

## Reproduction and validation

The environment records the historical versions used for this run:

```bash
conda env create -f envs/python_environment.yml
conda activate structure-aware-benchmark
python tests/test_core.py -v
```

All Python entry points support `--help`. The original server used Python 3.6.8 for exact historical reproduction; users may need a compatible archived Conda channel or container because Python 3.6 is end-of-life.

The final validation completed five tests covering transcript ID normalization, structural fixtures, exact/ambiguous mapping, three tool parsers, and gene-grouped split leakage. See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Interpretation

Agreement is not ground truth. Higher concordance or replicate stability does not establish higher accuracy. Truth-dependent error modeling must use validated simulation, synthetic spike-in concentrations, or another explicit transcript-level truth source, with gene-grouped and study-held-out evaluation.

## License

Code is released under the [MIT License](LICENSE). Data accessions and third-party tool outputs remain subject to their original terms.
