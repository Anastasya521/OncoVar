# OncoVar

Prespecified operating points for annotation-light triage of missense variants in hereditary cancer: a public-data benchmark and toolkit.

OncoVar is a fifteen-feature logistic model that scores missense variants from public annotations only. It is paired with two **prespecified operating points** (95% and 98% precision targets). A variant at or above an operating point is escalated for review; a variant below it stays a variant of uncertain significance. The hard stop is part of the method, not an implementation detail.

Archived release: v8.4, DOI [10.5281/zenodo.25203725](https://doi.org/10.5281/zenodo.25203725).

This repository contains the frozen model, the scoring utilities, the archived per-variant predictions and the scripts that regenerate every operating characteristic reported in the manuscript.

## What is reproducible here

| Analysis | Script | Input |
|---|---|---|
| Refit the frozen model | `scripts/01_fit_frozen_model.py` | `data/annotations_two_star.csv`, `data/dbnsfp_fields.csv` |
| Score any annotation table | `scripts/02_score_table.py` | any CSV with the ten base annotations |
| Regenerate coverage, precision, recall and discrimination | `scripts/03_reproduce_reported_metrics.py` | `results/test_predictions_340.csv` |
| Score the ENIGMA-classified cohort | `scripts/04_external_label_source.py` | `results/enigma_cohort_372.csv` |

Rebuilding the annotation tables from raw ClinVar, gnomAD and dbNSFP requires network access to Ensembl VEP, MyVariant.info and the gnomAD API. Those steps are documented in `docs/ANNOTATIONS.md`; the archived tables let every reported number be checked without them.

## Install

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Python 3.10 or later. The published numbers were produced with scikit-learn 1.10.0; the pipeline is deterministic given the archived table.

## Quick start

```bash
python scripts/01_fit_frozen_model.py
python scripts/03_reproduce_reported_metrics.py
```

The second script prints, for the 340-variant two-star test set:

```
two-star test, all 340        n= 340 calls= 161 coverage= 47.4% precision= 95.0% recall= 81.8%
```

## Scoring a new table

```bash
python scripts/02_score_table.py --input my_variants.csv --output scored.csv
```

The input needs the ten base annotations listed in `docs/ANNOTATIONS.md`. Missingness indicators are derived automatically; do not add them by hand. The output carries `oncovar_score`, `escalated_95` and `escalated_98`.

## Operating points

| Level | Score | Intended use |
|---|---|---|
| 95% | 0.7366637733849345 | default, one false positive per twenty calls on development data |
| 98% | 0.9397659967344825 | conservative, higher precision, lower coverage |

Both values are constants in `oncovar/operating_points.py`. They were fixed before the gene-disjoint test set was evaluated and are applied to new cohorts without recalibration.

## Data sources and versions

| Source | Use in this study | Version / access |
|---|---|---|
| ClinVar | two-star multi-submitter labels, review status | E-utilities query, 4 December 2026; variant-level `last_evaluated` through 12 October 2026 |
| gnomAD | global and East Asian allele frequencies, homozygote counts | v4.1 (API dataset `gnomad_r4`) |
| dbNSFP | AlphaMissense, CADD PHRED and comparator scores | v4.8a, retrieved through MyVariant.info, build 2025-06-24 |
| Cancer Gene Census | gene-role annotation (tumour suppressor, oncogene, dual role) | CGC-style annotation frozen at model development |
| BRCA Exchange | ENIGMA BRCA1/BRCA2 expert-panel classifications | release 76 |

## Scope

The model was developed and evaluated on public, de-identified variant-level data. It has **not** been clinically validated, its clinical utility and turnaround time have **not** been measured, and it is **not** shown to outperform AlphaMissense. Reported precision comes from case-control enriched test sets and overstates the positive predictive value expected at population prevalence.

The ENIGMA cohort is label-source-disjoint but **not predictor-independent**: AlphaMissense is one of the model inputs, it was trained on ClinVar assertions, and ENIGMA classifications are deposited in ClinVar. Precision in that cohort is an upper bound.

Gene-level claims are limited to the genes with adequate sample size. CDH1 and PALB2 in particular do not support gene-level conclusions.

## Terminology

The manuscript and the code use the same terms; this table is the mapping.

| Manuscript | Code |
|---|---|
| operating point (95%, 98%) | `OPERATING_POINT_95`, `OPERATING_POINT_98`, `escalate(level="95")` |
| coverage | `coverage` in `oncovar.metrics.coverage_precision_recall` |
| precision | `precision` (same function) |
| recall | `recall` (same function) |
| escalated / called | boolean from `escalate()`; `escalated_95` in scored tables |
| hard stop | the rule that a variant below the operating point is not escalated |
| frozen model | `model/oncovar_frozen.joblib` |
| OncoVar score | `oncovar_score` |
| P/LP, B/LB, VUS | `y = 1`, `y = 0`, and the unlabelled VUS tables respectively |

The column `score_v81_corrected` in `results/test_predictions_340.csv` and `score` in `results/enigma_cohort_372.csv` are internal version tags for the same frozen score; `scripts/03` and `scripts/04` document the exact mapping.

## Files

```
oncovar/            model, features, operating points, metrics
scripts/            four analysis scripts
data/               archived annotation tables used to fit the model
results/            archived per-variant predictions and recomputed metrics
model/              fitted pipeline and feature list (written by script 01)
docs/               annotation definitions and data provenance
```

## Citation

If you use this code or the operating points, cite the manuscript and the archived release (DOI [10.5281/zenodo.25203725](https://doi.org/10.5281/zenodo.25203725)). Metadata are in `CITATION.cff`.

## License

Code released under the MIT License (see `LICENSE`). The archived tables in `data/` and `results/` are derived from public resources and are released under CC BY 4.0.