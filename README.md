# Analyte ratios for delta-check detection of simulated wrong-blood-in-tube errors

Analysis code and aggregate outputs for:

> Shin S, Chang J, Whang DH, Um T-H, Oh H, Kim H-Y, Park H-D, Kim H-J, Lee S-Y, Kim J-W.
> **Analyte ratios for delta-check detection of simulated wrong-blood-in-tube errors.**
> *Clinical Chemistry*, in press.

The study asks whether the *inputs* of a delta check, rather than the classifier, can be improved.
Interanalyte log-ratios are ranked by within-person stability (intraclass correlation, ICC, across
serial visits of training patients only), and changes in the most stable ratios are added to the
conventional current-minus-prior analyte differences. Two detectors are evaluated on simulated
wrong-blood-in-tube (WBIT) swaps at two hospitals:
- a fixed feed-forward neural network;
- a rule-based delta check, which fits no supervised classifier.

## Repository layout

```
config/                     locked analysis configuration (seeds, panels, eligibility thresholds,
                            bootstrap settings)
pipeline/                   primary analysis (run order: How to run, step 1)
outputs/                    aggregate outputs of the primary analysis
tables/                     Supplemental Table 6 (script and results/)
sensitivity_analyses/
  rank_bands/               ICC rank-band sensitivity analyses (scripts and results/)
  additional/               additional sensitivity analyses (scripts/, results/, README.md)
figures/                    scripts that draw Figures 1-3 and Supplemental Figures 1-3
```

Script names are those of the analysis workspace. Scripts that the reported results do not need (for example,
checks, superseded steps and figure layout) are not included, so the numbering has gaps, and some names carry a
version suffix (`_v2`, `_v3`).

### Primary analysis (`pipeline/`, `config/`, `outputs/`)

| Script | Step |
|---|---|
| `00_inventory.R` | source-data inventory |
| `01_build_visits_v2.R`, `01c_finalize_visits.R`, `01d_build_patient_identity.py`, `01e_finalize_identity_visits.R` | visit construction and patient-identity reconciliation |
| `02_split_and_rank.R` | patient-level 64/16/20 split; training-only ICC ranking of canonical log-ratios; top-band selection |
| `03_build_index_pairs.R` | index visits; reciprocal swaps within same-date, same-visit-type pairs (50% simulated WBIT); paired modeling features |
| `04_rule_score.R` | rule-based delta check (max \|robust z\|: each delta centered at its median and divided by 1.4826 × its median absolute deviation among non-swapped training records); validation-only thresholds at specificity ≥0.99 |
| `05_train_fnn.py`, `fnn_trainer_base.py` | feed-forward neural network (fixed seed, 20 epochs); `05_train_fnn.py` is the entry point and loads its base implementation, `fnn_trainer_base.py`; the threshold is the ceil(0.99n)-th non-swapped validation score |
| `06_evaluate.R` | test AUROC, operating-threshold metrics, 2,000-draw paired pair-block bootstrap with common draws |
| `08_make_reporting_outputs.py` | reporting aggregates |

- An index visit needs at least two earlier complete panels. Every input uses only the most recent earlier panel.
- In the paired modeling tables, `conv__<analyte>` is the current minus the previous value, and
  `ratio_conv__lr__<a>__<b>` is the current minus the previous log-ratio of two analytes. The conventional
  configuration uses the `conv__` columns; the ratio-augmented configuration uses both.
- `01c_finalize_visits.R` writes the visit tables before patient-identity reconciliation (`*_visits_v3.parquet`,
  audits `*_visit_audit_v3.csv`). Later steps use the tables of `01e_finalize_identity_visits.R` (audits
  `*_visit_audit_identity.csv`).

`outputs/` holds:
- `feature_rankings/`: per-site and per-panel ICC rankings and selected ratios;
- `evaluation/`: test metrics, macro AUROCs, per-draw bootstrap AUROCs;
- `cohort_audit/`: split counts, pairing and identity audit invariants;
- `reporting/`: cohort and paired-test counts;
- `manifests/`: R session and package information.

| Article item | Aggregate output |
|---|---|
| Table 1, patients by split; paired test patients (`test_controls`) | `outputs/reporting/cohort_and_test_pair_counts.csv` |
| Table 1, female and age of paired test patients | `sensitivity_analyses/additional/results/a3_selection_characteristics.csv` (scope `test`, group `d_paired_index_specimens`) |
| Table 2, AUROC, sensitivity, specificity | `outputs/evaluation/test_metrics.csv` |
| Table 2, ΔAUROC (95% CI) and sensitivity 95% CIs | `sensitivity_analyses/rank_bands/results/main_ratio_vs_conventional_recomputed.csv` (ΔAUROC); all Table 2 values: `sensitivity_analyses/additional/results/a1_table2_values.csv` |
| Table 3, LFT by input set (raw differences, log changes, ICC-selected ratios) | `sensitivity_analyses/additional/results/repsel_nn_auroc.csv` and `repsel_rule_auroc.csv` (LFT; variants V0, V1, V4, V5, V2, V3, V9) |
| Supplemental Tables 1 and 2 (splits; paired test sets and pairing attrition) | `outputs/cohort_audit/split_counts.csv`, `outputs/reporting/cohort_and_test_pair_counts.csv`; identity merges: `outputs/cohort_audit/patient_identity_reconciliation.csv`; attrition: test rows of `sensitivity_analyses/additional/results/a3_cohort_flow.csv` (1 − `L4_paired_recipients`/`L3_index_specimens`) |
| Supplemental Tables 3-5 (ICC values and rankings) | `outputs/feature_rankings/` |
| Supplemental Table 7 (test-set AUROC, sensitivity, specificity) | `outputs/evaluation/test_metrics.csv`, `outputs/reporting/*_auroc_95ci_wide.csv` |

The patient totals of the Results (505,063 and 212,871) and the unique-patient test total of the
Table 1 footnote (144,013) are the `All panels (union)` rows of `a3_cohort_flow.csv` (`L1_patients`).
`patient_identity_reconciliation.csv` counts 505,064 patients at Samsung Medical Center because it includes one
patient without a complete panel. The cohort-level sex and age in the Results and the unique-patient training and
validation totals of the Table 1 footnote were calculated outside the released scripts.

### Rank-band sensitivity analyses (`sensitivity_analyses/rank_bands/`)

These scripts rebuild ratio-delta features for ICC rank bands on the locked index pairs. They score the
rule-based check, retrain the neural network for each band or set with the locked trainer (in shadow
analysis roots), and regenerate the locked common bootstrap draws.

| Scripts | Content | Article item |
|---|---|---|
| `01_build_band_features.R`, `02_rule_dose.R`, `03_bootstrap_rule.R`, `05_fnn_dose.R`, `06_combine_band_results.R` | 10-ratio bands: features, rule-based check, bootstrap, neural network, combined results | Figure 3; Supplemental Table 8 |
| `run_fnn_bands.ps1`, `run_fnn_bands_retrain.ps1` | `run_fnn_bands.ps1` copies three locked paired files into the baseline root `VALIDATE_top10` and runs first trainings; `run_fnn_bands_retrain.ps1` retrains `VALIDATE_top10` and the 10-ratio band roots, and its predictions are the reported ones | Figure 3; Supplemental Table 8 |
| `04_check_fnn_validation.R` | compares the retrained Samsung LFT ratio-augmented baseline network with the locked network (test AUROC, per-record scores) | - (retraining check) |
| `07_lft_5ratio_bands.R`, `08_lft5_eval.R`, `09_cbc5_bands.R`, `10_cbc5_eval.R` | 5-ratio bands, LFT and CBC | Supplemental Figure 1 |
| `12_lft_7ratio_bands.R`, `13_lft7_eval.R` | 7-ratio LFT bands | Supplemental Figure 1 legend |
| `14_lft_band_diagnostics.R` | univariate AUROC of each LFT ratio delta; per-band diagnostics | Supplemental Figure 2A; Results |
| `16_lft_matched_sets.R`, `18_lft_matched_eval.R` | ICC-matched broad and narrow 7-ratio LFT sets | Supplemental Table 9; Supplemental Figure 2B |
| `15_lft_seed_roots.R`, `run_fnn_seed_root.ps1` | LFT networks retrained with seeds 1001-5005 (roots `SEED_top10_*`) | Supplemental Tables 11A and 14 |
| `19_main_delta_recompute.R` | ratio-augmented minus conventional AUROC differences and paired bootstrap CIs, recomputed from the per-draw file | Table 2; Supplemental Figure 3 |
| `run_fnn_one_root.ps1` | trains one band or set root (5-ratio, 7-ratio and matched-set roots) | Supplemental Figure 1; Supplemental Table 9 |
| `auc_functions.R` | same AUROC computation as `pipeline/06_evaluate.R`, reformatted and without its input checks (`03` reproduces the locked per-draw AUROCs with it) | - |

`results/` holds the aggregate CSVs. Among them:
- `fnn_dose_ci.csv`, `rule_dose_ci.csv` and `band_dose_response_combined.csv`: Supplemental Table 8 and
  Figure 3;
- `lft5_*`, `cbc5_*`: Supplemental Figure 1; `lft7_*`: the 7-ratio bands of its legend;
- `lftm_*`: Supplemental Table 9;
- `lft_ratio_univariate_auroc.csv` (script 14) and `lft_band_correlation_summary.csv` (written by
  `figures/supplemental_figure2.R`): Supplemental Figure 2;
- `main_ratio_vs_conventional_recomputed.csv`: Table 2 and Supplemental Figure 3. The reported CIs are
  `lo6` and `hi6` (quantile type 6); `lo7` and `hi7` (R's default type 7) are for comparison only.

The scripts write these files to the rank-band working folder; `results/` holds the released copies.

### Additional sensitivity analyses (`sensitivity_analyses/additional/`)

Analyses reported in Table 2 (sensitivity and specificity at the operating threshold), Table 3 and
Supplemental Tables 10-21: input representation and ratio selection, operating characteristics, training
seeds, comparator detectors, cross-site evaluation, prior interval, input importance, CBC without the
red-cell indices, cohort flow and ICC data. Their README maps
each script group to its output files and to the tables. It also gives the execution order,
environment and reproducibility notes.

### Supplemental Table 6 and figures (`tables/`, `figures/`)

| Script | Article item | Inputs |
|---|---|---|
| `tables/supplemental_table6_ranking_concordance.R` | Supplemental Table 6 (between-site concordance of ICC rankings) | `outputs/feature_rankings/*_icc.csv`; output in `tables/results/` |
| `figures/figure1_study_design.R` | Figure 1 | none |
| `figures/figure2_slope_chart.R` | Figure 2 | `outputs/feature_rankings/`, locked derived visit tables |
| `figures/figure3_supplemental_figure3.R` | Figure 3; Supplemental Figure 3 | `band_dose_response_combined.csv`, `main_ratio_vs_conventional_recomputed.csv`; optional `MS` and `SP`: text copies of the article and Supplemental Data, against whose Table 2 and Supplemental Table 8 the plotted values are checked (no figure is written if the check fails; skipped when `MS` and `SP` are not set) |
| `figures/supplemental_figure1.R` | Supplemental Figure 1 | `lft5_dose_ci.csv`, `cbc5_dose_ci.csv` |
| `figures/supplemental_figure2.R` | Supplemental Figure 2 | `lft_ratio_univariate_auroc.csv`, `lftm_dose_ci.csv`, `outputs/feature_rankings/`, band matrices of rank-band script 01, locked paired features |
| `figures/pdf_to_tiff600.py` | 600-dpi TIFF of Figures 2 and 3; 300-dpi PNG of Figure 2 (`--png`) | figure PDFs |

Figure 1 is written as PDF, PNG and TIFF, plus an SVG and an element table (`figure1_elements.csv`) in a
second placeholder folder; Figure 2 as PDF and SVG, with two side tables (`analyte_icc_training_only.csv`,
`joint_concordance.csv`); the other figures as PDF and PNG.

## How to run

The code runs end to end only inside the secure environment that holds the source data. Workspace
paths in the scripts are placeholders; set them before running.
- `<analysis root>` is the workspace of the primary analysis (called the locked workspace, `LOCKED`, by
  the sensitivity analyses, which only read it).
- `<rank-band folder>` (`OUT` or `BD`) is the rank-band working folder, called `band_dose` in comments, labels and
  result files.
- `<additional-analysis folder>` (`AW`) is the additional-analysis workspace, called `additional_analyses` there.
- `<python environment>` is the Python environment with TensorFlow, and `<data root>` holds the source
  extracts.
- Output folders of the figure and table scripts are placeholders (`<local figure folder>` and similar);
  set them to a folder outside this repository before running.
- The file names of the source extracts are internal to the hospitals and are replaced by placeholders, for example
  `<Ilsan CBC source file>.fst`, in `config/analysis_config.json`, the visit audits and
  `sensitivity_analyses/additional/scripts/12_a3_cohort_flow.R`.
- The sensitivity analyses refer to the pipeline scripts by their place in the locked workspace
  (`scripts/06_evaluate.R` is `pipeline/06_evaluate.R` here).

The source extracts have Korean column names, which the configuration maps: 등록번호 patient number, 바코드번호
barcode, 검사명 test name, 결과 result, 성별 sex, 나이 age, 과 department, 병실 room, 입원/외래 inpatient/outpatient,
채혈일시 collection time and 결과일시 result time. 절대치 means absolute count. Some configuration keys only document
the analysis and are not read by the code (for example `created`, `output_root`, `r_version`, `ratio_definition`,
`numeric_scaling`, `location_mapping` and the `rule` block).

1. **Primary analysis.** The scripts expect to sit in `<analysis root>/scripts/`, with the
   configuration at `<analysis root>/config/analysis_config.json`. Scripts `00`-`02` name the analysis
   root as a path literal (`analysis_root()` in `common.R`, the `source()` line of the R scripts, and
   `ROOT` or `DEFAULT_ROOT` in `01d`). Scripts `03`-`08` read it from the environment variable
   `WBIT_ANALYSIS_ROOT` and use the path literal only when the variable is not set. The source extracts
   are found through `input_root()` in `common.R`. `04` and `06` add `<analysis root>/r_lib` to the R
   library path, and the trainer imports duckdb from `<analysis root>/python_lib` when duckdb is not
   installed. The scripts refuse to overwrite existing outputs. Run, in this order:
   1. `00_inventory.R`; `01_build_visits_v2.R`; `01c_finalize_visits.R`;
      `01d_build_patient_identity.py`; `01e_finalize_identity_visits.R`.
   2. Move the `derived/visits/<site>_<panel>_visits.parquet` files written by `01_build_visits_v2.R`
      aside, and rename each `derived/visits/<site>_<panel>_visits_identity.parquet` to
      `<site>_<panel>_visits.parquet`, the input of `02` and `03`.
   3. `02_split_and_rank.R`; `03_build_index_pairs.R`; `04_rule_score.R`.
   4. `05_train_fnn.py` (TensorFlow environment, `PYTHONPATH=<analysis root>/python_lib`).
   5. `06_evaluate.R`; `08_make_reporting_outputs.py` (needs pandas).
2. **Supplemental Table 6.** Run `tables/supplemental_table6_ranking_concordance.R`.
3. **Rank bands.** Copy the scripts of `sensitivity_analyses/rank_bands/` into the rank-band working
   folder (the scripts source `auc_functions.R` from there) and run:
   1. 10-ratio bands: `01`, `02`, `03`. Create the baseline root `<BD>/roots/VALIDATE_top10` with
      `config/analysis_config.json` (a copy of the locked configuration) and
      `derived/modeling/Samsung_LFT_paired.parquet` (a copy of the locked file; `run_fnn_bands.ps1`
      copies the other three CBC and LFT files). Then run `run_fnn_bands.ps1`,
      `run_fnn_bands_retrain.ps1`, `04`, `05`, `06`.
   2. 5-ratio bands: `07` and `09`; then `run_fnn_one_root.ps1 -RootName <root> -Panel <LFT|CBC>` for
      every `LFT5_*` and `CBC5_*` root; then `08` and `10`.
   3. 7-ratio bands: `12`; `run_fnn_one_root.ps1` for every `LFT7_*` root; `13`.
   4. Matched sets: `16`; `run_fnn_one_root.ps1` for `LFTM_broad7` and `LFTM_narrow7`; `18`.
   5. Diagnostics: `14` (needs `01`).
   6. Seed roots: `15`; `run_fnn_seed_root.ps1` for every `SEED_top10_*` root (used by the additional
      analyses).
   7. Primary differences: `19` (reads only the locked evaluation outputs).
4. **Additional analyses.** Follow `sensitivity_analyses/additional/README.md`.
5. **Figures.** Run the scripts in `figures/` after steps 1-3; for the check of
   `figure3_supplemental_figure3.R`, also set its `MS` and `SP` placeholders. Then, with `FIG` in
   `pdf_to_tiff600.py` set to the folder holding `Figure 2.pdf` and `Figure 3.pdf`, run
   `python pdf_to_tiff600.py "Figure 2" "Figure 3"` and `python pdf_to_tiff600.py --png "Figure 2"`.

## Data availability

Row-level laboratory data, derived visit and pair tables, and per-record predictions are **not
included and cannot be shared**. The source workspace is pseudonymized rather than anonymous, and
institutional and national privacy regulations prohibit release.

Everything in `outputs/`, `tables/results/`, `sensitivity_analyses/rank_bands/results/` and
`sensitivity_analyses/additional/results/` is an aggregate output: rankings, metrics, bootstrap
summaries and audits. Where reported, the values match those in the article and its Supplemental Data.
The list of source files, the feature schemas and the file, split and feature hashes that the scripts write are not
included.

## Reproducibility notes

- The patient split is a fixed deterministic rule (a salted hash of the patient key; the salt is not
  released), applied before any feature selection.
- All seeds (split, pairing, neural network, bootstrap) are in the locked configuration.
- Bootstrap CIs use 2,000 percentile draws over non-overlapping patient pairs, with common draws across
  configurations and detectors.
  - `sensitivity_analyses/rank_bands/03_bootstrap_rule.R` regenerates the locked draws exactly
    (validated to <1e-12 against `outputs/evaluation/bootstrap_auroc_site_panel.csv`).
  - `sensitivity_analyses/rank_bands/19_main_delta_recompute.R` computes the paired contrasts
    (ratio-augmented minus conventional) directly from that per-draw file.
- The scripts were edited for release (workspace paths, names, comments, and code that the analyses of the
  article do not use) and then rerun in a separate folder.
  - Steps `03`-`08` of `pipeline/` were rerun from the visit tables, including the training of the 12 networks.
    The pair tables, the rule-based and neural-network predictions (scores, thresholds and flags), the test
    metrics and the per-draw bootstrap AUROCs were identical to those of the analysis (all differences 0).
  - The scripts of `sensitivity_analyses/` were rerun on these outputs, except the PowerShell runners that train
    the additional networks: the stored predictions of those networks were used. The results were identical, except
    for rounding differences below 1e-10 in `imp_permutation_importance.csv` and below 1e-7 in the prediction check
    of `imp_gates.csv`. Run times and the file counts and dates of the integrity checks naturally differ.
  - Steps `00`-`02` were not rerun.
- A complete panel is a specimen (barcode) with a result for every analyte of the panel
  (`pipeline/01e_finalize_identity_visits.R`); one complete panel per patient per calendar day is kept.
- In `config/analysis_config.json`, the analysis identifier and the split salt are replaced by placeholders
  (`<analysis identifier>`, `<split salt>`). They are inputs to the patient split and to the pseudonymous
  event, pair and record identifiers, and are not released. The analysis used fixed values of both.
- The rank-band analysis validates its feature reconstruction against the stored features
  (`sensitivity_analyses/rank_bands/results/reconstruction_validation.csv`; maximum absolute difference
  about 1e-14). Its rule-based re-implementation matches the locked prediction scores exactly.
- Rule-based scale. `pipeline/04_rule_score.R` and its copies in the sensitivity analyses divide each centered
  delta by 1.4826 × its median absolute deviation among non-swapped training records (interquartile range
  divided by 1.349 if that deviation is 0, which did not occur). The article's main text calls this value the
  scaled median absolute deviation, and Supplemental Methods S4 gives the factor.
  - 1.4826 is the reciprocal of 0.6745, the 75th percentile of the standard normal distribution, so the scaled
    value is a robust estimate of the SD for normally distributed data (the default of R's `mad()`).
  - The factor is common to all inputs, so mathematically it changes neither AUROC nor the flagged records.
    The rule-based thresholds (`outputs/evaluation/threshold_validation_audit.csv`; Supplemental Table 13A)
    are in these units.
  - The reported values are reproduced exactly only with the factor. With the unscaled median absolute
    deviation, floating-point rounding settles a few exact ties differently (for example, one Ilsan CBC
    ratio-augmented test record that ties the threshold), which changes some values in their last reported
    digit.
- The neural networks of the rank-band analysis were trained with the locked trainer and seed. The
  conventional and top-band networks, retrained alongside the bands, reproduce the main-analysis AUROCs
  (Supplemental Table 8 footnote: within 0.001; the released values are identical): compare `auroc_conventional` and
  the `top01_10` rows of `sensitivity_analyses/rank_bands/results/fnn_dose_ci.csv` with
  `outputs/evaluation/test_metrics.csv`.
  `04_check_fnn_validation.R` compares per-record scores for the Samsung LFT ratio-augmented network.
- On the authors' system (R 4.5.3, Windows), the figure scripts reproduced the article's figure files:
  the PNG and TIFF outputs were byte-identical, and the PDFs differed only in their creation date.
  - Exception: Figure 2. `geom_text_repel()` places its labels without a fixed seed, so a rerun can move
    the CBC labels slightly; the data, lines and ranks are unchanged.
  - The PNG and TIFF of Figure 2 are renders of its PDF (`pdf_to_tiff600.py`).
- Additional-analysis reproducibility notes are in `sensitivity_analyses/additional/README.md`.

## Environment

- R 4.5.3: data.table, DBI, duckdb (1.5.5, locked `r_lib`), fst, jsonlite, digest, dplyr, tidyr,
  ggplot2, ggrepel, patchwork, svglite, MASS. `outputs/manifests/r_packages.csv` and
  `outputs/manifests/r_session_info.txt` are the environment inventory written by
  `pipeline/00_inventory.R`; they leave the duckdb version blank, list packages that the analysis does
  not use (pROC, psych, caret) and do not cover ggrepel, patchwork or svglite.
- Python 3.13: TensorFlow 2.21 (CPU), numpy and duckdb 1.5 for the neural networks and
  `pipeline/01d`; pandas for `pipeline/08`; PyMuPDF and
  Pillow for `figures/pdf_to_tiff600.py`.
- Figure 1 uses the Arial font.
- DuckDB reads and writes all intermediate Parquet files.

## License

MIT; see `LICENSE`.

## Funding

This work was supported by the National Research Foundation of Korea (NRF) grant funded by
the Korea government (MSIT) (RS-2026-25603027).

## Citation

Please cite the article above (citation data: `CITATION.cff`). This repository is archived at
Zenodo: https://doi.org/10.5281/zenodo.25515954.
