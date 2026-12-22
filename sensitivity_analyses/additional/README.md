# Additional sensitivity analyses

Code and aggregate results of the additional sensitivity analyses of *Analyte ratios for delta-check
detection of simulated wrong-blood-in-tube errors* (Clinical Chemistry), described in the Methods
(Additional sensitivity analyses) and Supplemental Methods S5 and S6 and reported in Table 2 (sensitivity
and specificity at the operating threshold), Table 3 and Supplemental Tables 10-21. They use the records, patient
splits, index pairs, threshold rule (specificity ≥0.99 in non-swapped validation records) and common
bootstrap resamples of the primary analysis (`../../pipeline`, `../../config`, `../../outputs`), which
they leave unchanged.

## Notes on the analyses

The rule-based analysis without raw differences (Supplemental Table 12A-B) was added after the results
of Supplemental Tables 10 and 11 were seen.

For ratios alone, the AUROC criterion was met at both hospitals and the sensitivity criterion only at Samsung
Medical Center. The notes in the criterion rows of `results/repsel_noraw_rule_summary.csv` call this "benefit
limited to ranking below the threshold". Supplemental Table 12 does not use this wording, because the
sensitivity of the ICC-selected set exceeded that of the median random set at both hospitals (CIs above 0).

The input-importance analysis (A9) and the analysis of CBC without the red-cell indices (A10) were
specified after the results of the primary and the other sensitivity analyses were known
(Supplemental Methods S6). For A10, the condition that a difference must have the same direction
at both hospitals to be called present was added when the tables were prepared (Supplemental Table 19
footnote), and the expectation for the records flagged only by the ratio-augmented
network was not supported (Supplemental Table 18 footnote).

Exploratory outputs, labelled as such in the Supplemental Data and in the result files:
- the analysis of independent log contrasts (Supplemental Table 12C);
- the 1,000-iteration convergence check of one logistic regression (Supplemental Table 15 footnote).

Entries that the Supplemental Data labels descriptive, for example the reference input sets of
Supplemental Table 12B and the median and 90th percentile of daily volume in Supplemental Table 13D,
are descriptive.

The second training of the cross-site and enriched networks is a quality control (Supplemental Methods
S4; Supplemental Table 16 footnote).

## Labels used in file names and results

- **REPSEL / `repsel_`**: representation and selection analyses (Supplemental Tables 10-12). The input
  sets are:
  - V0 raw differences (conventional) and V1 raw differences + ICC-selected ratios (ratio-augmented);
  - V2 log changes, V3 log changes + ICC-selected ratios, V4 raw + log, V5 raw + log + ICC-selected
    ratios;
  - V6 raw + all 28 LFT ratios, V7 raw + the broad 7-ratio set, V8 raw + random 10-ratio sets
    (k = 1-200), V9 ICC-selected ratios alone, V10 raw + the 10 ratios with the highest training-set
    AUROC.

  In the rule-based analysis without raw differences (`repsel_noraw_rule_*`), V9R and V3R are the random-set
  counterparts of V9 and V3, and V9A and V9F are the AUROC-selected ratios and all 28 ratios alone.
  Shadow roots are named `REPSEL_<panel>_<inputs>[_S<seed>]`.
- **A1-A10**: identifiers of the further analyses. They appear in script names, in the `a1_`-`a5_` file
  prefixes, in gate names and in root names (`A6_SEED_*`, `A6_LFTM_*`, `A7_XS_*`, `A8_ENR_*`).

  | ID | Analysis | Reported in |
  |---|---|---|
  | A1 | Operating characteristics at the threshold, PPV and alert volume | Table 2; Supplemental Table 13A-C |
  | A2 | Learning curves | Supplemental Table 14C |
  | A3 | Cohort flow; daily volume | Table 1 (female, age); Supplemental Tables 2 (attrition), 20 and 13D |
  | A4 | ICC data and weighting | Supplemental Table 21 |
  | A5 | Prior interval | Supplemental Table 17 |
  | A6 | Training seeds | Supplemental Table 14A-B; Table 2 footnote |
  | A7 | Cross-site evaluation | Supplemental Table 16 |
  | A8 | Comparators: (a) Mahalanobis-type distances M1-M4, (b) logistic regression LR1-LR2, (c) enriched network ENR | Supplemental Table 15 |
  | A9 | Input importance (permutation) of the stored networks; simulated LFT records by which network flagged them | Supplemental Table 18 |
  | A10 | CBC without the red-cell indices: ICC-selected ratios and log analyte changes added to the raw differences of the 11 other analytes | Supplemental Table 19 |

- **Result-file prefixes**: `seeds_` (A6), `comparators_` (A8a-b), `enriched_` (A8c), `crosssite_`
  (A7), `imp_` (A9) and `cbcx_` (A10). The A7 scripts, roots folder and run tags use "transport" for the cross-site evaluation
  (`40a_build_transport.R`, `roots_transport/`, `a7_transport_*`).
- **`_R2`** in run groups, root names and run tags (`NODEPT_R2`, `ENR_R2`, `A7_XS_*_NODEPT_R2`,
  `A8_ENR_*_R2`, `a7_transport_NODEPT_R2`, `a8c_enriched_ENR_R2`) marks the second training of a
  network, a quality control; run 1 is the reported result.
- **A9**: networks V0, V1 and V4 are the input sets of the same names above (original seed).
- **A10 arms**: A raw differences of the 11 analytes other than MCV, MCH and MCHC; B raw differences of all
  14 analytes (the conventional inputs of the primary analysis); C = A + the 10 eligible ratios of highest
  training-set ICC among the 11 analytes; D = A + log analyte changes; C3 = A + HCT/RBC, HB/RBC and HB/HCT;
  CD = A + log analyte changes + the 10 ratios; E the ratio-augmented inputs of the primary analysis;
  `R001`-`R200` = A + a random set of 10 eligible ratios. Shadow roots are in `roots_cbcx/`
  (`CBCX_ICC10` for arms A and C, `CBCX_LOG`, `CBCX_IDX3`, `CBCX_LOGICC`, `CBCX_RAND01`-`CBCX_RAND20`,
  `CBCX_REPRO14` for the reproduction gate, and `*_S<seed>`).
- In column names and gate descriptions, `authentic` and `controls` denote non-swapped records.

## Scripts, outputs and where they are reported

| Analysis | Scripts (`scripts/`) | Output CSVs (`results/`) | Reported in |
|---|---|---|---|
| Inputs: log changes, ratio sets, random and AUROC-selected sets (build) | `01_build_repsel_features.R`, `02_check_trainer_contract.py` | `repsel_build_*`, `repsel_lft_random_sets`, `repsel_lft_train_auroc_selection` | Supplemental Tables 10-12 (input sets), 11C |
| Rule-based check | `02_rule_repsel.R` | `repsel_rule_*` | Table 3; Supplemental Tables 10, 11B |
| Neural network: training and evaluation | `run_repsel_queue.ps1`, `run_repsel_root.ps1`, `03_eval_repsel_nn.R` | `repsel_nn_*` | Table 3; Supplemental Tables 10, 11A-B |
| Rule-based check without raw differences; exploratory analysis of log contrasts | `04_rule_noraw.R` | `repsel_noraw_rule_*`, `repsel_exploratory_span_nn` | Supplemental Table 12A-B; 12C (exploratory) |
| Shared code and integrity check | `rule_functions.R`, `auc_functions.R`, `common_draws.R`, `metric_functions.R`, `icc_from_vector.R`, `integrity_check.py` | `integrity_A1_A8` | - |
| A1 Operating characteristics, PPV, alert volume | `10_a1_operating_metrics.R` | `a1_*` | Table 2; Supplemental Table 13A-C |
| A2 Learning curves | `11_a2_learning_curves.R` | `a2_*` | Supplemental Table 14C |
| A3 Cohort flow; daily volume | `12_a3_cohort_flow.R` | `a3_*` | Table 1 (female, age); Supplemental Tables 2 (attrition), 20 and 13D |
| A4 ICC data and weighting | `13_a4_icc_summary_capped.R` | `a4_*` | Supplemental Table 21 |
| A5 Prior interval | `14_a5_interval.R` | `a5_*` | Supplemental Table 17 |
| A6 Training seeds | `30_a6_*` | `seeds_*` | Supplemental Table 14A-B; Table 2 footnote |
| A8a-b Comparators M1-M4, LR1-LR2 | `20_a8ab_mahalanobis_lr.R`; `20_a8ab_lr1_convergence_diagnostic.R` (exploratory) | `comparators_*` | Supplemental Table 15 |
| A8c Enriched network (ENR) | `50a_build_enriched.R`, `50g_eval_enriched.R`, with the `40*` runners and helpers | `enriched_*` | Supplemental Table 15 |
| A7 Cross-site evaluation | `40a`-`40g`, `40_common_draws.R`, `40_metric_functions.R`, `40_integrity_check.py` | `crosssite_*` | Supplemental Table 16 |
| A9 Input importance | `70_export_common_draws.R`, `71_permutation_importance.py`, `72_additionally_detected_records.py`, `73_importance_tables.py` | `imp_*` | Supplemental Table 18 |
| A10 CBC without the red-cell indices | `80_cbcx_ranking_and_random_sets.R`, `81_cbcx_build.py`, `82_cbcx_check_trainer_contract.py`, `83_cbcx_run_queue.ps1`, `83_cbcx_run_root.ps1`, `84_cbcx_evaluate.py`, `85_cbcx_tables.py` | `cbcx_*` | Supplemental Table 19 |

`results/FILES.md` describes every CSV and lists the files that are not released, with checksums.

## Execution order

Folders:
- `AW` is the additional-analysis workspace (`<additional-analysis folder>` in the
  scripts; called `additional_analyses` in comments and result files).
- `BD` is the band-analysis working folder (`<rank-band folder>`; called `band_dose` in comments, labels and result
  files), which holds the scripts of `../rank_bands` and their outputs.
- `scripts/03_...` to `scripts/06_...` of the locked workspace are the scripts of `../../pipeline`.

Copy `scripts/` to `AW/scripts/` and run every script from there. The R scripts source their helpers
from `AW/scripts`, and the queue runners call the root runners there.

Start from an empty workspace:
- scripts 10-14, 71, 72, 80, 81 and 84 stop if their output files exist;
- `30_a6_make_seed_roots.py` does not recreate roots that contain outputs;
- `integrity_check.py` and `40_integrity_check.py` append rows to their CSV files.

A script with a `*_gates.csv` file stops if a gate fails. It writes its result files only after all of its gates
pass, except `01_build_repsel_features.R` and `81_cbcx_build.py`, which write some result files before their last
gates.

Prerequisites:
- the locked workspace (`LOCKED`); the integrity checks also need `outputs/validation/sha256_manifest.csv`, a list
  of the workspace's files with their SHA-256 values that was made outside the released scripts and is not released;
- `BD` with the outputs of `../rank_bands` scripts 01, 14, 15, 16 and 19;
- in `BD`, the trained networks of the roots:
  - `VALIDATE_top10` (created as in the main README, How to run, step 3.1; trained by
    `run_fnn_bands_retrain.ps1`);
  - `SEED_top10_1001` to `SEED_top10_5005` (`run_fnn_seed_root.ps1`);
  - `LFTM_broad7` and `LFTM_narrow7` (`run_fnn_one_root.ps1`).

`BD` also holds `02_rule_dose.R` and `auc_functions.R`, against which the copied functions are checked.

1. `01_build_repsel_features.R`; `python 02_check_trainer_contract.py`.
2. Train the neural networks:
   - `run_repsel_root.ps1 -RootName REPSEL_TFT_RAWBASE -Panel TFT -Configurations "conventional ratio_augmented"`;
   - `run_repsel_queue.ps1 -Exclude REPSEL_TFT_RAWBASE`.
3. `02_rule_repsel.R` (needs step 1 only); `03_eval_repsel_nn.R`; `04_rule_noraw.R`.
4. In this order:
   - `python integrity_check.py before_A1`;
   - `10_a1_operating_metrics.R`, `11_a2_learning_curves.R`, `12_a3_cohort_flow.R` (reads `a1_ppv_alerts.csv`),
     `13_a4_icc_summary_capped.R`, `14_a5_interval.R`;
   - `python integrity_check.py after_A5`.
5. `20_a8ab_mahalanobis_lr.R` (needs step 1); `20_a8ab_lr1_convergence_diagnostic.R`.
6. In this order:
   - `python 30_a6_integrity.py pre`;
   - `python 30_a6_make_seed_roots.py`; `python 30_a6_check_contract.py`;
   - `30_a6_run_queue.ps1 -Kinds gate`; `30_a6_run_queue.ps1 -Kinds "main lftm"`;
   - `30_a6_seed_eval.R`;
   - `python 30_a6_integrity.py post`.
7. Cross-site and enriched networks, in this order:
   1. Integrity before: `python 40_integrity_check.py --label before_A7_A8c --out <file>`, once with
      `AW/results/crosssite_integrity.csv` and once with `AW/results/enriched_integrity.csv`.
   2. Build: `40a_build_transport.R`; `50a_build_enriched.R`; `40f_add_repro_roots.R`.
   3. Contract dry runs: `python 40b_check_trainer_contract_xs.py --manifest <D>/manifest.csv
      --expected-predictors <D>/expected_predictors.csv --expected-records <D>/expected_records.parquet
      --out <file>`, run twice:
      - `<D>` = `AW/roots_transport` with `AW/logs/40b_transport_contract_check.csv`;
      - `<D>` = `AW/roots_enriched` with `AW/logs/50b_enriched_contract_check.csv`.
   4. Department gate: `40d_run_xs_queue.ps1 -RootDir roots_transport -RunGroup DEPT -Tag
      a7_transport_DEPT_final`, then `40e_check_dept_gate.R` (continue only if it passes).
   5. Training with `40d_run_xs_queue.ps1`, one run per row (the evaluation scripts read the status
      files by these tags):

      | `-RootDir` | `-RunGroup` | `-Tag` |
      |---|---|---|
      | `roots_transport` | `NODEPT` | `a7_transport_NODEPT` |
      | `roots_transport` | `NODEPT_R2` | `a7_transport_NODEPT_R2` |
      | `roots_enriched` | `ENR` | `a8c_enriched_ENR` |
      | `roots_enriched` | `ENR_R2` | `a8c_enriched_ENR_R2` |

   6. Evaluation: `40g_eval_transport.R`; `50g_eval_enriched.R`.
   7. Integrity after: `python 40_integrity_check.py --label after_A7_A8c` with the same two files.
8. Input importance (A9; needs steps 1-3, no training):
   - `70_export_common_draws.R` (writes the common bootstrap weights to `AW/results/imp_draws/`);
   - `python 71_permutation_importance.py --site <Samsung|Ilsan> --panel <LFT|TFT|CBC> --network <V0|V1|V4>`
     for V0, V1 and V4 of LFT and TFT and for V1 of CBC (the other CBC networks were not analyzed);
   - `python 72_additionally_detected_records.py`; `python 73_importance_tables.py`.
9. CBC without the red-cell indices (A10; needs step 6 for arms B and E with the additional seeds, and
   `70_export_common_draws.R` of step 8):
   - `80_cbcx_ranking_and_random_sets.R`; `python 81_cbcx_build.py`;
     `python 82_cbcx_check_trainer_contract.py`;
   - `83_cbcx_run_queue.ps1` (45 trainings);
   - `python 84_cbcx_evaluate.py --site Ilsan`; `python 84_cbcx_evaluate.py --site Samsung`;
     `python 85_cbcx_tables.py`.

## Environment

- R 4.5.3 with the locked `r_lib` (duckdb 1.5.5) first in `.libPaths()` (other versions:
  `../../outputs/manifests/r_packages.csv`; MASS 7.3-65 comes with R).
- Python 3.13.5 in `tf_venv` with TensorFlow 2.21 (CPU) and numpy 2.5.2, run with
  `PYTHONPATH=<LOCKED>/python_lib` (Python duckdb 1.5.0), as in the PowerShell runners.
  - Use this interpreter and `PYTHONPATH` for every `python` command above.
  - Set `PYTHONDONTWRITEBYTECODE=1` in the shell before running the steps, so that importing the locked
    trainer never writes into the locked workspace.
- Neural networks are trained only with the locked trainer and its locked settings
  (`../../pipeline/05_train_fnn.py`; `scripts/05_train_fnn.py` in the locked workspace).
  - Training runs in shadow analysis roots.
  - A root's configuration differs from the locked one only as its analysis requires (for example, the
    seed).
- The common bootstrap resamples are regenerated as in `../../pipeline/06_evaluate.R`
  (`set.seed(20260901)`; 2,000 per stratum) and checked against the stored per-draw AUROCs.
- `rule_functions.R` and `auc_functions.R` reproduce the locked computations of
  `../../pipeline/04_rule_score.R` and `../../pipeline/06_evaluate.R` without their input checks; the
  scripts check them against the band-analysis copies and the locked outputs. `icc_from_vector.R` is a
  verbatim copy of the locked function (gate A4-verbatim).

Workspace paths are placeholders, as elsewhere in this repository:

| Variable | Folder | Access |
|---|---|---|
| `LOCKED` | locked workspace | read only |
| `BD`, `BAND` | band-analysis working folder | read only |
| `AW`, `OUT`, `$aw` | additional-analysis workspace | the scripts write there |
| `INPUT` | source extracts (A3 only) | read only |

In `integrity_check.py`, `OUT` is the output file.

Before running, replace every path placeholder:
- `common_draws.R` sets `LOCKED` and `AW` again when it is sourced;
- `40_metric_functions.R` contains the workspace path;
- the PowerShell runners contain the interpreter, `PYTHONPATH`, trainer, root and log paths.

`12_a3_cohort_flow.R` reads the upstream extracts through `ILSAN_EXTRACT_FST` and `SAMSUNG_EXTRACT_CSV`. Set them
to the local file names, which are internal to the hospitals and not released. The data-preparation step that
produced the Samsung source files is not part of this repository.

The code runs end to end only inside the secure environment that holds the source data.

## Reproducibility notes

- The rule-based check, the Mahalanobis-type distances (minimum covariance determinant fit with
  `set.seed(20261022)`), the logistic regressions and the evaluation scripts are deterministic.
- Retraining the 12 networks of the primary comparison with the original seed while no other training
  process was running reproduced their predictions exactly (gate A6-1, `seeds_gates.csv`). The
  locked-seed reference networks of Supplemental Table 10 also matched (`repsel_nn_environment_check.csv`).
- TensorFlow CPU training was not always bit-reproducible, particularly when other training processes
  ran at the same time on the same computer.
  - Two parallel queues were used for most new networks: those of Supplemental Tables 10 and 11 (also
    used in Supplemental Table 12C), except the TFT V0/V1 reference networks, and the additional-seed
    networks of Supplemental Table 14.
  - They are valid fits with the stated seeds and settings, but their exact values may not be
    reproducible bit for bit.
  - To rerun, use one queue (the runners' default). Even then, exact equality is not guaranteed (next
    note).
- The CBC networks of A10 (Supplemental Table 19) were trained in four parallel queues. A network trained
  on all 14 raw differences in the same runs reproduced the stored predictions of the primary analysis
  exactly, with and without the selected ratios (gates G3 in `cbcx_eval_gates.csv`). The permutation
  importances of A9 use the stored networks: predictions recomputed from each network reproduced the
  stored predictions (differences below 1e-6) and flags (`imp_gates.csv`).
- The cross-site and enriched networks (Supplemental Tables 15 and 16) were trained one at a time with
  no other training process running.
  - As a quality control, the 8 department-free cross-site networks and the 8 enriched networks were each
    trained a second time (`crosssite_reproducibility.csv`, `enriched_reproducibility.csv`).
  - 15 of the 16 were identical. One (Ilsan Paik Hospital, TFT, ratio-augmented) differed by at most
    0.0005 in score (4.4e-4).
  - The first training is the reported result.
- The integrity checks (`*_integrity.csv`, `integrity_A1_A8.csv`) re-hashed the locked SHA-256 manifest.
  - They found no file of the locked workspace or of the band-analysis workspace modified on or after
    2026-10-21 00:00.
  - This cutoff is fixed in the integrity scripts and in `20_a8ab_mahalanobis_lr.R`, whose integrity
    gates stop the script. For a rerun, set it to the start of the rerun.

## Data policy

Row-level data, shadow analysis roots, fitted coefficients, per-draw bootstrap output and run logs are
not released (`results/FILES.md`; data availability: `../../README.md`).
Do not set `AW`, `OUT` or `$aw` to a folder inside this repository; `../../.gitignore` also blocks the
workspace's row-level and model folders.
