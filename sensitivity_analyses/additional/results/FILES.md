# sensitivity_analyses/additional: file inventory

The scripts in `../scripts/` and the aggregate CSVs in this folder come from the additional-analysis
workspace (`AW` in the scripts), which also holds the row-level inputs, shadow analysis roots and
per-draw files that are not released. Script names, identifier names (root names, result-file
prefixes, labels in gate descriptions and notes) and comments were edited for release; no numeric result
in any CSV was changed. In addition:
- workspace paths are replaced by placeholders in the scripts and in the path columns of the CSVs
  (`<analysis root>`, `<rank-band folder>`, `<additional-analysis folder>`, `<python environment>`,
  `<data root>`);
- code that the analyses of the article do not use was removed. The edited scripts were rerun, with the stored
  predictions of the networks (`../../../README.md`, Reproducibility notes), and the results were unchanged.
  `crosssite_gates.csv`, `repsel_build_gates.csv`, `repsel_noraw_rule_summary.csv` and
  `comparators_lr1_convergence_diagnostic.csv` are the files of the rerun, which differ from the original ones only
  in labels and descriptions; the other files are those of the original analysis;
- in `../scripts/12_a3_cohort_flow.R` the hospital-internal file names of the source extracts are replaced by the
  placeholder variables `SAMSUNG_EXTRACT_CSV` and `ILSAN_EXTRACT_FST`, defined near the top of the script;
- the `expected_units` label of total T3 is shortened to "Samsung ng/dL, Ilsan ng/mL" in
  `../scripts/40a_build_transport.R` and in the file it writes, `crosssite_unit_checks.csv`.

The repository stores these files without line-ending conversion (`-text` in `../../../.gitattributes`),
so the checksums below hold on any checkout.

A CSV is included if:
- every row is an aggregate (summary statistics, gate results, counts, per-variant, per-seed, per-set or
  per-model metrics, random-set definitions, learning-curve values per epoch);
- it contains no fitted regression coefficients or network weights (input centres, scales and
  imputation medians, thresholds and fit summaries are included);
- it is not mainly a text restatement of interpretation rules.

Every CSV was inspected; none contains record- or patient-level rows, record identifiers, dates of
individual records, or per-record scores or flags. Identifier names occur only as column names inside
gate descriptions, and the timestamps in the `*_integrity.csv` files are the times the checks were
run. "Gates" files list the checks that a script had to pass (see `../README.md`, Execution order).
Supplemental Table numbers refer to the Supplemental Data of the article; the labels (V0-V10, A1-A10,
file prefixes) are explained in `../README.md`.

## Included (87 CSV files)

### Input representation, ratio selection and number of inputs (Supplemental Tables 10-12)

The rule-based analysis without raw differences (`repsel_noraw_rule_*`) was added after the results
of Supplemental Tables 10 and 11 were seen. Files and rows labelled
exploratory are exploratory.

| File | Rows | Content | Used in |
|---|---:|---|---|
| repsel_build_gates.csv | 163 | Feature-build gates: record joins, reconstruction of raw and ICC-ratio deltas against the stored locked features, record order and uniqueness | Quality control |
| repsel_build_feature_summary.csv | 106 | Per input feature: type, ICC rank, missing fractions, imputation median, rule and neural-network centre and scale (non-swapped training records) | Quality control |
| repsel_lft_random_sets.csv | 400 | Definitions of the 200 random 10-ratio LFT sets per site (set.seed(20261021)): ranks, feature ids, overlap with the ICC top 10, mean ICC, use for the network | Supplemental Tables 11B, 12 |
| repsel_lft_train_auroc_selection.csv | 56 | Training-split univariate AUROC of each of the 28 LFT ratio deltas; AUROC-based top 10 versus ICC top 10 | Supplemental Table 11C |
| repsel_rule_gates.csv | 28 | Rule-based check gates (verbatim functions, random-set regeneration, V0 equal to the locked rule, V7 equal to the band analysis, common draws) | Quality control |
| repsel_rule_auroc.csv | 434 | Rule-based check: AUROC (95% CI), threshold, sensitivity, specificity for V0-V10 and the 200 random sets | Supplemental Tables 10A, 11B |
| repsel_rule_contrasts.csv | 62 | Rule-based contrasts, ΔAUROC (95% CI); rank and percentiles of the ICC-selected set among the random sets | Supplemental Tables 10B, 11B |
| repsel_rule_random_sets.csv | 400 | Rule-based metrics of each random set added to raw differences (V8), gain over V0, V1 minus set | Supplemental Table 11B |
| repsel_rule_flags.csv | 434 | Per input set: threshold and counts of flagged test records, records gained and lost relative to V0 (counts only) | Supplemental Tables 10 and 11 footnotes |
| repsel_nn_auroc.csv | 154 | Neural network: AUROC (95% CI), threshold, sensitivity, specificity per input set and training seed | Supplemental Tables 10A, 11A |
| repsel_nn_contrasts.csv | 182 | Neural-network contrasts per seed | Supplemental Tables 10B, 11A |
| repsel_nn_seed_summary.csv | 30 | Mean, SD and range across the 6 seeds (20260822, 1001-5005) | Supplemental Table 11A |
| repsel_nn_random_sets.csv | 40 | Neural-network AUROC of each random set k = 1-20 and gain over V0 | Supplemental Table 11B |
| repsel_nn_random_sets_summary.csv | 2 | Rank of the ICC-selected set among the random sets; ICC set minus median random set (95% CI) | Supplemental Table 11B |
| repsel_nn_environment_check.csv | 8 | Locked-seed reference networks versus the locked predictions (maximum absolute score difference) | Quality control |
| repsel_noraw_rule_gates.csv | 17 | Gates of the rule-based analysis without raw differences | Quality control |
| repsel_noraw_rule_sets.csv | 800 | Rule-based metrics of each random set without raw differences (ratios alone; log changes + ratios), with mean ICC, analytes covered and contrasts spanned | Supplemental Table 12A, 12C |
| repsel_noraw_rule_summary.csv | 143 | ICC-selected set versus the 200 random sets (rank, percentiles, difference from the median random set with 95% CI), criterion outcomes, reference sets; rows labelled "Exploratory" hold the Spearman correlations and span-group medians | Supplemental Table 12A-B; 12C and its footnote (exploratory rows) |
| repsel_exploratory_span_nn.csv | 408 | Exploratory: per ratio set, analytes covered, independent log contrasts spanned, mean ICC, neural-network and rule-based AUROC | Supplemental Table 12C footnote (exploratory; per-set values) |

### Further analyses (Table 2; Supplemental Tables 13-17, 20 and 21)

| File | Rows | Content | Used in |
|---|---:|---|---|
| integrity_A1_A8.csv | 6 | Integrity check before script 10 and after script 14: locked SHA-256 manifest re-hashed; modification-time check of the locked and band-analysis workspaces | Quality control |
| a1_gates.csv | 84 | Gates of `10_a1_operating_metrics.R` (including common draws) | Quality control |
| a1_operating_point.csv | 24 | Per detector, site, panel and configuration: threshold, sensitivity and realized specificity (95% CI), false alerts per 10,000 non-swapped records (this file only), partial AUROC | Supplemental Table 13A |
| a1_ratio_minus_conventional.csv | 12 | Ratio-augmented minus conventional at the threshold: Δsensitivity, Δspecificity, Δpartial AUROC, ΔPPV and Δalerts at 0.1%, records gained and lost, operating-region label (`operating_region` applies the partial-AUROC rule only; rows with `flagged_records_identical` = TRUE are shown as "unchanged" in Supplemental Table 13B) | Supplemental Table 13B |
| a1_ppv_alerts.csv | 72 | Expected PPV, alerts per 10,000 results and alerts per detected WBIT at assumed prevalences 0.05%, 0.1%, 0.5% | Supplemental Table 13C |
| a1_flag_sets.csv | 24 | Counts of flagged test records by record class with conventional and ratio-augmented inputs (both, ratio only, conventional only) | Supplemental Table 13B |
| a1_table2_values.csv | 12 | Values of Table 2 (AUROC, ΔAUROC with 95% CI, sensitivity with 95% CI, specificity), numeric and formatted (the formatted sensitivity columns are rounded to 2 decimals; Table 2 gives sensitivity to 3 decimals) | Table 2 |
| a2_gates.csv | 24 | Gates (20 epochs, seed, batch size; training-history hash) | Quality control |
| a2_learning_curve_summary.csv | 12 | Per network of the primary comparison: epoch of minimum validation loss, validation loss and approximate AUC at epochs 15 and 20, overfitting and still-improving flags | Supplemental Table 14C |
| a2_learning_curves_long.csv | 240 | Per epoch (1-20): training and validation loss, approximate AUC, accuracy and AUPRC of the 12 networks | Supplemental Table 14C (source values) |
| a3_gates.csv | 55 | Gates (split rule reproduction; counts equal to the locked split counts and identity audit) | Quality control |
| a3_cohort_flow.csv | 16 | Patient counts from any result to paired patients and inclusion fractions, all splits and test split | Supplemental Table 20A; Supplemental Table 2 attrition (test rows); cohort totals in the Results (All panels rows) |
| a3_specimen_coverage.csv | 12 | Complete daily panels with at least one and at least two earlier complete panels | Supplemental Table 20B |
| a3_selection_characteristics.csv | 48 | Visit-type shares, female share, age and earlier-panel summaries for each selection stage | Supplemental Table 20C; Table 1 (female, age: scope test, group d_paired_index_specimens) |
| a3_daily_volume.csv | 24 | Eligible panels per day (mean, median, 90th centile) and expected alerts per day at 0.1% prevalence | Supplemental Table 13D |
| a4_gates.csv | 19 | Gates (verbatim ICC estimator; the unrestricted variant reproduces the locked ICCs; training counts) | Quality control |
| a4_icc_data_summary.csv | 6 | Training-set data used for ICC estimation (patients, panels, panels per patient, intervals between panels) | Supplemental Table 21A |
| a4_icc_variant_rankings.csv | 764 | Per ratio: ICC and rank under the original estimator, latest 2, latest 5 and equal patient weight | Supplemental Table 21B (source values) |
| a4_icc_variant_summary.csv | 18 | Per variant: overlap with the original selection, Spearman ρ, ratios entering and leaving, robustness label | Supplemental Table 21B and its footnote |
| a5_gates.csv | 66 | Gates (recipients found, intervals ≥1 day, both records in one stratum, pooled strata reproduce the stored per-draw AUROC) | Quality control |
| a5_interval_distribution.csv | 12 | Distribution of the interval from the most recent earlier panel (all splits and test) | Supplemental Table 17A (all splits) and its footnote (test split) |
| a5_interval_strata.csv | 60 | Per interval stratum: AUROC by configuration, ΔAUROC (95% CI), sensitivity and specificity at the threshold | Supplemental Table 17B |
| a5_interval_heterogeneity.csv | 12 | ΔAUROC(>365 days) minus ΔAUROC(shortest interpretable stratum), 95% CI | Supplemental Table 17C |
| seeds_integrity.csv | 2 | Integrity check before and after the training-seed analysis | Quality control |
| seeds_gates.csv | 292 | Gates (A6-1 locked-seed retraining reproduces the locked predictions, reuse of earlier seed networks, configurations, thresholds and seeds, trainer-contract dry run, common draws) | Quality control |
| seeds_models.csv | 176 | Per network and seed: AUROC (95% CI), threshold, sensitivity, specificity, partial AUROC, source root | Supplemental Table 14 (source values) |
| seeds_deltas.csv | 66 | Per seed: ΔAUROC (95% CI), bootstrap SD, Δsensitivity, Δspecificity | Supplemental Table 14 footnote (per-seed values; summarized in 14A) |
| seeds_summary.csv | 12 | Across seeds: mean and SD of AUROC and ΔAUROC, counts of seeds with CI above or below 0, SD across seeds relative to bootstrap SD | Supplemental Table 14A; Table 2 footnote |
| seeds_lftm.csv | 66 | Per seed: broad and narrow 7-ratio LFT set contrasts | Supplemental Table 14B (source values) |
| seeds_lftm_summary.csv | 12 | Across-seed summary of the broad and narrow set contrasts | Supplemental Table 14B |
| comparators_integrity.csv | 2 | Integrity check before and after the comparator analysis | Quality control |
| comparators_gates.csv | 169 | Gates (integrity, verbatim functions, inputs equal to the locked features, M4 = M3, M2 basis extension, thresholds, common draws) | Quality control |
| comparators_fit_log.csv | 24 | Fit details: inputs, fitted columns, MCD settings and messages, basis and dropped ratios, glm convergence, threshold | Supplemental Table 15 footnote |
| comparators_auroc.csv | 40 | Mahalanobis-type distances M1-M4, logistic regressions LR1-LR2 and the primary detectors: AUROC (95% CI), sensitivity and specificity (95% CI) | Supplemental Table 15A (M4, identical to M3, and the primary detectors are not shown there; see the Table 15 footnote, Table 2 and Supplemental Table 10A) |
| comparators_contrasts.csv | 36 | Within-comparator ratio contrasts and secondary contrasts: ΔAUROC, Δsensitivity, Δspecificity (95% CI) | Supplemental Table 15B-C (M4 − M3, 0 for every measure, not shown) |
| comparators_lr1_convergence_diagnostic.csv | 1 | Exploratory convergence check of the Samsung LFT LR1 fit with up to 1,000 iterations: convergence flag, deviance path, test AUROC and sensitivity compared with the reported fit | Supplemental Table 15 footnote (exploratory) |
| enriched_integrity.csv | 6 | Integrity check before and after the cross-site and enriched-network analyses | Quality control |
| enriched_gates.csv | 136 | Build and evaluation gates of the enriched network | Quality control |
| enriched_auroc.csv | 16 | Enriched network with and without ratios and the locked networks: AUROC, partial AUROC, sensitivity, specificity (95% CI) | Supplemental Table 15A (enriched networks; the locked networks are in Table 2) |
| enriched_contrasts.csv | 64 | Within-comparator and secondary contrasts (95% CI) | Supplemental Table 15B-C |
| enriched_reproducibility.csv | 8 | First versus second training of each enriched network (maximum score difference, threshold, AUROC) | Supplemental Methods S4 (quality control) |
| crosssite_integrity.csv | 6 | Integrity check before and after the cross-site and enriched-network analyses | Quality control |
| crosssite_gates.csv | 235 | Build and evaluation gates of the cross-site evaluation | Quality control |
| crosssite_unit_checks.csv | 11 | Median current levels at the two sites, their ratio and the allowed range (unit harmonization) | Supplemental Table 16 footnote |
| crosssite_auroc.csv | 40 | Cross-site (A to B), B to B reference and B locked AUROC and partial AUROC (95% CI) | Supplemental Table 16A |
| crosssite_contrasts.csv | 160 | Cross-site (transport) and department contrasts; ratio-augmented minus conventional under cross-site evaluation | Supplemental Table 16A-B |
| crosssite_operating.csv | 56 | Operating points at the developing hospital's threshold and at the recalibrated threshold | Supplemental Table 16C |
| crosssite_unseen_categories.csv | 32 | Categorical levels not seen in training, their shares, and AUROCs after excluding the affected pair blocks | Supplemental Table 16 footnote |
| crosssite_reproducibility.csv | 8 | First versus second training of each department-free cross-site network | Supplemental Methods S4; Supplemental Table 16 footnote (quality control) |

### Input importance and CBC without the red-cell indices (Supplemental Tables 18 and 19)

| File | Rows | Content | Used in |
|---|---:|---|---|
| imp_gates.csv | 56 | Gates of `71_permutation_importance.py` (threshold rule, stored predictions and flags reproduced, per-draw AUROC of the stored predictions) | Quality control |
| imp_permutation_importance.csv | 321 | Per network, site, panel and input or group of inputs: decrease in test AUROC and in sensitivity when the input is permuted (mean of 20 permutations, 95% CI), baseline metrics, rank among single inputs | Supplemental Table 18A-C |
| imp_lft_ratio_ranking.csv | 20 | Selected LFT ratio changes of the ratio-augmented network ranked by importance, with training-set ICC rank and single-input test AUROC | Supplemental Table 18A |
| imp_lft_ratio_site_agreement.csv | 5 | Spearman correlations: single-ratio importance between hospitals, and importance with ICC and with single-input AUROC | Supplemental Table 18 footnote |
| imp_detected_gates.csv | 8 | Gates of `72_additionally_detected_records.py` (standardized raw differences reproduce the rule-based score; rule on log changes reproduces the V2 sensitivity) | Quality control |
| imp_detected_classes.csv | 24 | Simulated test records by whether the conventional and the ratio-augmented network flagged them: counts and summaries of the largest standardized raw difference and log change (LFT and TFT) | Supplemental Table 18D (LFT) |
| imp_detected_largest_log_change.csv | 132 | Per class of records: number and share of records whose largest standardized log change was that of each analyte | Supplemental Table 18D (LFT) |
| cbcx_ratio_ranking.csv | 69 | Eligible ratios among the 11 CBC analytes other than the red-cell indices, in order of training-set ICC, with the 10 selected and the 3 index-equivalent ratios marked | Supplemental Table 19A |
| cbcx_random_sets.csv | 400 | The 200 random sets of 10 eligible ratios per hospital (fixed seed; the first 20 are used for the neural network) | Supplemental Table 19E |
| cbcx_analyte_eligibility.csv | 22 | Share of training-set visits with a positive value for each of the 11 analytes, and eligibility for a log change | Supplemental Table 19 footnote |
| cbcx_build_feature_summary.csv | 115 | Per input: missing fraction before imputation, imputation median, centre and scale for the rule-based check and the network | Quality control |
| cbcx_build_gates.csv | 68 | Gates of `81_cbcx_build.py` (reconstruction of raw differences and ratio changes, positive fractions, record order, shadow-root contents) | Quality control |
| cbcx_eval_gates.csv | 46 | Gates of `84_cbcx_evaluate.py` (arms B and E reproduce the primary analysis; a network retrained on 14 raw differences reproduces the stored predictions; trainer contract) | Quality control |
| cbcx_arm_metrics.csv | 538 | Per detector, site, arm and seed: number of inputs, test AUROC (95% CI for the original seed), threshold, sensitivity and specificity; includes the random sets | Supplemental Table 19B |
| cbcx_contrasts.csv | 44 | Contrasts between arms: differences in AUROC and sensitivity with 95% CIs, records whose flag differs, summary over 6 seeds for the network, and whether the difference is present at the hospital | Supplemental Table 19C-D |
| cbcx_seed_contrasts.csv | 120 | Neural network: each contrast for each of the 6 seeds | Supplemental Table 19D (source values) |
| cbcx_random_sets_metrics.csv | 440 | AUROC, sensitivity and specificity of arm A plus each random ratio set, with the set's mean ICC and its overlap with the selected and index-equivalent ratios | Supplemental Table 19E (source values) |
| cbcx_selection.csv | 24 | Arm C versus the random sets: rank, percentiles, difference from the median random set with 95% CI; Spearman correlations of random-set performance with mean ICC and with the number of index-equivalent ratios | Supplemental Table 19E |
| cbcx_index_agreement.csv | 6 | Correlation between the change in each reported red-cell index and the change in its computed log-ratio (non-swapped training records) | Supplemental Table 19 footnote |

## Not released

| File or folder of the workspace | Reason |
|---|---|
| comparators_lr_coefficients.csv | Fitted coefficients of the logistic regressions LR1 and LR2; fitted regression coefficients are not released and are not reported in the Supplemental Data |
| comparators_interpretation.csv, enriched_interpretation.csv, seeds_panel_rules.csv | Text restatements of interpretation rules and their outcomes; the numeric results are in the included files, and the rules and outcomes are stated in the Supplemental Data |
| 7 .rds files: `repsel_rule_`, `repsel_nn_`, `repsel_noraw_rule_`, `comparators_`, `seeds_`, `crosssite_` and `enriched_bootstrap_draws.rds` | Per-draw bootstrap output; the summaries are in the included CSVs |
| features/, roots/, roots_seed/, roots_transport/, roots_enriched/, roots_cbcx/ | Row-level data, trained models and predictions |
| results/imp_draws/ (bootstrap weights of the common resamples), results/imp_parts/ and results/cbcx_parts/ (per-run and per-hospital parts, per-draw AUROCs) | Intermediate files; per-draw bootstrap output is not released, and the combined values are in the included CSVs |
| cbcx_tables_draft.md | Text layout of Supplemental Table 19 written by `85_cbcx_tables.py`; the values are in the included CSVs |
| logs/ | Run logs |

## Checksums (SHA-256)

Paths are relative to `sensitivity_analyses/additional/`.

```
8b5fad65b21707ec012aaffd79b8fe864ab5c095531f388f41e0db3a02a20368  scripts/01_build_repsel_features.R
1e7e1ad26e7daca5a289299769ef49964dc8c4eb3eaddf200899a2bc2d17aa1d  scripts/02_check_trainer_contract.py
3d35521e0e04da7f51dd211876d78efd570acaaab99fad5c18a2badb08c8dfee  scripts/02_rule_repsel.R
995bd86d54d9e801fa5a48024666e0f4729d5ac39638129e0030ddf1c81ae766  scripts/03_eval_repsel_nn.R
363b02e0a5e3f64e7d418a2d7e1c831a90f0cf524d7113054d10cb8ebc6be423  scripts/04_rule_noraw.R
b6aa99cd2a4afab0c6b342f65ce308cf944be03e5833e1cf95d825b599428e98  scripts/10_a1_operating_metrics.R
760d96096f1d94caa0c5cd97bce2fd1c0700945191d4458da8a06f8a68d8ad13  scripts/11_a2_learning_curves.R
2620015bf368f3f90da4a623c35d610e0dba33d18a94f32063e3646e9bc0909a  scripts/12_a3_cohort_flow.R
fe747ddaac18101f32257bc667c5a1527a05de9ea30c27512a2d177b1ec24fca  scripts/13_a4_icc_summary_capped.R
dd064eb156e5c92c52f674139ea20b65597d30626a919d64b5747f74809f53bd  scripts/14_a5_interval.R
b26319c3ff8926826fa44a4e26d07f6830708d9fea84511089e4d66ec84ee809  scripts/20_a8ab_lr1_convergence_diagnostic.R
1c5d297bc79d7db25e4ee033d171104376836f4561fba8c03297c5ee4b350e8e  scripts/20_a8ab_mahalanobis_lr.R
3aec24b4cfcd156526c8a197849985b644c1d1338b849935272d81fe3eafe922  scripts/30_a6_check_contract.py
393117f82b2dac25957ed834bdcc9dd428310bacea822a11dd0fe1f0e91ac2c0  scripts/30_a6_integrity.py
a031a600c549b213ef98852c788e255a8b969a3a485674a803a75bf82b9a38f2  scripts/30_a6_make_seed_roots.py
0d58b3f7bd8febb9edd1aa0c497af5bac209971c1e42fdfec5317512c5804452  scripts/30_a6_run_queue.ps1
4f3d69d6202c4559ef2e6cdc2add04e4ccb9ed2146f092b47b82ce3596ba39d1  scripts/30_a6_run_root.ps1
0a4aa9bd50776261934a86079a11ae3ab874b35ee2b620bd915748ea998e8f5d  scripts/30_a6_seed_eval.R
a76a793617ed787abb120a245a366cce0d06067f8788732c7be897fab53a5fc6  scripts/40_common_draws.R
683b1e8146dde1bd33a76345113b84228de83b3a9569e43f640d37c9f12800b6  scripts/40_integrity_check.py
fa620bee5a68313212cffc9cc5a778dff9069bed0396b0fe68966dcd4954a76f  scripts/40_metric_functions.R
f93ec8b0f8e19d2fe669b79b355c266090aab57492906017c93ec628b623d9b6  scripts/40a_build_transport.R
f681ff9e54f52c2219947db08db2740226aa3858a5e1c6045fb662927356308a  scripts/40b_check_trainer_contract_xs.py
1926dbb207d463ebaa58012b4efd4ada29e7c93c82cd4db2580a8d2046391e40  scripts/40c_run_xs_root.ps1
d039250a39fb08e6b9b186f0a0529d878c0bfae8e1e0ceb2f00b99881a24c00b  scripts/40d_run_xs_queue.ps1
c7b9c621bbf3b460e47f61df767953232d6f316d25be88aaf358d04f9857a5eb  scripts/40e_check_dept_gate.R
26fd4c0d81918445265eada3e010ee77a561f8572cc2dfcefc2360c47f0acea9  scripts/40f_add_repro_roots.R
7cf7528dbab757d36e3a333da3a29a1265a4d2f694f7482b6fee08e58abd0b68  scripts/40g_eval_transport.R
dd2efd691c49e82c773b8fa68636d09a3d11bb9756f810b73eb264187e7c1e85  scripts/50a_build_enriched.R
65206069fad7d5dfb839394cb52226f92b3fa8a2876ef4a542838ae09af943a7  scripts/50g_eval_enriched.R
4d62b5645b3d802e979958ada68c36158acb7524541464d0fde4c7ab46f22879  scripts/70_export_common_draws.R
5fa2b2cd6675043d8986912b7245866af093c7011a451fdfd34208271be2f2cf  scripts/71_permutation_importance.py
a2acda56b119b2d42a008fc59b15fd637eac6c1a803ca5985097ca57567c8acd  scripts/72_additionally_detected_records.py
42fd8e7ce5b408c84d0082753636a69a8006582b5c28522911d24ebcaeaf0a94  scripts/73_importance_tables.py
70cf37f75fbf092768c75978fc7416c2ef8c209a108c39209603f7c238b58f16  scripts/80_cbcx_ranking_and_random_sets.R
4c9bf898af96e83237f97188dee0ef535b1bf2c4d56e7874227d8e1f4afa5c70  scripts/81_cbcx_build.py
6be87d3f97bcc7f67f612b8e626cfac2a48ff7b3bd66598948905db4804c7b8f  scripts/82_cbcx_check_trainer_contract.py
db9b401a84ebdee36aaca5ecbfce85ac999e60198bc2b032bc5540089681b74c  scripts/83_cbcx_run_queue.ps1
142bc72b01201548c34565c8e2d47beabf64efd09bf1705cab2645dd90a39780  scripts/83_cbcx_run_root.ps1
01015b61dc51d5948fd63fd6fb5e98eb5d342d809d99fa5bff8f9e5f84cae4d8  scripts/84_cbcx_evaluate.py
8b72186ccfb13f75dbaadc99cad0ecaa4de02093caa54f1ed41e33ba7acd73e9  scripts/85_cbcx_tables.py
a4094dc211d2248a0b98ce03edb45e2a4ae11bd63b4cdd4eb037665bf24da466  scripts/auc_functions.R
f126cbe890f3e2f11b863c517e6e758627781d6e755208853924d3e41a31c807  scripts/common_draws.R
83ab88068dc647ac93698b9f67ee21bc9d2d09e103e5548bbb60f1e1b8092d44  scripts/icc_from_vector.R
2cc4377d0beff1a325a7bd4dc5113c58dad2728a7a33e888ced0e0bb31732df1  scripts/integrity_check.py
9509ef709885828b15e7b89a3b73ede56e84e4b4239639ffa5b87f1256d770ed  scripts/metric_functions.R
97b620a36dd003754e80d84451cf5654708fe2650aed1995f1975f24b063fed6  scripts/rule_functions.R
5fd7c2a521d66c1befb491b13ea36500ebc28cfd98138a585fffbdbe9eb4c864  scripts/run_repsel_queue.ps1
44028a5157378eace86346e2b00c554abc25ed478c5a9ece1d28b0dd33d105d8  scripts/run_repsel_root.ps1
239ea36fa8a7fee72cd83159b92c5d0d01d269a8708f9e3a2a554a28981039aa  results/a1_flag_sets.csv
45f4b748fa39edfcf6844e40b29a3b4cf89a8eedfea2424e312a3769c1fbec4f  results/a1_gates.csv
d3c7301a0afc7f2791882385a183a5d331bf89a8192a4edcea05bc3cacb5cfed  results/a1_operating_point.csv
c7815ea2c9e0adeacc1536920d747e60a41156ff7fb5bf3e968a4bdeba251278  results/a1_ppv_alerts.csv
4c87c1c8cfa31106ff06378c327c9bcbf526c96ca7cca00ad9540b37bfd808f7  results/a1_ratio_minus_conventional.csv
da829d341f5c2e53e5383527cbae668be4c1927e94e49549f29a9744529ec9d0  results/a1_table2_values.csv
dab9b3bf1e3f03956e82f4b62edf0814b5f9a25f8f71f454e9bc236378d973e0  results/a2_gates.csv
436cd5e75762c2148b29e960bff6692340e6749aedb929141b548a9ef6e739f3  results/a2_learning_curve_summary.csv
703740b8e77db713f649aa8fb714921468a0388b73560536575e17260ed67291  results/a2_learning_curves_long.csv
40e6750bd9163faf14e4274846004da0fe5a2df296917ec8dc490ad064b4640b  results/a3_cohort_flow.csv
11e55e4c7d292c23f9c7f897bd06e05a82bff47b3d085df095c9ad3a1b282153  results/a3_daily_volume.csv
8347a94027381787e0f77f174068600129f2527236f878780410e68d9b078aa9  results/a3_gates.csv
15f6766628c82e90fbd49425988a18b41296a4512061ad11b62c20627c6ab917  results/a3_selection_characteristics.csv
102f7bf50afcba57ea2d2e682d0c77160bf22c19213fc6c1a5e07198f959f85a  results/a3_specimen_coverage.csv
76f2a403f34554a5b6be231628ec2495ccf2bc837b0d3185dfccb38fa5517ebd  results/a4_gates.csv
509749079166a00ab931736f195c4492a481c771eaf98d8b70f0cd5bdff14bca  results/a4_icc_data_summary.csv
3a0a50f381846b9361a4e3e9adf3b8a0ebf12c5aeb13e77e489b7fb75c621689  results/a4_icc_variant_rankings.csv
4979570fb1b6dbc4083904726f0094b5168499f2b7081f9cb2e5c21d0af8357c  results/a4_icc_variant_summary.csv
596a1a82bf27b60bce5337e426da3dfb2b5960dfcc12b52ac6a85be4a829ddc5  results/a5_gates.csv
1482084e1b6b6e60954a4a7e3796c0ab3bccc8398f43b29fad62f5d55916ef12  results/a5_interval_distribution.csv
7680548c99a82ac7266a0fb3926ef21618d89aa1739ac04fb1bc2f1902dfa1f4  results/a5_interval_heterogeneity.csv
8528ff2135e3f614f350d0082bd5eca8f5e2653a3f65e6b2dd6ef440552dbe03  results/a5_interval_strata.csv
afce035acfe2311a19b6be79039c33e303e70621051253ec396c742a6b640321  results/cbcx_analyte_eligibility.csv
562e8a9e8ec8dea75bb2cad0502fc71cd73d7d6d0a11f0211afeed0b81358642  results/cbcx_arm_metrics.csv
1b5ae9e1ee2b8faa2794cbb79aaf471f6c165cb29f671951c2cb3311ac3af90a  results/cbcx_build_feature_summary.csv
572ba92de09ff31d08c4f2771f33ad7195cc8e4c717742211c0a05b906d6d097  results/cbcx_build_gates.csv
96d0ac52f33addc32b277ed0c662921ef12a6233e52f7b9ec8f426f34c1a3f6e  results/cbcx_contrasts.csv
5652838e3cab1ea94f1cd4c0ca9e08dc926d797775d4723782be3f6bcb13a6bb  results/cbcx_eval_gates.csv
67cb8bdef221dab2adaa7b7c42e64232e1e928e073b1c9008c6304037be50f21  results/cbcx_index_agreement.csv
77eea497f97aa71717675ca25738f9322556b1aadff2f517005d486052e507b5  results/cbcx_random_sets.csv
c1847d0bd582346afc5c1ffc89945778ac2f06d544612e9881a772ca7f3ca4f0  results/cbcx_random_sets_metrics.csv
61f6af66de8d5c256b47dd39f3ec09a15fd0d4ee3f1c83e2c360a6e636304765  results/cbcx_ratio_ranking.csv
80559ec33b4db0a5ea78a16fe7ac106aacc713acda9869cef8c3bb76f2dfd4ca  results/cbcx_seed_contrasts.csv
ae5e1b0929a79af9038f571a0d52f8e0aa7dfda225c28b2bb1dd99dd39d3a6f4  results/cbcx_selection.csv
9c300a7cac73a98b7215977015ff6f1b494ddfa1584a1d08d7e8a47d47e25407  results/comparators_auroc.csv
8ad143929e861a187812f9a071aa23ec655f5ceb52db52465816d54e9f096a42  results/comparators_contrasts.csv
cf64e8a267c98df2b133c58a4aaf192b61d871e298d61a1b40af933ebfe5bf36  results/comparators_fit_log.csv
93ad3a5cc0c62b1348627a76ae580eb924120b954cbc33246d2ac855e700aba5  results/comparators_gates.csv
0af2cf23a14278f66511e9fe9ff8af38e7c0529652609bba053c7bbcb4ea765d  results/comparators_integrity.csv
8226d9fcd7511d52327d76f0b9032d90c87e36c20555985d0d778ce46f8a54f8  results/comparators_lr1_convergence_diagnostic.csv
2d43d24c0acc58992e32245d7892086fe004f774bd9312238fab7ccc7e87d995  results/crosssite_auroc.csv
5ee134e0866af09c3cc05fb8c4876e69c1199287c23cec98c1b920180652efaa  results/crosssite_contrasts.csv
b9f11f4e48691a9d354c0ace24cba78df1775a507f9b6f0833f86694f268d9b3  results/crosssite_gates.csv
e4d7e544dd9ae68332e3da6aeee1a608b7db5513ac1fed50644809136b93a677  results/crosssite_integrity.csv
739c2250616868c93069fdd9d6f2a830fc90fcea2923492c8d67f247fbc0c188  results/crosssite_operating.csv
0574f74f053867616ffaa230d2e5345d3a6da0c86b4b4a92d19d3efd9860e79c  results/crosssite_reproducibility.csv
cdbe5af7f58a0d1feebb5ff64e7b1600d92e8f4412b1ce55cbfd1f8fb7f8d879  results/crosssite_unit_checks.csv
fae3090cab6feb387b83b012ea25945a10eb62d4287351d8460c8e479a47b587  results/crosssite_unseen_categories.csv
80681ff5dd6572bf1e1b4548e9eae8ba6e0094e2766ea871f61d162b3ab7deb8  results/enriched_auroc.csv
e2ff3ad3c1796ca1347e60b39899487aad25db5526f387301e63754f3d7f6aef  results/enriched_contrasts.csv
4207e924a6e0bf2f34c21664bbca4d7085d836443c940da91f3aad1d81826c3b  results/enriched_gates.csv
592d07c7aec92fbded384344adb91f019e51c71544d32cf6c1e50d60a0846913  results/enriched_integrity.csv
d106b7ff991171bbc936741c756e6d4a854f57340823d58a560817b072287ee5  results/enriched_reproducibility.csv
27061f95fea7ae17da8c27e71b26805e6ef00f61247d59aeed47065195950f76  results/imp_detected_classes.csv
5257145947420f284010668eb8aef3c9831ef9dc045df6942dba6abf4cac05a3  results/imp_detected_gates.csv
a88e7e587432e7292820228974233448319f29cec9ea777e3ff19b1ebb53765f  results/imp_detected_largest_log_change.csv
81396eb32cb6448c8fd91c62b05aa897cf8fe9890995238e59d5e1eace94537a  results/imp_gates.csv
235014b9599121e7bb96cc556fc0f41edee24bdf70309469ffec95bf08b945a9  results/imp_lft_ratio_ranking.csv
c9f2d3bee158969ccda7d420034624767852f9fa386f8bbfdf30564ca3af3f3d  results/imp_lft_ratio_site_agreement.csv
2f961e1097deba0b22b2ef7b2a901653c39e538c9afc30be3df335898e85f017  results/imp_permutation_importance.csv
6b92e8eb1b08acc28d0d430f542023719ddf7b27f42ee150472de2bfe1816f7d  results/integrity_A1_A8.csv
9d029aa0872ed9bbcbbdcf14b19d30f726a04885371cb0b45cd85b48e649671e  results/repsel_build_feature_summary.csv
2b10fc66858d71c92753696a1c4277ea3d5b13845507ad6256bac0e8281b2ef3  results/repsel_build_gates.csv
72c140fd29e9407218b0676a094c44f64e80fdd22e7ee7b2549d35a5a14b32fd  results/repsel_exploratory_span_nn.csv
123828ef978ade69fe9eb12a4fd5972a57fa20b47e25adf680bcc1a4da539f03  results/repsel_lft_random_sets.csv
e10f7a2a81d3643fa71637b2782842a7f2401e14badfbe003ecb0bf45da8021b  results/repsel_lft_train_auroc_selection.csv
b997c3c08f3ef4b753bc3b065a272faab00f784ead61a9bc0f6c61acc6f8a58e  results/repsel_nn_auroc.csv
6f7aa3b4798b3af21ba2137fb5511b5798ad4e6a44d42c7e244e8b081efbb114  results/repsel_nn_contrasts.csv
09500189a45fff696913f3ae910742d3b8a2f3b0d9623e209042f1ed37072be5  results/repsel_nn_environment_check.csv
9707f53f7deeb1a7c683195deffd07280f1a85d10d1cb95bb6e8b4d2d10a964c  results/repsel_nn_random_sets.csv
4e2052b1661339141f8fe997380fb680116dab17844e05c9a162ef6720545510  results/repsel_nn_random_sets_summary.csv
f066d8937006ae4000a31edc298edef58a0cc36cff1401e8f7e4420aea7ca7e7  results/repsel_nn_seed_summary.csv
6b94aae9fb363f447ff9edd0e01c9e1feb3163be8c78ecaca2c015dc5026e936  results/repsel_noraw_rule_gates.csv
129b80fe4acdf847efa18c00846c92b10f0fa08a508862b6dee10c60e622b309  results/repsel_noraw_rule_sets.csv
794f0a7d4c5ced8368d4591d499f728446601256a725dd6fad3c0051931d7b58  results/repsel_noraw_rule_summary.csv
c21a8940e551db38824248f09255122376f04fe2704db98f6057e163ef288ca2  results/repsel_rule_auroc.csv
db5d8827434522f2dae52f42143bb08fc467bb6d5065208047e338a3a39f1701  results/repsel_rule_contrasts.csv
4eb7822b473ba692ac425cc2be748a207328eabef3ce35f25b71a14388e498c8  results/repsel_rule_flags.csv
2659fb87bdc67e9bf1ae16f4df293a73854fc8bfb548d36e74a313b85171d97b  results/repsel_rule_gates.csv
34e4ebd27b00659d02888717af45f50297a4d2531b781b90ef3790c6863f3bef  results/repsel_rule_random_sets.csv
3b8b4a089917ad6703f7d8f87190609b64166088c091104748433d8872266431  results/seeds_deltas.csv
57810ff7631452d9d2321acdd145382b4ff6b6ec70e7149a69c8cab5f14b9aba  results/seeds_gates.csv
c050202978850ab45b85a328d5a73d139872164bf58f93bacb4a36218e28cf18  results/seeds_integrity.csv
2097f84ff3b3cd17b41384ba20601b674ef9c036415a173fe76426384fff8639  results/seeds_lftm.csv
c6801f37f484f559760a35e113947f74b9eecf8779683e2e40f5c9d6d4f88a2f  results/seeds_lftm_summary.csv
90828eb327a9a7492aa8aba7b879655ccbeda8757f1450f71ba784f3da181e72  results/seeds_models.csv
5282cb2cd0c1e87fe8788fbbd1bfee0ee5ba27169c54ea4579f48c83d7218d4a  results/seeds_summary.csv
```
