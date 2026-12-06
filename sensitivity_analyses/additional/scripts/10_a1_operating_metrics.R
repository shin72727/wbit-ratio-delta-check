# A1. Operating metrics (no retraining): Table 2 (sensitivity, specificity); Supplemental Table 13A-C.
# Additional analysis.
#
# Data: locked fnn and rule prediction parquets, conventional and ratio_augmented, test and validation
# splits, all 6 site-panels (24 detector-site-panel-configuration cells); locked thresholds.
# Common bootstrap draws, type-6 percentile CIs, paired differences within draw.
# Gates (all must pass before any result is written): G0, A1-1, A1-2, A1-3.
# Reads the locked workspace and band_dose READ-ONLY; writes only under additional_analyses.

t_start <- Sys.time()
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
source(file.path(AW, "scripts", "auc_functions.R"))
source(file.path(AW, "scripts", "common_draws.R"))
source(file.path(AW, "scripts", "metric_functions.R"))
RES <- file.path(AW, "results")
LOG <- file.path(AW, "logs", "10_a1_operating_metrics.log")
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...))
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
out_files <- file.path(RES, c("a1_operating_point.csv", "a1_ppv_alerts.csv", "a1_ratio_minus_conventional.csv",
                              "a1_flag_sets.csv", "a1_table2_values.csv", "a1_gates.csv"))
existing <- out_files[file.exists(out_files)]
if (length(existing)) stop("A1 outputs already exist; remove them for a clean rerun: ", paste(existing, collapse = "; "))
gl <- new_gate_log(file.path(RES, "a1_gates.csv"))
say("A1 operating metrics started")

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
TARGET_SPEC <- as.numeric(cfg$operating_threshold$target_specificity)
stopifnot(abs(TARGET_SPEC - 0.99) < 1e-12, as.integer(cfg$bootstrap_replicates) == BOOT_REPS,
          as.integer(cfg$seeds$bootstrap) == BOOT_SEED)
PREVALENCES <- c(0.0005, 0.001, 0.005)
HEADLINE_P <- 0.001
stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
locked_metrics <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
thr_audit <- fread(file.path(LOCKED, "outputs", "evaluation", "threshold_validation_audit.csv"))
recomputed <- fread(file.path(BD, "main_ratio_vs_conventional_recomputed.csv"))
block_counts <- locked_block_counts()

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
data <- list()
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]
  data[[tag]] <- load_locked_predictions(con, STRATUM_ORDER$site[j], STRATUM_ORDER$panel[j])
  stopifnot(max(data[[tag]]$test$pair_index) == block_counts[[tag]])
  say(tag, ": ", nrow(data[[tag]]$test), " test records, ", nrow(data[[tag]]$validation), " validation records")
}
say("Generating common draws (all six strata)")
W_all <- common_draws(needed = STRATUM_ORDER$tag, block_counts = block_counts)

ALIASES <- c("fnn__conventional", "fnn__ratio_augmented", "rule__conventional", "rule__ratio_augmented")
point_rows <- list(); draws <- list()
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]; st <- STRATUM_ORDER$site[j]; pn <- STRATUM_ORDER$panel[j]
  dd <- data[[tag]]; te <- dd$test; W <- W_all[[tag]]; bc <- ncol(W)
  ## G0
  A <- gate_G0(gl, st, pn, te, W, stored)
  per_alias <- list()
  for (a in ALIASES) {
    det <- sub("__.*$", "", a); cf <- sub("^.*__", "", a)
    ## threshold: recomputed validation order statistic (locked rule) vs stored (A1-2)
    vc <- sort(dd$validation[dd$validation$label == 0L][[a]], method = "radix")
    k <- max(1L, ceiling(TARGET_SPEC * length(vc)))
    thr_re <- vc[k]
    thr <- dd$thresholds[[a]]
    ta <- thr_audit[thr_audit$site == st & thr_audit$panel == pn & thr_audit$detector == det &
                      thr_audit$configuration == cf]
    stopifnot(nrow(ta) == 1L)
    gl$gate("A1-2", st, pn, max(abs(thr - ta$threshold), abs(thr_re - ta$threshold),
                                abs(length(vc) - ta$validation_controls)), 1e-12,
            sprintf("%s: stored and recomputed validation threshold (order statistic %d of %d) vs threshold_validation_audit.csv",
                    a, k, length(vc)))
    val_spec <- mean(vc <= thr)
    ## point metrics with unit weights
    lab <- te$label; sc <- te[[a]]
    cnt <- block_threshold_counts(lab, sc, thr, te$pair_index, bc)
    ss1 <- weighted_sens_spec(matrix(1, nrow = 1, ncol = bc), cnt)
    prep_roc <- prepare_weighted_roc(lab, sc, te$pair_index)
    p1 <- weighted_partial_auc(prep_roc, rep(1, bc), 0.99)
    auc1 <- point_auc(lab, sc, te$pair_index)
    lm <- locked_metrics[locked_metrics$site == st & locked_metrics$panel == pn &
                           locked_metrics$detector == det & locked_metrics$configuration == cf]
    stopifnot(nrow(lm) == 1L)
    gl$gate("A1-1", st, pn,
            max(abs(auc1 - lm$auroc), abs(p1[["raw"]] - lm$pauc_sp99_raw),
                abs(p1[["normalised"]] - lm$pauc_sp99_normalised),
                abs(ss1[1, "sensitivity"] - lm$sensitivity), abs(ss1[1, "specificity"] - lm$specificity),
                abs(thr - lm$threshold)), 1e-12,
            sprintf("%s: unit-weight auroc, pauc_sp99 raw/normalised, sensitivity, specificity, threshold vs test_metrics.csv", a))
    ## bootstrap
    SS <- weighted_sens_spec(W, cnt)
    PA <- t(vapply(seq_len(nrow(W)), function(r) weighted_partial_auc(prep_roc, W[r, ], 0.99), numeric(2)))
    if (any(!is.finite(PA)) || any(!is.finite(SS))) stop(tag, " ", a, ": non-finite bootstrap metric")
    flagged <- sc > thr
    per_alias[[a]] <- list(
      point = data.table(site = st, panel = pn, detector = det, configuration = cf,
                         test_records = length(lab), authentic = sum(lab == 0L), simulated = sum(lab == 1L),
                         validation_controls = length(vc), validation_order_index = k,
                         validation_specificity = val_spec, threshold = thr,
                         flagged_simulated = sum(flagged & lab == 1L), flagged_authentic = sum(flagged & lab == 0L),
                         sensitivity = ss1[1, "sensitivity"], specificity = ss1[1, "specificity"],
                         auroc = auc1, pauc99_raw = p1[["raw"]], pauc99_normalised = p1[["normalised"]]),
      sens = SS[, "sensitivity"], spec = SS[, "specificity"], auroc = A[, a],
      pauc_raw = PA[, 1], pauc_norm = PA[, 2], flagged = flagged)
    say(sprintf("%s %s: sens %.4f spec %.4f auroc %.6f pauc99n %.4f", tag, a, ss1[1, 1], ss1[1, 2], auc1, p1[[2]]))
  }
  draws[[tag]] <- per_alias
  rm(W); gc(verbose = FALSE)
}

## Gate A1-3: delta AUROC point and type-6 CI vs band_dose/main_ratio_vs_conventional_recomputed.csv
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]; st <- STRATUM_ORDER$site[j]; pn <- STRATUM_ORDER$panel[j]
  for (det in c("fnn", "rule")) {
    cv <- draws[[tag]][[paste0(det, "__conventional")]]; ra <- draws[[tag]][[paste0(det, "__ratio_augmented")]]
    d_point <- ra$point$auroc - cv$point$auroc
    q <- ci6(ra$auroc - cv$auroc)
    ref <- recomputed[recomputed$site == st & recomputed$panel == pn & recomputed$detector == det]
    stopifnot(nrow(ref) == 1L)
    gl$gate("A1-3", st, pn, max(abs(d_point - ref$delta), abs(q[1] - ref$lo6), abs(q[2] - ref$hi6)), 1e-12,
            sprintf("%s: delta AUROC point and type-6 CI vs band_dose main_ratio_vs_conventional_recomputed.csv", det))
  }
}
gl$write()
say("All A1 gates passed. Writing results.")

## ---- results ----
ci_cols <- function(x, name) {
  q <- ci6(x)
  setNames(list(q[1], q[2]), paste0(name, c("_ci_lower", "_ci_upper")))
}
op_rows <- list(); ppv_rows <- list(); diff_rows <- list(); flag_rows <- list(); t2_rows <- list()
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]; st <- STRATUM_ORDER$site[j]; pn <- STRATUM_ORDER$panel[j]
  for (a in ALIASES) {
    x <- draws[[tag]][[a]]; pt <- copy(x$point)
    pt[, c("sensitivity_ci_lower", "sensitivity_ci_upper") := ci_cols(x$sens, "s")]
    pt[, c("specificity_ci_lower", "specificity_ci_upper") := ci_cols(x$spec, "s")]
    pt[, false_positives_per_10000_authentic := 10000 * (1 - specificity)]
    pt[, c("false_positives_per_10000_ci_lower", "false_positives_per_10000_ci_upper") :=
         ci_cols(10000 * (1 - x$spec), "s")]
    pt[, c("auroc_ci_lower", "auroc_ci_upper") := ci_cols(x$auroc, "s")]
    pt[, c("pauc99_raw_ci_lower", "pauc99_raw_ci_upper") := ci_cols(x$pauc_raw, "s")]
    pt[, c("pauc99_normalised_ci_lower", "pauc99_normalised_ci_upper") := ci_cols(x$pauc_norm, "s")]
    pt[, n_draws := length(x$sens)]
    op_rows[[length(op_rows) + 1L]] <- pt
    for (p in PREVALENCES) {
      o_pt <- operating_at_prevalence(pt$sensitivity, pt$specificity, p)
      o_bs <- operating_at_prevalence(x$sens, x$spec, p)
      row <- data.table(site = st, panel = pn, detector = pt$detector, configuration = pt$configuration,
                        assumed_prevalence = p, sensitivity = pt$sensitivity, specificity = pt$specificity)
      for (m in names(o_pt)) {
        q <- ci6(o_bs[[m]])
        row[, (m) := o_pt[[m]]]
        row[, (paste0(m, "_ci_lower")) := q[1]]
        row[, (paste0(m, "_ci_upper")) := q[2]]
      }
      ppv_rows[[length(ppv_rows) + 1L]] <- row
    }
  }
  for (det in c("fnn", "rule")) {
    cv <- draws[[tag]][[paste0(det, "__conventional")]]; ra <- draws[[tag]][[paste0(det, "__ratio_augmented")]]
    o_cv <- operating_at_prevalence(cv$point$sensitivity, cv$point$specificity, HEADLINE_P)
    o_ra <- operating_at_prevalence(ra$point$sensitivity, ra$point$specificity, HEADLINE_P)
    b_cv <- operating_at_prevalence(cv$sens, cv$spec, HEADLINE_P)
    b_ra <- operating_at_prevalence(ra$sens, ra$spec, HEADLINE_P)
    dd <- list(
      delta_auroc = list(ra$point$auroc - cv$point$auroc, ra$auroc - cv$auroc),
      delta_sensitivity = list(ra$point$sensitivity - cv$point$sensitivity, ra$sens - cv$sens),
      delta_specificity = list(ra$point$specificity - cv$point$specificity, ra$spec - cv$spec),
      delta_pauc99_normalised = list(ra$point$pauc99_normalised - cv$point$pauc99_normalised, ra$pauc_norm - cv$pauc_norm),
      delta_pauc99_raw = list(ra$point$pauc99_raw - cv$point$pauc99_raw, ra$pauc_raw - cv$pauc_raw),
      delta_ppv_p0.001 = list(o_ra$ppv - o_cv$ppv, b_ra$ppv - b_cv$ppv),
      delta_alerts_per_10000_p0.001 = list(o_ra$alerts_per_10000 - o_cv$alerts_per_10000,
                                           b_ra$alerts_per_10000 - b_cv$alerts_per_10000),
      delta_false_alerts_per_10000_p0.001 = list(o_ra$false_alerts_per_10000 - o_cv$false_alerts_per_10000,
                                                 b_ra$false_alerts_per_10000 - b_cv$false_alerts_per_10000))
    row <- data.table(site = st, panel = pn, detector = det)
    for (m in names(dd)) {
      q <- ci6(dd[[m]][[2]])
      row[, (m) := dd[[m]][[1]]]
      row[, (paste0(m, "_ci_lower")) := q[1]]
      row[, (paste0(m, "_ci_upper")) := q[2]]
    }
    ## flag sets
    lab <- data[[tag]]$test$label
    f0 <- cv$flagged; f1 <- ra$flagged
    for (cls in c(0L, 1L)) {
      k <- lab == cls
      flag_rows[[length(flag_rows) + 1L]] <- data.table(
        site = st, panel = pn, detector = det, record_class = if (cls == 1L) "simulated" else "authentic",
        records = sum(k), flagged_conventional = sum(f0 & k), flagged_ratio_augmented = sum(f1 & k),
        flagged_both = sum(f0 & f1 & k), flagged_ratio_only = sum(f1 & !f0 & k),
        flagged_conventional_only = sum(f0 & !f1 & k))
    }
    identical_flags <- identical(f0, f1)
    ## interpretation (decided in the plan)
    lo <- row$delta_pauc99_normalised_ci_lower; hi <- row$delta_pauc99_normalised_ci_upper
    region <- if (lo > 0) "improved" else if (hi < 0) "reduced" else "no clear change"
    row[, `:=`(operating_region = region,
               sensitivity_specificity_opposite_signs = sign(delta_sensitivity) * sign(delta_specificity) < 0,
               flagged_records_identical = identical_flags,
               records_gained_by_ratio = sum(f1 & !f0), records_lost_by_ratio = sum(f0 & !f1),
               delta_auroc_formatted = fmt_ci(delta_auroc, delta_auroc_ci_lower, delta_auroc_ci_upper, fmt_diff))]
    diff_rows[[length(diff_rows) + 1L]] <- row
    ## Table 2 cells
    t2_rows[[length(t2_rows) + 1L]] <- data.table(
      detector = det, site = st, panel = pn,
      conventional_auroc = cv$point$auroc, ratio_augmented_auroc = ra$point$auroc,
      delta_auroc = row$delta_auroc, delta_auroc_ci_lower = row$delta_auroc_ci_lower,
      delta_auroc_ci_upper = row$delta_auroc_ci_upper,
      conventional_sensitivity = cv$point$sensitivity, conventional_sensitivity_ci_lower = ci6(cv$sens)[1],
      conventional_sensitivity_ci_upper = ci6(cv$sens)[2], conventional_specificity = cv$point$specificity,
      ratio_augmented_sensitivity = ra$point$sensitivity, ratio_augmented_sensitivity_ci_lower = ci6(ra$sens)[1],
      ratio_augmented_sensitivity_ci_upper = ci6(ra$sens)[2], ratio_augmented_specificity = ra$point$specificity,
      fmt_conventional_auroc = fmt_num(cv$point$auroc, 3), fmt_ratio_augmented_auroc = fmt_num(ra$point$auroc, 3),
      fmt_delta_auroc_ci = row$delta_auroc_formatted,
      fmt_conventional_sensitivity_ci = fmt_ci(cv$point$sensitivity, ci6(cv$sens)[1], ci6(cv$sens)[2],
                                               function(v) fmt_num(v, 2)),
      fmt_ratio_augmented_sensitivity_ci = fmt_ci(ra$point$sensitivity, ci6(ra$sens)[1], ci6(ra$sens)[2],
                                                  function(v) fmt_num(v, 2)),
      fmt_conventional_specificity = fmt_num(cv$point$specificity, 3),
      fmt_ratio_augmented_specificity = fmt_num(ra$point$specificity, 3))
  }
}
op <- rbindlist(op_rows); ppv <- rbindlist(ppv_rows); dif <- rbindlist(diff_rows)
flg <- rbindlist(flag_rows); t2 <- rbindlist(t2_rows)
site_order <- c("Samsung", "Ilsan")
t2[, `:=`(o1 = match(detector, c("fnn", "rule")), o2 = match(site, site_order), o3 = match(panel, c("CBC", "LFT", "TFT")))]
setorder(t2, o1, o2, o3); t2[, c("o1", "o2", "o3") := NULL]
fwrite(op, file.path(RES, "a1_operating_point.csv"))
fwrite(ppv, file.path(RES, "a1_ppv_alerts.csv"))
fwrite(dif, file.path(RES, "a1_ratio_minus_conventional.csv"))
fwrite(flg, file.path(RES, "a1_flag_sets.csv"))
fwrite(t2, file.path(RES, "a1_table2_values.csv"))
say(sprintf("A1 complete (%.1f s)", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
