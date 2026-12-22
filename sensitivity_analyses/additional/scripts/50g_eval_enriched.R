# A8 part (c), enriched neural network (Supplemental Table 15), stage 3: EVALUATION.
# Outputs: results/enriched_*.csv.
# Configuration conventional = "ENR" (raw differences + current values + interval, plus age and
# the locked categorical inputs); ratio_augmented = "ENR+ratios" (+ the locked ICC ratios).
# Gates (all must pass before any result file is written): build (50a) and contract dry run (40b)
# gates re-read; training completed; G0 (regenerated common draws reproduce the stored per-draw
# AUROC of the locked fnn and rule predictions, <= 1e-12) and unit-weight metric functions = locked
# test_metrics.csv (<= 1e-12); every enriched model: model_seed 20260822, test record set = locked
# test set, stored threshold bit-identical to the order statistic of its authentic validation
# controls with validation specificity >= 0.99.
# Metrics: test AUROC (CI); partial AUROC (spec >= 0.99, normalised); sensitivity and realized
# specificity at the threshold; paired contrasts with type-6 CIs: ENR+ratios - ENR (within
# comparator), ENR - NN conventional (locked), ENR+ratios - NN ratio-augmented (locked),
# ENR - NN ratio-augmented (locked); Delta sensitivity and Delta specificity for each.
# Reproducibility (quality control): run-2 roots vs run 1.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "40_common_draws.R"))
source(file.path(AW, "scripts", "40_metric_functions.R"))
source(file.path(AW, "scripts", "rule_functions.R"))
t_start <- Sys.time()
cat("A8c evaluation started", format(t_start), "\n")
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
stopifnot(as.integer(cfg$bootstrap_replicates) == 2000L, as.integer(cfg$seeds$bootstrap) == 20260901L)
TARGET <- 0.99; SEED <- 20260822L
RES <- file.path(AW, "results")
SITES <- c("Samsung", "Ilsan"); PANELS <- c("LFT", "TFT"); CFGS <- c("conventional", "ratio_augmented")
fmt_d <- function(x) ifelse(is.na(x), NA_character_, ifelse(round(x, 4) == 0, sprintf("%+.5f", x), sprintf("%+.4f", x)))

GATE_FILE <- file.path(RES, "enriched_gates.csv")
gate_rows <- list()
bg <- fread(file.path(AW, "logs", "50a_build_gates.csv"))
gate_rows[[1]] <- bg[, .(stage, gate, site, panel, value, tolerance, passed, detail)]
ct <- fread(file.path(AW, "logs", "50b_enriched_contract_check.csv"))
gate_rows[[2]] <- ct[, .(stage = "contract_dry_run", gate = "A8-3_contract_dry_run", site = paste(root_name, site), panel,
                         value = as.numeric(!passed), tolerance = 0, passed = as.logical(passed),
                         detail = sprintf("%s: train=%d val=%d test=%d; numeric=%d (%s) %s", configuration, train_rows,
                                          validation_rows, test_rows, n_numeric_retained, numeric_retained_in_trainer_order, problems))]
write_gates <- function() fwrite(rbindlist(gate_rows, fill = TRUE), GATE_FILE)
gate <- function(name, site, panel, value, tol, detail = "", stage = "evaluation") {
  passed <- isTRUE(is.finite(value) && value <= tol)
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(stage = stage, gate = name, site = site, panel = panel,
                                                     value = value, tolerance = tol, passed = passed, detail = detail)
  cat(sprintf("[gate %s] %s %s: value=%.3g tol=%.3g -> %s %s\n", name, site, panel, value, tol,
              if (passed) "PASS" else "FAIL", detail))
  if (!passed) { write_gates(); stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail, ". No result file written.") }
  invisible(TRUE)
}
if (!all(bg$passed) || !all(ct$passed)) { write_gates(); stop("a build or contract gate failed") }
## A8-3 retained predictors: age + raw + current + interval (+ ratios)
for (i in seq_len(nrow(ct))) {
  pn <- ct$panel[i]; k <- length(cfg$panels[[pn]]$analytes)
  want <- 1L + 2L * k + 1L + if (ct$configuration[i] == "ratio_augmented") as.integer(cfg$selected_ratio_counts[[pn]]) else 0L
  gate("A8-3_retained_predictor_count", paste(ct$root_name[i], ct$site[i]), pn, abs(ct$n_numeric_retained[i] - want), 0,
       sprintf("%s: age + %d raw + %d current + interval%s = %d", ct$configuration[i], k, k,
               if (ct$configuration[i] == "ratio_augmented") paste0(" + ", cfg$selected_ratio_counts[[pn]], " ratios") else "", want))
}
man <- fread(file.path(AW, "roots_enriched", "manifest.csv"))
STATUS_TAGS <- c(ENR = "a8c_enriched_ENR", ENR_R2 = "a8c_enriched_ENR_R2")
for (grp in names(STATUS_TAGS)) {
  sf <- file.path(AW, "logs", sprintf("%s_jobs_status.csv", STATUS_TAGS[[grp]]))
  if (!file.exists(sf)) { write_gates(); stop("missing training status file ", sf) }
  st <- fread(sf); last <- st[, .SD[.N], by = root_name]
  gate(paste0("training_completed_", grp), "both", "LFT+TFT",
       sum(!last$ok) + abs(nrow(last) - nrow(man[run_group == grp])), 0,
       paste(sprintf("%s attempts=%d", last$root_name, last$attempt), collapse = "; "), stage = "training")
}

pred_path <- function(root, site, panel, cf)
  file.path(root, "outputs", "predictions", "fnn", sprintf("%s_%s_%s_predictions.parquet", site, panel, cf))
locked_path <- function(det, site, panel, cf)
  file.path(LOCKED, "outputs", "predictions", det, sprintf("%s_%s_%s_predictions.parquet", site, panel, cf))
read_pred <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = TRUE)
  cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(", sqlq(p), ")"))$column_name
  as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(split AS VARCHAR) AS split, CAST(pair_id AS VARCHAR) AS pair_id, CAST(record_id AS VARCHAR) AS record_id, ",
    "CAST(\"label\" AS INTEGER) AS \"label\", CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS threshold, ",
    "CAST(site AS VARCHAR) AS site, CAST(\"configuration\" AS VARCHAR) AS cfg, ",
    if ("model_seed" %in% cols) "CAST(model_seed AS BIGINT) AS model_seed " else "NULL AS model_seed ",
    "FROM read_parquet(", sqlq(p), ") ORDER BY split, pair_id, record_id")))
}
align <- function(d, ev, what) {
  m <- match(ev$record_id, d$record_id)
  if (anyNA(m) || nrow(d) != nrow(ev)) { write_gates(); stop("record alignment failed: ", what) }
  if (!identical(d$label[m], ev$label)) { write_gates(); stop("label alignment failed: ", what) }
  d$score[m]
}

test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
tm <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
W <- make_common_draws(c("Ilsan_LFT", "Ilsan_TFT", "Samsung_LFT", "Samsung_TFT"), test_blocks)
ci <- function(x) percentile_ci(x)
auroc_rows <- list(); contr_rows <- list(); repro_rows <- list(); draw_store <- list()
LABEL <- c(ENR = "ENR (raw + current + interval)", ENR_RATIO = "ENR+ratios", NN_CONV = "NN conventional (locked)",
           NN_RATIO = "NN ratio-augmented (locked)")
for (pn in PANELS) for (st in SITES) {
  tag <- paste0(st, "_", pn)
  e <- as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(record_id AS VARCHAR) AS record_id, CAST(pair_id AS VARCHAR) AS pair_id, CAST(\"label\" AS INTEGER) AS \"label\" ",
    "FROM read_parquet(", sqlq(normalizePath(locked_path("fnn", st, pn, "conventional"), winslash = "/")),
    ") WHERE split='test' ORDER BY pair_id, record_id")))
  e[, block := block_index_of(pair_id)]
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  gate("evaluator_blocks", st, pn, abs(max(e$block) - bc) + sum(tabulate(e$block, nbins = bc) != 4L), 0, "")
  Wt <- W[[tag]]
  b <- list()
  for (det in c("fnn", "rule")) for (cf in CFGS) {
    d <- read_pred(locked_path(det, st, pn, cf)); thr <- unique(d$threshold); stopifnot(length(thr) == 1L)
    bb <- score_bundle(e$label, align(d[split == "test"], e, paste(det, cf)), e$block, Wt, c(own = thr))
    ref <- stored[detector == det & site == st & panel == pn & configuration == cf][order(replicate)]
    gate("G0", st, pn, max(abs(bb$auroc_draws - ref$auroc)), 1e-12, sprintf("%s %s", det, cf))
    m <- tm[detector == det & site == st & panel == pn & configuration == cf]
    gate("G0_unit_weight_metrics", st, pn,
         max(abs(c(bb$auroc - m$auroc, bb$pauc_raw - m$pauc_sp99_raw, bb$pauc_norm - m$pauc_sp99_normalised,
                   bb$thr$own$sensitivity - m$sensitivity, bb$thr$own$specificity - m$specificity, thr - m$threshold))), 1e-12,
         sprintf("%s %s", det, cf))
    if (det == "fnn") b[[if (cf == "conventional") "NN_CONV" else "NN_RATIO"]] <- bb
  }
  root <- man[run_group == "ENR" & panel == pn]
  locked_test <- read_pred(locked_path("fnn", st, pn, "conventional"))[split == "test", record_id]
  enr_scores <- list()
  for (cf in CFGS) {
    p <- read_pred(pred_path(root$root_path, st, pn, cf))
    os <- select_validation_threshold(p$score, p$split, p$label, TARGET)
    gate("A8c_model_contract", st, pn,
         sum(p$model_seed != SEED) + sum(p$cfg != cf) + sum(p$site != st) + as.numeric(uniqueN(p$threshold) != 1L) +
           as.numeric(!setequal(p[split == "test", record_id], locked_test)), 0,
         sprintf("%s %s: seed %d, configuration, site, one threshold, test record set = locked", root$root_name, cf, SEED))
    gate("A8c_threshold_validation_order_statistic", st, pn,
         as.numeric(!identical(unique(p$threshold), os$threshold)) + as.numeric(os$specificity < TARGET), 0,
         sprintf("%s %s: threshold %.6g from %d validation controls, validation specificity %.4f", root$root_name, cf,
                 os$threshold, sum(p$split == "validation" & p$label == 0L), os$specificity))
    s <- align(p[split == "test"], e, paste("ENR", cf))
    enr_scores[[cf]] <- p
    b[[if (cf == "conventional") "ENR" else "ENR_RATIO"]] <- score_bundle(e$label, s, e$block, Wt, c(own = unique(p$threshold)))
  }
  for (k in names(LABEL)) {
    x <- b[[k]]; q <- ci(x$auroc_draws); qn <- ci(x$pauc_norm_draws); qs <- ci(x$thr$own$sens_draws); qp <- ci(x$thr$own$spec_draws)
    auroc_rows[[length(auroc_rows) + 1L]] <- data.table(
      site = st, panel = pn, model = k, description = LABEL[[k]],
      configuration = if (k %in% c("ENR", "NN_CONV")) "conventional" else "ratio_augmented",
      source = if (startsWith(k, "ENR")) root$root_name else "locked workspace",
      auroc = x$auroc, auroc_ci_lower = q[1], auroc_ci_upper = q[2],
      pauc_sp99_normalised = x$pauc_norm, pauc_norm_ci_lower = qn[1], pauc_norm_ci_upper = qn[2], pauc_sp99_raw = x$pauc_raw,
      threshold = x$thr$own$threshold, sensitivity = x$thr$own$sensitivity, sensitivity_ci_lower = qs[1], sensitivity_ci_upper = qs[2],
      specificity = x$thr$own$specificity, specificity_ci_lower = qp[1], specificity_ci_upper = qp[2],
      n_test_records = nrow(e), n_pair_blocks = bc)
  }
  CONTR <- list(
    list("ENR_RATIO", "ENR", "within_comparator", "ENR+ratios - ENR"),
    list("ENR", "NN_CONV", "secondary", "ENR - NN conventional (locked)"),
    list("ENR_RATIO", "NN_RATIO", "secondary", "ENR+ratios - NN ratio-augmented (locked)"),
    list("ENR", "NN_RATIO", "secondary", "ENR - NN ratio-augmented (locked)"))
  for (cc in CONTR) {
    b1 <- b[[cc[[1]]]]; b2 <- b[[cc[[2]]]]
    for (mt in c("auroc", "pauc_sp99_normalised", "sensitivity", "specificity")) {
      dd <- switch(mt,
        auroc = list(pt = b1$auroc - b2$auroc, dr = b1$auroc_draws - b2$auroc_draws),
        pauc_sp99_normalised = list(pt = b1$pauc_norm - b2$pauc_norm, dr = b1$pauc_norm_draws - b2$pauc_norm_draws),
        sensitivity = list(pt = b1$thr$own$sensitivity - b2$thr$own$sensitivity, dr = b1$thr$own$sens_draws - b2$thr$own$sens_draws),
        specificity = list(pt = b1$thr$own$specificity - b2$thr$own$specificity, dr = b1$thr$own$spec_draws - b2$thr$own$spec_draws))
      q <- ci(dd$dr)
      contr_rows[[length(contr_rows) + 1L]] <- data.table(
        site = st, panel = pn, family = cc[[3]], contrast = cc[[4]], minuend = cc[[1]], subtrahend = cc[[2]], metric = mt,
        delta = dd$pt, ci_lower = q[1], ci_upper = q[2], delta_fmt = fmt_d(dd$pt),
        ci_fmt = sprintf("%s to %s", fmt_d(q[1]), fmt_d(q[2])),
        ci_position = if (q[1] > 0) "above 0" else if (q[2] < 0) "below 0" else "includes 0")
    }
  }
  ## reproducibility
  r2 <- man[run_group == "ENR_R2" & panel == pn]
  for (cf in CFGS) {
    f2 <- pred_path(r2$root_path, st, pn, cf)
    if (!file.exists(f2)) { repro_rows[[length(repro_rows) + 1L]] <- data.table(site = st, panel = pn, configuration = cf,
                                                                               status = "run 2 not available"); next }
    p1 <- enr_scores[[cf]]; p2 <- read_pred(f2)
    j <- merge(p1, p2[, .(record_id, score2 = score, thr2 = threshold)], by = "record_id")
    a1 <- point_auc(e$label, align(j[split == "test", .(record_id, label, score)], e, "r1"), e$block)
    a2 <- point_auc(e$label, align(j[split == "test", .(record_id, label, score = score2)], e, "r2"), e$block)
    repro_rows[[length(repro_rows) + 1L]] <- data.table(
      site = st, panel = pn, configuration = cf, root_run1 = root$root_name, root_run2 = r2$root_name, status = "compared",
      n_records = nrow(j), max_abs_score_diff_all = max(abs(j$score - j$score2)),
      max_abs_score_diff_validation = max(abs(j[split == "validation", score - score2])),
      threshold_run1 = unique(j$threshold), threshold_run2 = unique(j$thr2),
      auroc_test_run1 = a1, auroc_test_run2 = a2, auroc_run2_minus_run1 = a2 - a1,
      identical_within_1e6 = max(abs(j$score - j$score2)) <= 1e-6)
  }
  draw_store[[tag]] <- b
}
au <- rbindlist(auroc_rows); co <- rbindlist(contr_rows); rp <- rbindlist(repro_rows, fill = TRUE)
## panel-level interpretation. The enriched network recovers the ratio gain if, at both sites, the CI of
## ENR - NN conventional is above 0 and the CI of ENR+ratios - ENR includes 0 (or its |delta| is < 0.002).
interp <- rbindlist(lapply(PANELS, function(pn) {
  w <- co[panel == pn & metric == "auroc" & contrast == "ENR+ratios - ENR"]
  s <- co[panel == pn & metric == "auroc" & contrast == "ENR - NN conventional (locked)"]
  stopifnot(nrow(w) == 2L, nrow(s) == 2L)
  general <- if (all(w$ci_lower > 0)) "ratio augmentation adds beyond modelled interanalyte structure (CI above 0 at both sites)" else
    if (all(w$ci_lower <= 0)) "ratio augmentation does not add (CI includes 0 or lies below 0 at both sites)" else
      "inconsistent between sites"
  recover <- all(s$ci_lower > 0) && all(w$ci_lower <= 0 & w$ci_upper >= 0 | abs(w$delta) < 0.002)
  add <- all(w$ci_lower > 0)
  a8c <- if (recover) "level and interval information lets the network recover the ratio gain" else
    if (add) "ratios add beyond levels and interval" else "inconsistent between sites"
  data.table(panel = pn,
             within_comparator_samsung = sprintf("%s (%s)", w[site == "Samsung", delta_fmt], w[site == "Samsung", ci_fmt]),
             within_comparator_ilsan = sprintf("%s (%s)", w[site == "Ilsan", delta_fmt], w[site == "Ilsan", ci_fmt]),
             enr_minus_nn_conv_samsung = sprintf("%s (%s)", s[site == "Samsung", delta_fmt], s[site == "Samsung", ci_fmt]),
             enr_minus_nn_conv_ilsan = sprintf("%s (%s)", s[site == "Ilsan", delta_fmt], s[site == "Ilsan", ci_fmt]),
             rule_A8_general = general, rule_A8c = a8c)
}))

write_gates()
cat("\nAll gates passed; writing results.\n")
fwrite(au, file.path(RES, "enriched_auroc.csv"))
fwrite(co, file.path(RES, "enriched_contrasts.csv"))
fwrite(interp, file.path(RES, "enriched_interpretation.csv"))
fwrite(rp, file.path(RES, "enriched_reproducibility.csv"))
saveRDS(draw_store, file.path(RES, "enriched_bootstrap_draws.rds"))
f4 <- function(x) sprintf("%.4f", x)
print(as.data.frame(au[, .(panel, site, model, auroc = f4(auroc), ci = sprintf("%s-%s", f4(auroc_ci_lower), f4(auroc_ci_upper)),
                           pauc = f4(pauc_sp99_normalised), sens = f4(sensitivity), spec = f4(specificity))]), row.names = FALSE)
print(as.data.frame(co[, .(panel, site, contrast, metric, delta_fmt, ci_fmt, ci_position)]), row.names = FALSE)
print(as.data.frame(interp), row.names = FALSE)
print(as.data.frame(rp), row.names = FALSE)
cat(sprintf("A8c evaluation runtime %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
