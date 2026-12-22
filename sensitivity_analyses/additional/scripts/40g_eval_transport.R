# A7 cross-site evaluation (train at A, test at B; Supplemental Table 16), stage 3: EVALUATION.
# Outputs: results/crosssite_*.csv.
#
# Gates (all must pass before any result file is written; gates file written regardless):
#   build (40a) and contract dry run (40b) gates re-read; G0 (regenerated common draws reproduce
#   the stored per-draw AUROC of the locked fnn and rule predictions, <= 1e-12) plus unit-weight
#   metric functions = locked test_metrics.csv (<= 1e-12); A7-1 (DEPT: A_test scores = locked A,
#   <= 1e-6); A7-3 (recomputed rule scales = rule_feature_scalers.csv, <= 1e-12; A->A rule scores =
#   locked rule predictions, <= 1e-12); A7-4 (stored NN threshold = order statistic over A's
#   validation controls only; rule threshold = locked); A7-5 (A_test and B_test record sets =
#   locked test sets).
# Metrics on B's test records with B's common draws (stratum B-panel): AUROC per configuration;
#   ratio - conventional under A->B; transport contrast AUROC(A->B) - AUROC(B->B reference)
#   (NN reference = B NODEPT; rule reference = B locked rule); department contrast AUROC(B NODEPT)
#   - AUROC(B locked NN); sensitivity, realized specificity and partial AUROC at A's (transported)
#   and B-recalibrated thresholds; paired type-6 percentile CIs. Unseen categories and the
#   sensitivity analysis excluding pair blocks with an unseen coarse_location or sex level.
# Interpretation labels: discrimination holds if AUROC(A->B) - AUROC(B->B) >= -0.010; A's threshold
#   transports if the realized specificity is in [0.985, 0.995]; dropping department is negligible if
#   |delta AUROC| <= 0.005.
# Reproducibility (quality control): run-2 NODEPT roots vs run 1.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "40_common_draws.R"))
source(file.path(AW, "scripts", "40_metric_functions.R"))   # sources auc_functions.R
source(file.path(AW, "scripts", "rule_functions.R"))        # rule functions (same computation as the locked rule)
t_start <- Sys.time()
cat("A7 evaluation started", format(t_start), "\n")
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
stopifnot(as.integer(cfg$bootstrap_replicates) == 2000L, as.integer(cfg$seeds$bootstrap) == 20260901L,
          abs(as.numeric(cfg$operating_threshold$target_specificity) - 0.99) < 1e-15)
TARGET <- 0.99; SEED <- 20260822L
RES <- file.path(AW, "results")
SITES <- c("Samsung", "Ilsan"); PANELS <- c("LFT", "TFT")
other_site <- function(s) setdiff(SITES, s)
CFGS <- c("conventional", "ratio_augmented")
MISSING_LEVEL <- "__MISSING__"
panel_analytes <- function(pn) sprintf("a%02d", seq_along(cfg$panels[[pn]]$analytes))
fmt_d <- function(x) ifelse(is.na(x), NA_character_,
                            ifelse(round(x, 4) == 0, sprintf("%+.5f", x), sprintf("%+.4f", x)))

## ---------------------------------------------------------------- gate bookkeeping
GATE_FILE <- file.path(RES, "crosssite_gates.csv")
gate_rows <- list()
bg <- fread(file.path(AW, "logs", "40a_build_gates.csv"))
gate_rows[[1]] <- bg[, .(stage, gate, site, panel, value, tolerance, passed, detail)]
ct <- fread(file.path(AW, "logs", "40b_transport_contract_check.csv"))
gate_rows[[2]] <- ct[, .(stage = "contract_dry_run", gate = "A7_contract_dry_run",
                         site = paste(root_name, site), panel, value = as.numeric(!passed), tolerance = 0,
                         passed = as.logical(passed),
                         detail = sprintf("%s: train=%d val=%d test=%d [%s]; numeric=%d; %s %s", configuration,
                                          train_rows, validation_rows, test_rows, test_origins,
                                          n_numeric_retained, locked_preprocessor_comparison, problems))]
write_gates <- function() fwrite(rbindlist(gate_rows, fill = TRUE), GATE_FILE)
gate <- function(name, site, panel, value, tol, detail = "", stage = "evaluation") {
  passed <- isTRUE(is.finite(value) && value <= tol)
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(stage = stage, gate = name, site = site, panel = panel,
                                                     value = value, tolerance = tol, passed = passed, detail = detail)
  cat(sprintf("[gate %s] %s %s: value=%.3g tol=%.3g -> %s %s\n", name, site, panel, value, tol,
              if (passed) "PASS" else "FAIL", detail))
  if (!passed) { write_gates(); stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail,
                                     ". No result file written.") }
  invisible(TRUE)
}
if (!all(bg$passed)) { write_gates(); stop("a build gate failed") }
if (!all(ct$passed)) { write_gates(); stop("a contract dry-run check failed") }
unit <- fread(file.path(AW, "logs", "40a_unit_checks.csv"))
RUN_PANELS <- PANELS[vapply(PANELS, function(p) all(unit[panel == p, passed]), TRUE)]
cat("Panels with transport (A7-0 passed):", paste(RUN_PANELS, collapse = ", "), "\n")
man <- fread(file.path(AW, "roots_transport", "manifest.csv"))
## training status files
STATUS_TAGS <- c(DEPT = "a7_transport_DEPT_final", NODEPT = "a7_transport_NODEPT", NODEPT_R2 = "a7_transport_NODEPT_R2")
for (grp in names(STATUS_TAGS)) {
  sf <- file.path(AW, "logs", sprintf("%s_jobs_status.csv", STATUS_TAGS[[grp]]))
  if (!file.exists(sf)) { write_gates(); stop("missing training status file ", sf) }
  st <- fread(sf)
  last <- st[, .SD[.N], by = root_name]
  gate(paste0("training_completed_", grp), "all", paste(RUN_PANELS, collapse = "+"),
       sum(!last$ok) + abs(nrow(last) - nrow(man[run_group == grp & panel %in% RUN_PANELS])), 0,
       paste(sprintf("%s attempts=%d", last$root_name, last$attempt), collapse = "; "), stage = "training")
}

## ---------------------------------------------------------------- prediction readers
pred_path <- function(root, site, panel, cf)
  file.path(root, "outputs", "predictions", "fnn", sprintf("%s_%s_%s_predictions.parquet", site, panel, cf))
locked_path <- function(det, site, panel, cf)
  file.path(LOCKED, "outputs", "predictions", det, sprintf("%s_%s_%s_predictions.parquet", site, panel, cf))
read_pred <- function(path) {
  p <- normalizePath(path, winslash = "/", mustWork = TRUE)
  cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(", sqlq(p), ")"))$column_name
  as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(split AS VARCHAR) AS split, CAST(pair_id AS VARCHAR) AS pair_id, ",
    "CAST(record_id AS VARCHAR) AS record_id, CAST(\"label\" AS INTEGER) AS \"label\", ",
    "CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS threshold, CAST(site AS VARCHAR) AS site, ",
    "CAST(\"configuration\" AS VARCHAR) AS cfg, ",
    if ("model_seed" %in% cols) "CAST(model_seed AS BIGINT) AS model_seed " else "NULL AS model_seed ",
    "FROM read_parquet(", sqlq(p), ") ORDER BY split, pair_id, record_id")))
}
align <- function(d, ev, what) {   # d: record_id, score (subset); ev: evaluator order
  m <- match(ev$record_id, d$record_id)
  if (anyNA(m) || nrow(d) != nrow(ev)) { write_gates(); stop("record alignment failed: ", what) }
  if (!identical(d$label[m], ev$label)) { write_gates(); stop("label alignment failed: ", what) }
  d$score[m]
}

## ---------------------------------------------------------------- locked predictions, evaluator order
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
lk <- list(); ev <- list()
for (st in SITES) for (pn in RUN_PANELS) {
  tag <- paste0(st, "_", pn)
  for (det in c("fnn", "rule")) for (cf in CFGS) lk[[paste(det, tag, cf)]] <- read_pred(locked_path(det, st, pn, cf))
  e <- as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(record_id AS VARCHAR) AS record_id, CAST(pair_id AS VARCHAR) AS pair_id, ",
    "CAST(\"label\" AS INTEGER) AS \"label\" FROM read_parquet(",
    sqlq(normalizePath(locked_path("fnn", st, pn, "conventional"), winslash = "/")),
    ") WHERE split='test' ORDER BY pair_id, record_id")))
  e[, block := block_index_of(pair_id)]
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  gate("evaluator_blocks", st, pn, abs(max(e$block) - bc) + sum(tabulate(e$block, nbins = bc) != 4L), 0,
       sprintf("%d test records in %d four-record pair blocks", nrow(e), bc))
  ev[[tag]] <- e
}
W <- make_common_draws(paste0(rep(SITES, each = length(RUN_PANELS)), "_", RUN_PANELS), test_blocks)

## ---------------------------------------------------------------- G0 + unit-weight metric gate
stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
tm <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
bundles <- list()
for (st in SITES) for (pn in RUN_PANELS) {
  tag <- paste0(st, "_", pn); e <- ev[[tag]]
  for (det in c("fnn", "rule")) for (cf in CFGS) {
    d <- lk[[paste(det, tag, cf)]]
    s <- align(d[split == "test"], e, paste("locked", det, tag, cf))
    thr <- unique(d$threshold); stopifnot(length(thr) == 1L)
    b <- score_bundle(e$label, s, e$block, W[[tag]], c(own = thr))
    bundles[[paste("locked", det, tag, cf)]] <- b
    ref <- stored[detector == det & site == st & panel == pn & configuration == cf][order(replicate)]
    stopifnot(nrow(ref) == 2000L, identical(ref$replicate, 1:2000))
    gate("G0", st, pn, max(abs(b$auroc_draws - ref$auroc)), 1e-12,
         sprintf("%s %s: per-draw AUROC vs stored bootstrap", det, cf))
    m <- tm[detector == det & site == st & panel == pn & configuration == cf]
    stopifnot(nrow(m) == 1L)
    dev <- max(abs(c(b$auroc - m$auroc, b$pauc_raw - m$pauc_sp99_raw, b$pauc_norm - m$pauc_sp99_normalised,
                     b$thr$own$sensitivity - m$sensitivity, b$thr$own$specificity - m$specificity,
                     thr - m$threshold)))
    gate("G0_unit_weight_metrics", st, pn, dev, 1e-12,
         sprintf("%s %s: AUROC, partial AUROC raw/normalised, sens, spec, threshold vs test_metrics.csv", det, cf))
  }
}

## ---------------------------------------------------------------- A7-1 (DEPT reproduction), recomputed
for (i in which(man$run_group == "DEPT" & man$panel %in% RUN_PANELS)) {
  A <- man$train_site[i]; pn <- man$panel[i]
  org <- fread(file.path(AW, "features", "a7", paste0(A, "_", pn, "_origin.csv")))
  for (cf in CFGS) {
    d <- merge(read_pred(pred_path(man$root_path[i], A, pn, cf)), org[, .(record_id, origin)], by = "record_id")
    l <- lk[[paste("fnn", paste0(A, "_", pn), cf)]]
    j <- merge(d[origin == "A_test", .(record_id, score)], l[split == "test", .(record_id, score_lk = score)], by = "record_id")
    jv <- merge(d[origin == "A_val", .(record_id, score)], l[split == "validation", .(record_id, score_lk = score)], by = "record_id")
    gate("A7-1_DEPT_A_test_equals_locked", A, pn,
         max(abs(j$score - j$score_lk)) + 1e6 * abs(nrow(j) - nrow(l[split == "test"])), 1e-6,
         sprintf("%s %s: max|A_test - locked| (validation max diff %.3g; model_seed %s)", man$root_name[i], cf,
                 max(abs(jv$score - jv$score_lk)), paste(unique(d$model_seed), collapse = ",")))
  }
}

## ---------------------------------------------------------------- per direction
rule_scalers <- fread(file.path(LOCKED, "models", "rule", "rule_feature_scalers.csv"))
rule_thr_csv <- fread(file.path(LOCKED, "models", "rule", "rule_validation_thresholds.csv"))
canon <- function(x) { x <- trimws(as.character(x)); x[is.na(x) | x == ""] <- MISSING_LEVEL; x }
auroc_rows <- list(); contr_rows <- list(); op_rows <- list(); unseen_rows <- list(); repro_rows <- list()
draw_store <- list()
ci <- function(x) percentile_ci(x)
add_auroc <- function(dir_lab, A, B, pn, det, cf, scoring, model, b, n_rec, n_blk) {
  q <- ci(b$auroc_draws); qn <- ci(b$pauc_norm_draws); qr <- ci(b$pauc_raw_draws)
  auroc_rows[[length(auroc_rows) + 1L]] <<- data.table(
    direction = dir_lab, train_site = A, test_site = B, panel = pn, detector = det, configuration = cf,
    scoring = scoring, model = model, auroc = b$auroc, auroc_ci_lower = q[1], auroc_ci_upper = q[2],
    pauc_sp99_normalised = b$pauc_norm, pauc_norm_ci_lower = qn[1], pauc_norm_ci_upper = qn[2],
    pauc_sp99_raw = b$pauc_raw, pauc_raw_ci_lower = qr[1], pauc_raw_ci_upper = qr[2],
    n_test_records = n_rec, n_pair_blocks = n_blk)
}
diff_draws <- function(b1, b2, metric, t1 = NULL, t2 = NULL) {
  if (metric == "auroc") return(list(pt = b1$auroc - b2$auroc, dr = b1$auroc_draws - b2$auroc_draws))
  if (metric == "pauc_sp99_normalised") return(list(pt = b1$pauc_norm - b2$pauc_norm, dr = b1$pauc_norm_draws - b2$pauc_norm_draws))
  if (metric == "sensitivity") return(list(pt = b1$thr[[t1]]$sensitivity - b2$thr[[t2]]$sensitivity,
                                           dr = b1$thr[[t1]]$sens_draws - b2$thr[[t2]]$sens_draws))
  if (metric == "specificity") return(list(pt = b1$thr[[t1]]$specificity - b2$thr[[t2]]$specificity,
                                           dr = b1$thr[[t1]]$spec_draws - b2$thr[[t2]]$spec_draws))
  stop(metric)
}
add_contrast <- function(dir_lab, A, B, pn, det, family, contrast, cf_label, metric, b1, b2, t1 = NULL, t2 = NULL,
                         subset = "all B test records", interp = NA_character_) {
  dd <- diff_draws(b1, b2, metric, t1, t2); q <- ci(dd$dr)
  contr_rows[[length(contr_rows) + 1L]] <<- data.table(
    direction = dir_lab, train_site = A, test_site = B, panel = pn, detector = det, family = family,
    contrast = contrast, configuration = cf_label, metric = metric,
    threshold_minuend = if (is.null(t1)) NA_character_ else t1, threshold_subtrahend = if (is.null(t2)) NA_character_ else t2,
    subset = subset, delta = dd$pt, ci_lower = q[1], ci_upper = q[2], delta_fmt = fmt_d(dd$pt),
    ci_fmt = sprintf("%s to %s", fmt_d(q[1]), fmt_d(q[2])), interpretation = interp)
  invisible(list(pt = dd$pt, q = q))
}
add_op <- function(dir_lab, A, B, pn, det, cf, scoring, model, b, ttype, n_val_controls = NA_integer_, interp = NA_character_) {
  t <- b$thr[[ttype]]; qs <- ci(t$sens_draws); qp <- ci(t$spec_draws)
  op_rows[[length(op_rows) + 1L]] <<- data.table(
    direction = dir_lab, train_site = A, test_site = B, panel = pn, detector = det, configuration = cf,
    scoring = scoring, model = model, threshold_type = ttype, threshold = t$threshold,
    n_validation_controls_for_threshold = n_val_controls,
    sensitivity = t$sensitivity, sensitivity_ci_lower = qs[1], sensitivity_ci_upper = qs[2],
    specificity = t$specificity, specificity_ci_lower = qp[1], specificity_ci_upper = qp[2],
    false_alerts_per_10000_authentic = 10000 * (1 - t$specificity),
    interpretation = interp)
}

for (pn in RUN_PANELS) for (A in SITES) {
  B <- other_site(A); tagA <- paste0(A, "_", pn); tagB <- paste0(B, "_", pn)
  dir_lab <- paste0(A, "_to_", B)
  cat("\n==== ", dir_lab, " ", pn, " ====\n", sep = "")
  e <- ev[[tagB]]; Wb <- W[[tagB]]; nb <- ncol(Wb); an <- panel_analytes(pn)
  org <- fread(file.path(AW, "features", "a7", paste0(tagA, "_origin.csv")))
  orgB <- fread(file.path(AW, "features", "a7", paste0(tagB, "_origin.csv")))
  rootA <- man[run_group == "NODEPT" & train_site == A & panel == pn]
  rootB <- man[run_group == "NODEPT" & train_site == B & panel == pn]
  stopifnot(nrow(rootA) == 1L, nrow(rootB) == 1L)
  locked_test_A <- lk[[paste("fnn", tagA, "conventional")]][split == "test", record_id]

  ## ------------------------------------------------ neural network (NODEPT, run 1)
  nn <- list()
  for (cf in CFGS) {
    pa <- merge(read_pred(pred_path(rootA$root_path, A, pn, cf)), org[, .(record_id, origin)], by = "record_id", all.x = TRUE)
    pb <- merge(read_pred(pred_path(rootB$root_path, B, pn, cf)), orgB[, .(record_id, origin)], by = "record_id", all.x = TRUE)
    for (dd in list(list(p = pa, s = A, r = rootA$root_name), list(p = pb, s = B, r = rootB$root_name))) {
      p <- dd$p
      gate("NODEPT_prediction_contract", dd$s, pn,
           sum(is.na(p$origin)) + sum(p$model_seed != SEED) + sum(p$cfg != cf) + sum(p$site != dd$s) +
             as.numeric(uniqueN(p$threshold) != 1L), 0, sprintf("%s %s: origins mapped, seed, configuration, site, one threshold", dd$r, cf))
      os <- select_validation_threshold(p$score, ifelse(p$origin == "A_val", "validation", "other"), p$label, TARGET)
      gate("A7-4_NN_threshold_from_A_validation_controls_only", dd$s, pn,
           as.numeric(!identical(unique(p$threshold), os$threshold)) +
             as.numeric(!all(p[split == "validation", origin] == "A_val")) +
             as.numeric(sum(p$split == "validation") != sum(p$origin == "A_val")), 0,
           sprintf("%s %s: stored threshold bit-identical to order statistic of %d A validation controls (validation specificity %.4f)",
                   dd$r, cf, sum(p$origin == "A_val" & p$label == 0L), os$specificity))
    }
    gate("A7-5_record_sets", A, pn,
         as.numeric(!setequal(pa[origin == "A_test", record_id], locked_test_A)) +
           as.numeric(!setequal(pa[origin == "B_test", record_id], e$record_id)) +
           as.numeric(!setequal(pb[origin == "A_test", record_id], e$record_id)), 0,
         sprintf("%s: A_test = locked %s test; B_test = locked %s test (both roots)", cf, tagA, tagB))
    s_xs <- align(pa[origin == "B_test"], e, paste("xs", tagA, cf))
    thr_tr <- unique(pa$threshold)
    rc_thr <- select_validation_threshold(pa$score, ifelse(pa$origin == "B_val", "validation", "other"), pa$label, TARGET)
    n_bval <- sum(pa$origin == "B_val" & pa$label == 0L)
    s_ref <- align(pb[origin == "A_test"], e, paste("ref", tagB, cf))
    thr_ref <- unique(pb$threshold)
    nn[[cf]] <- list(
      xs = score_bundle(e$label, s_xs, e$block, Wb, c(transported = thr_tr, recalibrated = rc_thr$threshold)),
      ref = score_bundle(e$label, s_ref, e$block, Wb, c(own = thr_ref)),
      lockedB = bundles[[paste("locked fnn", tagB, cf)]],
      n_bval = n_bval, s_xs = s_xs, s_ref = s_ref)
  }
  ## ------------------------------------------------ rule-based detector
  sh_cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(",
                                    sqlq(normalizePath(file.path(AW, "features", "a7", paste0(tagA, "_xs_paired.parquet")), winslash = "/")), ")"))$column_name
  sh <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, \"label\", coarse_location, sex, ", paste(grep("^(conv__|ratio_conv__)", sh_cols, value = TRUE), collapse = ","),
    " FROM read_parquet(", sqlq(normalizePath(file.path(AW, "features", "a7", paste0(tagA, "_xs_paired.parquet")), winslash = "/")), ")")))
  sh[, label := as.integer(label)]
  sh <- merge(sh, org[, .(record_id, origin)], by = "record_id")
  gate("rule_shadow_rows", A, pn, as.numeric(nrow(sh) != nrow(org)), 0, "")
  ru <- list()
  for (cf in CFGS) {
    sc_lk <- rule_scalers[site == A & panel == pn & detector == "rule" & configuration == cf]
    feats <- sc_lk$feature
    want_feats <- c(paste0("conv__", an), if (cf == "ratio_augmented") grep("^ratio_conv__", sh_cols, value = TRUE))
    gate("A7-3_rule_feature_set", A, pn, as.numeric(!setequal(feats, want_feats)), 0,
         sprintf("%s: %d inputs (A's conv__ %s)", cf, length(feats), if (cf == "ratio_augmented") "+ A's ratio list" else ""))
    X <- as.matrix(sh[, ..feats]); storage.mode(X) <- "double"
    tc <- sh$origin == "A_train" & sh$label == 0L
    sc <- fit_robust_rule_scales(X, tc)
    gate("A7-3_rule_scales_equal_locked", A, pn,
         max(abs(sc$centres - sc_lk$centre), abs(sc$scales - sc_lk$scale)) +
           as.numeric(any(sc_lk$training_controls != sum(tc))), 1e-12,
         sprintf("%s: centres and scales of %d inputs vs rule_feature_scalers.csv (%d training controls)", cf, length(feats), sum(tc)))
    sco <- rule_score(X, sc)
    l <- lk[[paste("rule", tagA, cf)]]
    jj <- merge(data.table(record_id = sh$record_id, my = sco)[sh$origin %in% c("A_val", "A_test")],
                l[, .(record_id, score)], by = "record_id")
    gate("A7-3_A_to_A_rule_scores_equal_locked", A, pn,
         max(abs(jj$my - jj$score)) + as.numeric(nrow(jj) != nrow(l)), 1e-12,
         sprintf("%s: %d A validation + test records", cf, nrow(jj)))
    thr_tr <- unique(l$threshold)
    os <- select_validation_threshold(sco, ifelse(sh$origin == "A_val", "validation", "other"), sh$label, TARGET)
    csv_thr <- rule_thr_csv[site == A & panel == pn & detector == "rule" & configuration == cf, threshold]
    gate("A7-4_rule_threshold_locked", A, pn, as.numeric(!identical(os$threshold, thr_tr)) + abs(csv_thr - thr_tr), 1e-12,
         sprintf("%s: A's validation order statistic bit-identical to the locked rule threshold %.10g (= rule_validation_thresholds.csv)", cf, thr_tr))
    rc_thr <- select_validation_threshold(sco, ifelse(sh$origin == "B_val", "validation", "other"), sh$label, TARGET)
    n_bval <- sum(sh$origin == "B_val" & sh$label == 0L)
    s_xs <- align(data.table(record_id = sh$record_id, label = sh$label, score = sco)[sh$origin == "B_test"], e, paste("rule xs", tagA, cf))
    lB <- lk[[paste("rule", tagB, cf)]]
    ru[[cf]] <- list(
      xs = score_bundle(e$label, s_xs, e$block, Wb, c(transported = thr_tr, recalibrated = rc_thr$threshold)),
      ref = bundles[[paste("locked rule", tagB, cf)]],
      n_bval = n_bval, s_xs = s_xs, s_ref = align(lB[split == "test"], e, paste("rule ref", tagB, cf)))
  }

  ## ------------------------------------------------ tables
  n_rec <- nrow(e)
  for (cf in CFGS) {
    add_auroc(dir_lab, A, B, pn, "fnn", cf, "A_to_B", paste0("NN trained at ", A, " without department (NODEPT)"), nn[[cf]]$xs, n_rec, nb)
    add_auroc(dir_lab, A, B, pn, "fnn", cf, "B_to_B_reference", paste0("NN trained at ", B, " without department (NODEPT)"), nn[[cf]]$ref, n_rec, nb)
    add_auroc(dir_lab, A, B, pn, "fnn", cf, "B_locked", paste0("locked NN of ", B, " (with department)"), nn[[cf]]$lockedB, n_rec, nb)
    add_auroc(dir_lab, A, B, pn, "rule", cf, "A_to_B", paste0("rule with ", A, "'s training-control scales"), ru[[cf]]$xs, n_rec, nb)
    add_auroc(dir_lab, A, B, pn, "rule", cf, "B_to_B_reference", paste0("locked rule of ", B), ru[[cf]]$ref, n_rec, nb)
  }
  for (det in c("fnn", "rule")) {
    bb <- if (det == "fnn") nn else ru
    ## ratio - conventional under A->B (primary for "ratio gain transports")
    r <- add_contrast(dir_lab, A, B, pn, det, "ratio_minus_conventional", "ratio - conventional (A->B)", "ratio_augmented - conventional",
                      "auroc", bb$ratio_augmented$xs, bb$conventional$xs)
    contr_rows[[length(contr_rows)]][, interpretation := if (r$q[1] > 0) "ratio gain transports (CI above 0)" else
      if (r$q[2] < 0) "ratio augmentation lower under transport (CI below 0)" else "ratio gain not shown under transport (CI includes 0)"]
    add_contrast(dir_lab, A, B, pn, det, "ratio_minus_conventional", "ratio - conventional (A->B)", "ratio_augmented - conventional",
                 "pauc_sp99_normalised", bb$ratio_augmented$xs, bb$conventional$xs)
    for (tt in c("transported", "recalibrated")) for (mt in c("sensitivity", "specificity")) {
      add_contrast(dir_lab, A, B, pn, det, "ratio_minus_conventional", "ratio - conventional (A->B)", "ratio_augmented - conventional",
                   mt, bb$ratio_augmented$xs, bb$conventional$xs, tt, tt)
    }
    add_contrast(dir_lab, A, B, pn, det, "ratio_minus_conventional_reference", "ratio - conventional (B->B reference)",
                 "ratio_augmented - conventional", "auroc", bb$ratio_augmented$ref, bb$conventional$ref)
    for (cf in CFGS) {
      r <- add_contrast(dir_lab, A, B, pn, det, "transport", "A->B - B->B reference", cf, "auroc", bb[[cf]]$xs, bb[[cf]]$ref)
      contr_rows[[length(contr_rows)]][, interpretation := if (r$pt >= -0.010) "discrimination holds (delta >= -0.010)" else
        "discrimination degrades (delta < -0.010)"]
      add_contrast(dir_lab, A, B, pn, det, "transport", "A->B - B->B reference", cf, "pauc_sp99_normalised", bb[[cf]]$xs, bb[[cf]]$ref)
      for (tt in c("transported", "recalibrated")) for (mt in c("sensitivity", "specificity")) {
        add_contrast(dir_lab, A, B, pn, det, "transport", "A->B - B->B reference", cf, mt, bb[[cf]]$xs, bb[[cf]]$ref, tt, "own")
      }
      ## operating points
      sp <- bb[[cf]]$xs$thr$transported$specificity
      th_interp <- if (sp >= 0.985 && sp <= 0.995) "A's threshold transports (specificity in [0.985, 0.995])" else
        if (sp < 0.985) "local recalibration is needed (excess false alerts: specificity < 0.985)" else
          "local recalibration is needed (lost sensitivity: specificity > 0.995)"
      mdl <- if (det == "fnn") paste0("NN trained at ", A, " (NODEPT)") else paste0("rule with ", A, "'s scales")
      add_op(dir_lab, A, B, pn, det, cf, "A_to_B", mdl, bb[[cf]]$xs, "transported", NA_integer_, th_interp)
      add_op(dir_lab, A, B, pn, det, cf, "A_to_B", mdl, bb[[cf]]$xs, "recalibrated", bb[[cf]]$n_bval,
             paste0("threshold = ceil(0.99 n)-th score of ", B, "'s authentic validation controls under ", A, "'s model"))
      add_op(dir_lab, A, B, pn, det, cf, "B_to_B_reference",
             if (det == "fnn") paste0("NN trained at ", B, " (NODEPT)") else paste0("locked rule of ", B), bb[[cf]]$ref, "own")
      if (det == "fnn") {
        add_op(dir_lab, A, B, pn, det, cf, "B_locked", paste0("locked NN of ", B), bb[[cf]]$lockedB, "own")
        r <- add_contrast(dir_lab, A, B, pn, det, "department", "B NODEPT - B locked NN", cf, "auroc", bb[[cf]]$ref, bb[[cf]]$lockedB)
        contr_rows[[length(contr_rows)]][, interpretation := if (abs(r$pt) <= 0.005) "dropping department had negligible effect (|delta| <= 0.005)" else
          "dropping department was not negligible (|delta| > 0.005)"]
      }
    }
  }
  ## ------------------------------------------------ unseen categories (NN categorical inputs: coarse_location, sex)
  trc <- sh[origin == "A_train" & label == 0L]
  seen_loc <- sort(unique(canon(trc$coarse_location))); seen_sex <- sort(unique(canon(trc$sex)))
  bt <- sh[origin == "B_test"]; bt <- bt[match(e$record_id, bt$record_id)]
  stopifnot(identical(bt$record_id, e$record_id))
  u_loc <- !canon(bt$coarse_location) %in% seen_loc; u_sex <- !canon(bt$sex) %in% seen_sex; u_any <- u_loc | u_sex
  excl_blocks <- sort(unique(e$block[u_any])); keep_blocks <- setdiff(seq_len(nb), excl_blocks)
  unseen_rows[[length(unseen_rows) + 1L]] <- data.table(
    direction = dir_lab, train_site = A, test_site = B, panel = pn, row_type = "share",
    A_training_control_levels_coarse_location = paste(seen_loc, collapse = ";"),
    A_training_control_levels_sex = paste(seen_sex, collapse = ";"),
    B_test_levels_coarse_location = paste(sort(unique(canon(bt$coarse_location))), collapse = ";"),
    B_test_levels_sex = paste(sort(unique(canon(bt$sex))), collapse = ";"),
    unseen_levels = paste(c(if (any(u_loc)) paste0("coarse_location=", sort(unique(canon(bt$coarse_location)[u_loc]))),
                            if (any(u_sex)) paste0("sex=", sort(unique(canon(bt$sex)[u_sex])))), collapse = ";"),
    n_B_test_records = nrow(e), n_unseen_coarse_location = sum(u_loc), share_unseen_coarse_location = mean(u_loc),
    n_unseen_sex = sum(u_sex), share_unseen_sex = mean(u_sex), n_unseen_any = sum(u_any), share_unseen_any = mean(u_any),
    n_pair_blocks = nb, n_blocks_excluded = length(excl_blocks), n_blocks_remaining = length(keep_blocks),
    blocks_with_mixed_location = e[, uniqueN(canon(bt$coarse_location)[.I]), by = block][V1 > 1L, .N])
  if (length(excl_blocks)) {
    keep <- e$block %in% keep_blocks
    e2 <- e[keep]; e2[, block2 := match(block, keep_blocks)]
    W2 <- Wb[, keep_blocks, drop = FALSE]
    sub_lab <- sprintf("excluding %d pair blocks with an unseen coarse_location or sex level (%d records remain)",
                       length(excl_blocks), nrow(e2))
    for (det in c("fnn", "rule")) {
      bb <- if (det == "fnn") nn else ru
      rb <- list()
      for (cf in CFGS) {
        rb[[cf]] <- list(xs = score_bundle(e2$label, bb[[cf]]$s_xs[keep], e2$block2, W2),
                         ref = score_bundle(e2$label, bb[[cf]]$s_ref[keep], e2$block2, W2))
        for (sc_ in c("xs", "ref")) {
          b <- rb[[cf]][[sc_]]; q <- ci(b$auroc_draws)
          unseen_rows[[length(unseen_rows) + 1L]] <- data.table(
            direction = dir_lab, train_site = A, test_site = B, panel = pn, row_type = "excluding_unseen_blocks",
            detector = det, configuration = cf, quantity = if (sc_ == "xs") "AUROC A->B" else "AUROC B->B reference",
            value = b$auroc, ci_lower = q[1], ci_upper = q[2], subset = sub_lab,
            n_records = nrow(e2), n_blocks_remaining = length(keep_blocks))
        }
        dd <- diff_draws(rb[[cf]]$xs, rb[[cf]]$ref, "auroc"); q <- ci(dd$dr)
        unseen_rows[[length(unseen_rows) + 1L]] <- data.table(
          direction = dir_lab, train_site = A, test_site = B, panel = pn, row_type = "excluding_unseen_blocks",
          detector = det, configuration = cf, quantity = "transport contrast A->B - B->B reference (AUROC)",
          value = dd$pt, ci_lower = q[1], ci_upper = q[2], value_fmt = fmt_d(dd$pt),
          interpretation = if (dd$pt >= -0.010) "discrimination holds (delta >= -0.010)" else "discrimination degrades (delta < -0.010)",
          subset = sub_lab, n_records = nrow(e2), n_blocks_remaining = length(keep_blocks))
      }
      dd <- diff_draws(rb$ratio_augmented$xs, rb$conventional$xs, "auroc"); q <- ci(dd$dr)
      unseen_rows[[length(unseen_rows) + 1L]] <- data.table(
        direction = dir_lab, train_site = A, test_site = B, panel = pn, row_type = "excluding_unseen_blocks",
        detector = det, configuration = "ratio_augmented - conventional", quantity = "ratio - conventional (A->B), AUROC",
        value = dd$pt, ci_lower = q[1], ci_upper = q[2], value_fmt = fmt_d(dd$pt),
        interpretation = if (q[1] > 0) "ratio gain transports (CI above 0)" else if (q[2] < 0) "CI below 0" else "CI includes 0",
        subset = sub_lab, n_records = nrow(e2), n_blocks_remaining = length(keep_blocks))
    }
  }
  ## ------------------------------------------------ reproducibility (run 2 vs run 1)
  r2 <- man[run_group == "NODEPT_R2" & train_site == A & panel == pn]
  for (cf in CFGS) {
    f2 <- if (nrow(r2) == 1L) pred_path(r2$root_path, A, pn, cf) else NA_character_
    if (is.na(f2) || !file.exists(f2)) {
      repro_rows[[length(repro_rows) + 1L]] <- data.table(root_run1 = rootA$root_name, site = A, panel = pn, configuration = cf,
                                                          status = "run 2 not available")
      next
    }
    p1 <- merge(read_pred(pred_path(rootA$root_path, A, pn, cf)), org[, .(record_id, origin)], by = "record_id")
    p2 <- read_pred(f2)
    j <- merge(p1, p2[, .(record_id, score2 = score, thr2 = threshold, seed2 = model_seed)], by = "record_id")
    s2 <- align(j[origin == "B_test", .(record_id, label, score = score2)], e, "run2 B_test")
    a1 <- point_auc(e$label, align(j[origin == "B_test", .(record_id, label, score)], e, "run1 B_test"), e$block)
    a2 <- point_auc(e$label, s2, e$block)
    eA <- ev[[tagA]]
    aA1 <- point_auc(eA$label, align(j[origin == "A_test", .(record_id, label, score)], eA, "run1 A_test"), eA$block)
    aA2 <- point_auc(eA$label, align(j[origin == "A_test", .(record_id, label, score = score2)], eA, "run2 A_test"), eA$block)
    repro_rows[[length(repro_rows) + 1L]] <- data.table(
      root_run1 = rootA$root_name, root_run2 = r2$root_name, site = A, panel = pn, configuration = cf,
      status = "compared", n_records = nrow(j), max_abs_score_diff_all = max(abs(j$score - j$score2)),
      max_abs_score_diff_A_val = max(abs(j[origin == "A_val", score - score2])),
      threshold_run1 = unique(j$threshold), threshold_run2 = unique(j$thr2),
      auroc_B_test_run1 = a1, auroc_B_test_run2 = a2, auroc_B_test_run2_minus_run1 = a2 - a1,
      auroc_A_test_run1 = aA1, auroc_A_test_run2 = aA2, auroc_A_test_run2_minus_run1 = aA2 - aA1,
      identical_within_1e6 = max(abs(j$score - j$score2)) <= 1e-6, seed_run2 = unique(j$seed2))
  }
  draw_store[[paste(dir_lab, pn)]] <- list(nn = lapply(nn, function(x) x[c("xs", "ref")]),
                                          rule = lapply(ru, function(x) x[c("xs")]))
}

## ---------------------------------------------------------------- write (all gates passed)
write_gates()
cat("\nAll", nrow(rbindlist(gate_rows, fill = TRUE)), "gates passed; writing results.\n")
fwrite(unit, file.path(RES, "crosssite_unit_checks.csv"))
au <- rbindlist(auroc_rows); co <- rbindlist(contr_rows, fill = TRUE); op <- rbindlist(op_rows); un <- rbindlist(unseen_rows, fill = TRUE)
rp <- rbindlist(repro_rows, fill = TRUE)
fwrite(au, file.path(RES, "crosssite_auroc.csv"))
fwrite(co, file.path(RES, "crosssite_contrasts.csv"))
fwrite(op, file.path(RES, "crosssite_operating.csv"))
fwrite(un, file.path(RES, "crosssite_unseen_categories.csv"))
fwrite(rp, file.path(RES, "crosssite_reproducibility.csv"))
saveRDS(draw_store, file.path(RES, "crosssite_bootstrap_draws.rds"))

## ---------------------------------------------------------------- console summary
f4 <- function(x) sprintf("%.4f", x)
cat("\n=== AUROC ===\n")
print(as.data.frame(au[, .(direction, panel, detector, configuration, scoring, auroc = f4(auroc),
                           ci = sprintf("%s-%s", f4(auroc_ci_lower), f4(auroc_ci_upper)), pauc = f4(pauc_sp99_normalised))]), row.names = FALSE)
cat("\n=== Contrasts (AUROC) ===\n")
print(as.data.frame(co[metric == "auroc", .(direction, panel, detector, contrast, configuration, delta_fmt, ci_fmt, interpretation)]), row.names = FALSE)
cat("\n=== Operating points ===\n")
print(as.data.frame(op[, .(direction, panel, detector, configuration, scoring, threshold_type, thr = signif(threshold, 6),
                           sens = f4(sensitivity), spec = f4(specificity), interpretation)]), row.names = FALSE)
cat("\n=== Unseen categories ===\n")
print(as.data.frame(un[row_type == "share", .(direction, panel, unseen_levels, n_unseen_any, share = f4(share_unseen_any), n_blocks_excluded)]), row.names = FALSE)
if (any(un$row_type == "excluding_unseen_blocks"))
  print(as.data.frame(un[row_type == "excluding_unseen_blocks", .(direction, panel, detector, configuration, quantity, value = f4(value),
                                                                ci = sprintf("%s-%s", f4(ci_lower), f4(ci_upper)))]), row.names = FALSE)
cat("\n=== Reproducibility (run 2 vs run 1) ===\n")
print(as.data.frame(rp), row.names = FALSE)
cat(sprintf("\nA7 evaluation runtime %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
