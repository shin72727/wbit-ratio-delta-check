# Representation and selection analyses (REPSEL; Supplemental Tables 10-12), stage 1: BUILD
# (no model training).
#
# Adapted from band_dose/01_build_band_features.R (reconstruction of current/previous
# levels, validation gates, shadow parquet contract) and
# band_dose/16_lft_matched_sets.R (ranks <= 10 taken from the stored ratio_conv__).
# Rule and AUROC functions are the band-analysis copies (scripts/rule_functions.R,
# scripts/auc_functions.R).
#
# Reads the locked workspace and band_dose READ-ONLY; writes only under additional_analyses.
#
# Outputs
#   features/{site}_{panel}_repsel_features.rds   per-record raw, log and ratio deltas
#   results/repsel_lft_train_auroc_selection.csv   V10 training-split AUROC selection
#   results/repsel_lft_random_sets.csv             V8 random ratio sets (200 per site)
#   results/repsel_build_feature_summary.csv       missingness / imputation / robust scales
#   results/repsel_build_gates.csv                 all validation gates
#   roots/REPSEL_*                                 shadow analysis roots for the locked trainer
#   roots/manifest.csv                             one row per FNN training job
#   roots/expected_predictors.csv                  intended numeric predictors per job/site
#   roots/manifest_reused.csv                      band_dose predictions reused (V0/V1 LFT, V7)

LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
t_start <- Sys.time()
cat("REPSEL build started", format(t_start), "\n")
for (d in c("features", "roots", "results", "logs")) {
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
}
source(file.path(OUT, "scripts", "rule_functions.R"))  # rule functions (same computation as the locked rule)
source(file.path(OUT, "scripts", "auc_functions.R"))   # AUROC computation of the locked evaluator

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                simplifyVector = FALSE)
analysis_id <- as.character(cfg$analysis_id)
FNN_SEED <- 20260822L
EXTRA_SEEDS <- c(1001L, 2002L, 3003L, 4004L, 5005L)
RAND_SEED <- 20261021L; N_RAND <- 200L; N_RAND_NN <- 20L
stopifnot(as.integer(cfg$seeds$fnn) == FNN_SEED,
          as.integer(cfg$seeds$bootstrap) == 20260901L,
          as.integer(cfg$bootstrap_replicates) == 2000L)
SITES <- c("Samsung", "Ilsan")
PANELS <- c("LFT", "TFT")
ROOTS <- file.path(OUT, "roots")

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
panel_analytes <- function(panel) {
  n <- length(cfg$panels[[panel]]$analytes)
  sprintf("a%02d", seq_len(n))
}

## ---- gate bookkeeping: every gate must pass, otherwise stop ----
gate_rows <- list()
write_gates <- function() {
  if (length(gate_rows)) {
    fwrite(rbindlist(gate_rows, fill = TRUE),
           file.path(OUT, "results", "repsel_build_gates.csv"))
  }
}
gate <- function(name, site, panel, value, tol, detail = "") {
  passed <- isTRUE(is.finite(value) && value <= tol)
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(
    gate = name, site = site, panel = panel, value = value, tolerance = tol,
    passed = passed, detail = detail)
  cat(sprintf("[gate %s] %s %s: value=%.3g tol=%.3g -> %s %s\n", name, site, panel,
              value, tol, if (passed) "PASS" else "FAIL", detail))
  if (!passed) {
    write_gates()
    stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail)
  }
  invisible(TRUE)
}

## ---- locked eligible ICC ranking (as band_dose band_def) ----
eligible_ranking <- function(site, panel) {
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings",
                       paste0(site, "_", panel, "_icc.csv")), encoding = "UTF-8")
  e <- r[eligible == TRUE][order(-icc, feature_id)]
  e[, rank_eligible2 := seq_len(.N)]
  if (!all(e$rank_eligible == e$rank_eligible2)) {
    stop(site, "-", panel, ": recomputed eligible ranking disagrees with locked")
  }
  e[, .(rank = rank_eligible2, feature_id, numerator_id, denominator_id,
        numerator, denominator, icc)]
}

## diagnostic (non-stopping) versions of the two locked robust scale rules
rule_scale_info <- function(x0) {
  ce <- median(x0); mad_s <- 1.4826 * median(abs(x0 - ce))
  iqr_s <- IQR(x0, type = 7) / 1.349
  use_iqr <- !is.finite(mad_s) || mad_s <= 0
  list(centre = ce, scale = if (use_iqr) iqr_s else mad_s,
       source = if (use_iqr) "IQR/1.349 fallback" else "1.4826*MAD")
}
nn_scale_info <- function(x0) {  # mirrors robust_numeric_transform of the locked trainer
  x0 <- x0[is.finite(x0)]
  ce <- median(x0)
  q <- quantile(x0, c(0.25, 0.75), type = 7, names = FALSE)
  s <- (q[2] - q[1]) / 1.349; src <- "IQR/1.349"
  tol <- 1e-12 * max(1, abs(ce))
  if (!is.finite(s) || s <= tol) { s <- 1.4826 * median(abs(x0 - ce)); src <- "1.4826*MAD fallback" }
  if (!is.finite(s) || s <= tol) src <- "DROPPED (zero scale)"
  list(centre = ce, scale = s, source = src)
}
mw_auc <- function(label, score) {  # Mann-Whitney AUROC, ties = 0.5
  r <- frank(score, ties.method = "average")
  n1 <- sum(label == 1L); n0 <- sum(label == 0L)
  (sum(r[label == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

feat <- list(); rankings <- list(); summary_rows <- list(); selection_rows <- list()
locked_order <- list()

for (site in SITES) for (panel in PANELS) {
  tag <- paste(site, panel, sep = "_")
  cat("\n==== ", tag, " ====\n", sep = "")
  analytes <- panel_analytes(panel)
  K_icc <- as.integer(cfg$selected_ratio_counts[[panel]])
  e <- eligible_ranking(site, panel)
  rankings[[tag]] <- e
  if (panel == "LFT") stopifnot(nrow(e) == 28L, K_icc == 10L)
  if (panel == "TFT") stopifnot(nrow(e) == 3L, K_icc == 3L)
  sel <- fread(file.path(LOCKED, "outputs", "feature_rankings",
                         paste0(tag, "_selected.csv")), encoding = "UTF-8")
  setorder(sel, selected_order)
  if (!identical(sel$feature_id, e$feature_id[seq_len(K_icc)])) {
    stop(tag, ": locked selected ratios are not the eligible ranks 1..", K_icc)
  }
  icc_fids <- e$feature_id[seq_len(K_icc)]
  visits <- npath(LOCKED, "derived", "visits", paste0(tag, "_visits.parquet"))
  paired <- npath(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet"))

  ## events: daily-dedup visits with recomputed index_event_id + raw analytes (verbatim band_dose)
  dbExecute(con, "DROP TABLE IF EXISTS events")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE events AS SELECT ",
    "sha256(", sqlq(paste0(analysis_id, "|analysis-event|")),
    "||site||'|'||panel||'|'||patient_key||'|'||barcode_key||'|'||",
    "CAST(collection_date AS VARCHAR)) event_id,",
    paste0("CAST(", analytes, " AS DOUBLE) AS cur__", analytes, collapse = ","),
    " FROM (SELECT * EXCLUDE(daily_row) FROM (",
    "SELECT *,row_number() OVER (PARTITION BY site,panel,patient_key,collection_date ",
    "ORDER BY collection_ts,barcode_key) daily_row FROM read_parquet(", sqlq(visits),
    ") WHERE site=", sqlq(site), " AND panel=", sqlq(panel), ") WHERE daily_row=1)"
  ))
  ## paired records + donor current + recovered recipient previous (verbatim band_dose)
  dbExecute(con, "DROP TABLE IF EXISTS prevs")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE prevs AS SELECT p.recipient_event_id,",
    paste0("e.cur__", analytes, "-p.conv__", analytes, " AS prev__", analytes,
           collapse = ","),
    " FROM read_parquet(", sqlq(paired), ") p JOIN events e ",
    "ON p.recipient_event_id=e.event_id WHERE p.\"label\"=0"
  ))
  dbExecute(con, "DROP TABLE IF EXISTS recs")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE recs AS SELECT p.*,",
    paste0("e.cur__", analytes, collapse = ","), ",",
    paste0("v.prev__", analytes, collapse = ","),
    " FROM read_parquet(", sqlq(paired), ") p ",
    "JOIN events e ON p.donor_event_id=e.event_id ",
    "JOIN prevs v ON p.recipient_event_id=v.recipient_event_id"
  ))
  n_paired <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(",
                                     sqlq(paired), ")"))$n
  n_recs <- dbGetQuery(con, "SELECT count(*) n FROM recs")$n
  gate("join_rows", site, panel, abs(n_recs - n_paired), 0,
       sprintf("reconstructed records %d vs locked paired %d", n_recs, n_paired))

  ## Gate A: cur - prev reproduces stored conv__ on simulated rows
  vA <- dbGetQuery(con, paste0(
    "SELECT max(greatest(",
    paste0("abs(cur__", analytes, "-prev__", analytes, "-conv__", analytes, ")",
           collapse = ","),
    ")) mx FROM recs WHERE \"label\"=1"))$mx
  gate("A_conv_reconstruction", site, panel, vA, 1e-6,
       "max|cur-prev-conv__| on simulated rows")
  ## Gate B: reconstructed ICC top-K log-ratio deltas reproduce stored ratio_conv__
  vB <- max(vapply(seq_len(nrow(sel)), function(k) {
    fid <- sel$feature_id[k]; nu <- sel$numerator_id[k]; de <- sel$denominator_id[k]
    dbGetQuery(con, paste0(
      "SELECT max(abs((ln(cur__", nu, ")-ln(cur__", de, "))-(ln(prev__", nu,
      ")-ln(prev__", de, "))-ratio_conv__", fid, ")) mx FROM recs"))$mx
  }, numeric(1)))
  gate("B_icc_ratio_reconstruction", site, panel, vB, 1e-6,
       sprintf("max|reconstructed - stored ratio_conv__| over %d ICC ratios, all rows", nrow(sel)))
  n_nonpos_stored <- dbGetQuery(con, paste0(
    "SELECT count(*) n FROM recs WHERE ",
    paste0("cur__", analytes, "<=0 OR prev__", analytes, "<=0", collapse = " OR ")))$n
  cat(sprintf("%s: records with any non-positive current/previous level: %d\n", tag, n_nonpos_stored))

  ## log analyte deltas and all eligible ratio deltas (NULL when a component <= 0)
  ld_sql <- paste0("CASE WHEN cur__", analytes, ">0 AND prev__", analytes,
                   ">0 THEN ln(cur__", analytes, ")-ln(prev__", analytes,
                   ") ELSE NULL END AS ld__", analytes)
  rd_sql <- vapply(seq_len(nrow(e)), function(k) {
    fid <- e$feature_id[k]; nu <- e$numerator_id[k]; de <- e$denominator_id[k]
    paste0("CASE WHEN cur__", nu, ">0 AND cur__", de, ">0 AND prev__", nu,
           ">0 AND prev__", de, ">0 THEN (ln(cur__", nu, ")-ln(cur__", de,
           "))-(ln(prev__", nu, ")-ln(prev__", de, ")) ELSE NULL END AS rd__", fid)
  }, character(1))
  dbExecute(con, "DROP TABLE IF EXISTS feats")
  dbExecute(con, paste0("CREATE TEMP TABLE feats AS SELECT *,",
                        paste(c(ld_sql, rd_sql), collapse = ","), " FROM recs"))
  raw_cols <- c(paste0("ld__", analytes), paste0("rd__", e$feature_id))
  med <- dbGetQuery(con, paste0(
    "SELECT ", paste0("median(", raw_cols, ") m__", raw_cols, collapse = ","), ",",
    paste0("avg(CASE WHEN ", raw_cols, " IS NULL THEN 1.0 ELSE 0.0 END) mt__", raw_cols,
           collapse = ","),
    " FROM feats WHERE split='train' AND \"label\"=0"))
  miss_all <- dbGetQuery(con, paste0(
    "SELECT ", paste0("avg(CASE WHEN ", raw_cols, " IS NULL THEN 1.0 ELSE 0.0 END) ma__",
                      raw_cols, collapse = ","), " FROM feats"))
  imp <- data.table(
    column = raw_cols,
    train_control_median = as.numeric(unlist(med[paste0("m__", raw_cols)])),
    missing_fraction_train_controls = as.numeric(unlist(med[paste0("mt__", raw_cols)])),
    missing_fraction_all = as.numeric(unlist(miss_all[paste0("ma__", raw_cols)])))
  if (anyNA(imp$train_control_median)) stop(tag, ": a feature has no finite training-control values")
  ## training-control median imputation, same SQL construction as band_dose
  imp_names <- sub("^(ld|rd)__", "\\1i__", raw_cols)
  coalesce_sql <- paste0("coalesce(", raw_cols, ",",
                         sprintf("%.17g", imp$train_control_median), ") AS ", imp_names)
  dbExecute(con, "DROP TABLE IF EXISTS feats_imp")
  dbExecute(con, paste0("CREATE TEMP TABLE feats_imp AS SELECT *,",
                        paste(coalesce_sql, collapse = ","), " FROM feats"))
  pull <- c("record_id", "pair_id", "split", "\"label\"", "recipient_event_id",
            paste0("conv__", analytes), paste0("ratio_conv__", icc_fids),
            raw_cols, imp_names)
  dt <- as.data.table(dbGetQuery(con, paste0(
    "SELECT ", paste(pull, collapse = ","),
    " FROM feats_imp ORDER BY split,pair_id,recipient_event_id,\"label\"")))
  dt[, label := as.integer(label)]

  ## the locked paired parquet (file order) for order / identity checks
  lk <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(paired), ")")))
  lk[, label := as.integer(label)]
  locked_order[[tag]] <- lk
  gate("record_order", site, panel,
       as.numeric(!identical(dt$record_id, lk$record_id)), 0,
       "feature rows in locked parquet order (split,pair_id,recipient_event_id,label)")
  gate("record_id_unique", site, panel, as.numeric(anyDuplicated(dt$record_id) > 0), 0,
       "record_id unique within site-panel")
  conv_same <- all(vapply(analytes, function(a)
    identical(dt[[paste0("conv__", a)]], lk[[paste0("conv__", a)]]), logical(1)))
  gate("conv_identity", site, panel, as.numeric(!conv_same), 0,
       "feature-matrix conv__ identical to locked")

  ## Gate B2 (LFT): reconstructed deltas for ranks 11-28 vs band_dose bdi__
  if (nrow(e) > K_icc) {
    bm <- readRDS(file.path(BD, "rule", paste0(tag, "_band_matrix.rds")))$dt
    hi <- e[rank > K_icc]
    miss_b <- setdiff(paste0("bdi__", hi$feature_id), names(bm))
    if (length(miss_b)) stop(tag, ": band matrix lacks ", paste(miss_b, collapse = ","))
    bm <- bm[match(dt$record_id, bm$record_id)]
    stopifnot(identical(bm$record_id, dt$record_id))
    d_nonimp <- max(vapply(hi$feature_id, function(f) {
      x <- dt[[paste0("rd__", f)]]; ok <- !is.na(x)
      if (!any(ok)) return(0)
      max(abs(x[ok] - bm[[paste0("bdi__", f)]][ok]))
    }, numeric(1)))
    d_all <- max(vapply(hi$feature_id, function(f)
      max(abs(dt[[paste0("rdi__", f)]] - bm[[paste0("bdi__", f)]])), numeric(1)))
    n_imp <- sum(vapply(hi$feature_id, function(f) sum(is.na(dt[[paste0("rd__", f)]])), numeric(1)))
    gate("B2_ranks11_28_vs_band_dose", site, panel, d_nonimp, 1e-6,
         sprintf("max|reconstructed - bdi__| where not imputed (%d ratios)", nrow(hi)))
    gate("B2_all_rows_incl_imputed", site, panel, d_all, 1e-6,
         sprintf("supplementary: imputed values included (%d imputed cells)", n_imp))
  }

  ## final per-record features: raw deltas, imputed log deltas, ratio deltas
  ## (ranks 1..K = stored locked ratio_conv__ values; ranks > K = reconstructed + imputed)
  F <- dt[, .(record_id, pair_id, split, label, recipient_event_id)]
  for (a in analytes) set(F, j = paste0("conv__", a), value = dt[[paste0("conv__", a)]])
  for (a in analytes) set(F, j = paste0("ln__", a), value = dt[[paste0("ldi__", a)]])
  for (k in seq_len(nrow(e))) {
    f <- e$feature_id[k]
    set(F, j = paste0("ratio__", f),
        value = if (k <= K_icc) dt[[paste0("ratio_conv__", f)]] else dt[[paste0("rdi__", f)]])
  }
  num_cols <- setdiff(names(F), c("record_id", "pair_id", "split", "label", "recipient_event_id"))
  n_na <- sum(vapply(num_cols, function(cn) sum(!is.finite(F[[cn]])), numeric(1)))
  gate("features_finite", site, panel, n_na, 0, "non-finite cells in final feature matrix")

  ## Gate D: rule scores from V0 and V1 inputs reproduce the locked rule predictions
  tc <- F$split == "train" & F$label == 0L
  conv_cols <- paste0("conv__", analytes)
  X0 <- as.matrix(F[, ..conv_cols]); storage.mode(X0) <- "double"
  s_v0 <- rule_score(X0, fit_robust_rule_scales(X0, tc))
  icc_cols <- paste0("ratio__", icc_fids)
  X1 <- cbind(X0, as.matrix(F[, ..icc_cols])); storage.mode(X1) <- "double"
  s_v1 <- rule_score(X1, fit_robust_rule_scales(X1, tc))
  for (cf in c("conventional", "ratio_augmented")) {
    pp <- npath(LOCKED, "outputs", "predictions", "rule",
                paste0(tag, "_", cf, "_predictions.parquet"))
    locked_rule <- as.data.table(dbGetQuery(con, paste0(
      "SELECT record_id, score FROM read_parquet(", sqlq(pp), ")")))
    mine <- data.table(record_id = F$record_id,
                       my = if (cf == "conventional") s_v0 else s_v1)
    m <- merge(mine, locked_rule, by = "record_id")
    if (nrow(m) != nrow(locked_rule)) stop(tag, " ", cf, ": rule prediction join mismatch")
    gate(paste0("D_rule_", if (cf == "conventional") "V0" else "V1", "_vs_locked"),
         site, panel, m[, max(abs(my - score))], 1e-9,
         sprintf("per-record |score diff| on %d locked %s rule predictions", nrow(m), cf))
  }
  ## Gate D2 (LFT, supplementary): V7 broad7 rule score from these features equals band_dose
  if (panel == "LFT") {
    b7 <- fread(file.path(BD, "lftm_sets_definition.csv"), encoding = "UTF-8")
    this_site <- site
    b7 <- b7[b7$site == this_site & b7$set == "broad7"]
    stopifnot(nrow(b7) == 7L)
    b7_cols <- paste0("ratio__", b7$feature_id)
    X7 <- cbind(X0, as.matrix(F[, ..b7_cols])); storage.mode(X7) <- "double"
    s_v7 <- rule_score(X7, fit_robust_rule_scales(X7, tc))
    lr <- readRDS(file.path(BD, "rule", "lftm_rule_scores.rds"))[[tag]]
    m7 <- merge(data.table(record_id = F$record_id, my = s_v7), lr[, .(record_id, broad7)],
                by = "record_id")
    if (nrow(m7) != nrow(lr)) stop(tag, ": broad7 join mismatch")
    gate("D2_rule_V7_broad7_vs_band_dose", site, panel, m7[, max(abs(my - broad7))], 1e-9,
         "supplementary: band_dose lftm_rule_scores.rds broad7")
  }

  ## per-feature summary: missingness, imputation, rule and NN robust scales (training controls)
  for (cn in num_cols) {
    x0 <- F[[cn]][tc]
    ri <- rule_scale_info(x0); ni <- nn_scale_info(x0)
    src_col <- if (startsWith(cn, "ln__")) sub("^ln__", "ld__", cn) else
      if (startsWith(cn, "ratio__")) sub("^ratio__", "rd__", cn) else NA_character_
    im <- if (!is.na(src_col)) imp[column == src_col] else NULL
    fid <- sub("^ratio__", "", cn)
    rk <- if (startsWith(cn, "ratio__")) e[feature_id == fid, rank] else NA_integer_
    summary_rows[[paste(tag, cn)]] <- data.table(
      site = site, panel = panel, feature = cn,
      type = if (startsWith(cn, "conv__")) "raw_delta" else
        if (startsWith(cn, "ln__")) "log_delta" else "log_ratio_delta",
      eligible_icc_rank = rk,
      value_source = if (startsWith(cn, "conv__")) "locked conv__" else
        if (startsWith(cn, "ln__")) "reconstructed, train-control median imputed" else
          if (rk <= K_icc) "locked ratio_conv__ (stored)" else
            "reconstructed, train-control median imputed",
      missing_fraction_train_controls = if (is.null(im)) 0 else im$missing_fraction_train_controls,
      missing_fraction_all = if (is.null(im)) 0 else im$missing_fraction_all,
      imputation_median = if (is.null(im)) NA_real_ else im$train_control_median,
      rule_centre = ri$centre, rule_scale = ri$scale, rule_scale_source = ri$source,
      nn_centre = ni$centre, nn_scale = ni$scale, nn_scale_source = ni$source)
  }
  ## for ranks <= K the stored values are used; report reconstructed missingness too
  if (any(imp[startsWith(column, "rd__")][match(paste0("rd__", icc_fids), column),
                                          missing_fraction_all] > 0)) {
    cat(tag, ": NOTE some ICC-selected ratio reconstructions had non-positive levels",
        "(stored locked values are used for these columns)\n")
  }

  ## V10 selection (LFT): training-split AUROC of |robust z| per ratio delta
  if (panel == "LFT") {
    tr <- F$split == "train"
    lab_tr <- F$label[tr]
    pid_tr <- F$pair_id[tr]
    stopifnot(!is.unsorted(pid_tr))
    pidx_tr <- cumsum(c(TRUE, pid_tr[-1L] != pid_tr[-length(pid_tr)]))
    aucs <- vapply(e$feature_id, function(f) {
      x <- matrix(F[[paste0("ratio__", f)]], ncol = 1L)
      z <- rule_score(x, fit_robust_rule_scales(x, tc))
      a1 <- mw_auc(lab_tr, z[tr])
      a2 <- weighted_auc_prepared(prepare_weighted_auc(lab_tr, z[tr], pidx_tr),
                                  rep(1, max(pidx_tr)))
      if (abs(a1 - a2) > 1e-10) stop(tag, " ", f, ": AUROC implementations disagree")
      a1
    }, numeric(1))
    s <- copy(e)[, train_auroc := aucs]
    setorder(s, -train_auroc, rank)  # ties broken by ICC rank
    s[, auc_rank := seq_len(.N)]
    setorder(s, rank)
    s[, `:=`(in_icc10 = rank <= 10L, in_auc10 = auc_rank <= 10L)]
    selection_rows[[site]] <- s[, .(site = site, eligible_icc_rank = rank, feature_id,
                                    numerator_id, denominator_id,
                                    ratio = paste0(numerator, "/", denominator),
                                    icc, train_auroc, auc_rank, in_icc10, in_auc10,
                                    n_train_records = sum(tr),
                                    n_train_simulated = sum(lab_tr == 1L),
                                    n_train_authentic = sum(lab_tr == 0L))]
  }

  feat[[tag]] <- list(dt = F, ratio_defs = e, analytes = analytes, K_icc = K_icc,
                      icc_fids = icc_fids, imputation = imp)
  saveRDS(feat[[tag]], file.path(OUT, "features", paste0(tag, "_repsel_features.rds")),
          compress = FALSE)
  cat(sprintf("%s: features saved (%d records, %d numeric columns)\n", tag, nrow(F),
              length(num_cols)))
  for (tb in c("feats_imp", "feats", "recs", "prevs", "events")) {
    dbExecute(con, paste0("DROP TABLE IF EXISTS ", tb))
  }
}

fwrite(rbindlist(summary_rows), file.path(OUT, "results", "repsel_build_feature_summary.csv"))
fs <- rbindlist(summary_rows)
gate("rule_scales_positive", "all", "LFT+TFT",
     fs[, sum(!is.finite(rule_scale) | rule_scale <= 0)], 0,
     "features with zero/non-finite rule robust scale on training controls")
gate("nn_scales_positive", "all", "LFT+TFT",
     fs[, sum(nn_scale_source == "DROPPED (zero scale)")], 0,
     "features the locked FNN preprocessor would drop for zero scale")

## ---- V10 selection table, overlap and Spearman ----
selection <- rbindlist(selection_rows)
fwrite(selection, file.path(OUT, "results", "repsel_lft_train_auroc_selection.csv"))
cat("\nV10 training-split AUROC selection:\n")
for (s_ in SITES) {
  ss <- selection[site == s_]
  rho <- cor(ss$icc, ss$train_auroc, method = "spearman")
  cat(sprintf("%s: |ICC10 & AUC10| = %d; Spearman(ICC, train AUROC) = %.3f (n = %d)\n",
              s_, sum(ss$in_icc10 & ss$in_auc10), rho, nrow(ss)))
  print(as.data.frame(ss[order(auc_rank), .(eligible_icc_rank, feature_id, ratio,
                                            icc = round(icc, 4),
                                            train_auroc = round(train_auroc, 4),
                                            auc_rank, in_icc10)]), row.names = FALSE)
}

## ---- V8 random sets (set.seed(20261021); Samsung then Ilsan; 200 x sample(28, 10)) ----
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
set.seed(RAND_SEED)
rand_rows <- list()
for (site in c("Samsung", "Ilsan")) for (k in seq_len(N_RAND)) {
  r <- sample(28, 10)
  e <- rankings[[paste0(site, "_LFT")]]
  rs <- sort(r)
  rand_rows[[length(rand_rows) + 1L]] <- data.table(
    site = site, k = k, ranks = paste(rs, collapse = ";"),
    ranks_draw_order = paste(r, collapse = ";"),
    feature_ids = paste(e$feature_id[rs], collapse = ";"),
    identical_to_icc10 = setequal(rs, 1:10),
    n_overlap_icc10 = sum(rs <= 10L),
    mean_icc = mean(e$icc[rs]),
    used_for_nn = k <= N_RAND_NN)
}
rand <- rbindlist(rand_rows)
fwrite(rand, file.path(OUT, "results", "repsel_lft_random_sets.csv"))
cat(sprintf("\nRandom sets: %d rows; identical to ICC10: %d; duplicated sets within site: %d\n",
            nrow(rand), sum(rand$identical_to_icc10),
            sum(duplicated(rand[, .(site, ranks)]))))

## ---- shadow roots ----
core_cols <- c("site", "panel", "split", "pair_id", "record_id", "recipient_event_id",
               "donor_event_id", "label", "patient_key", "collection_date",
               "coarse_location", "age", "sex", "department")
spec <- function(out, src) data.table(out = out, src = src)
root_specs <- function(site, panel) {
  tag <- paste(site, panel, sep = "_")
  ff <- feat[[tag]]; a <- ff$analytes; icc <- ff$icc_fids; e <- ff$ratio_defs
  raw_conv <- spec(paste0("conv__", a), paste0("p.conv__", a))
  ln_conv <- spec(paste0("conv__ln_", a), paste0("f.ln__", a))
  ln_ratio <- spec(paste0("ratio_conv__ln_", a), paste0("f.ln__", a))
  rset <- function(fids) spec(paste0("ratio_conv__", fids), paste0("f.ratio__", fids))
  rconv <- function(fids) spec(paste0("conv__", fids), paste0("f.ratio__", fids))
  out <- list()
  P <- paste0("REPSEL_", panel, "_")
  out[[paste0(P, "LOG")]] <- list(conv = ln_conv, ratio = rset(icc))
  out[[paste0(P, "RAWLOG")]] <- list(conv = raw_conv, ratio = ln_ratio)
  out[[paste0(P, "RAWLOGICC")]] <- list(conv = raw_conv, ratio = rbind(ln_ratio, rset(icc)))
  ## ratio-only network: configuration conventional with the ratios written as conv__ columns; the
  ## ratio_conv__ columns only complete the trainer's column contract and are not used
  out[[paste0(P, "RATIOONLY")]] <- list(conv = rconv(icc), ratio = rset(icc))
  if (panel == "LFT") {
    out[[paste0(P, "ALL28")]] <- list(conv = raw_conv, ratio = rset(e$feature_id))
    this_site <- site
    sel_s <- selection[selection$site == this_site & selection$in_auc10]
    a10 <- sel_s[order(auc_rank), feature_id]
    stopifnot(length(a10) == 10L)
    out[[paste0(P, "AUC10")]] <- list(conv = raw_conv, ratio = rset(a10))
    for (k_ in seq_len(N_RAND_NN)) {
      rr <- rand[rand$site == this_site & rand$k == k_]
      stopifnot(nrow(rr) == 1L)
      rk <- as.integer(strsplit(rr$ranks, ";")[[1]])
      stopifnot(length(rk) == 10L)
      out[[sprintf("%sRAND%02d", P, k_)]] <- list(conv = raw_conv, ratio = rset(e$feature_id[rk]))
    }
  }
  out
}

expected_rows <- list()
write_root_config <- function(root, seed = NULL) {
  dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
  dst <- file.path(root, "config", "analysis_config.json")
  if (is.null(seed)) {
    ok <- file.copy(file.path(LOCKED, "config", "analysis_config.json"), dst, overwrite = TRUE)
    stopifnot(ok)
    same <- unname(tools::md5sum(dst)) ==
      unname(tools::md5sum(file.path(LOCKED, "config", "analysis_config.json")))
    gate("config_copy", basename(root), "-", as.numeric(!same), 0, "byte-identical locked config")
  } else {
    c2 <- cfg; c2$seeds$fnn <- as.integer(seed)
    write_json(c2, dst, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    back <- fromJSON(dst, simplifyVector = FALSE)
    ok_seed <- identical(as.integer(back$seeds$fnn), as.integer(seed))
    back$seeds$fnn <- cfg$seeds$fnn
    same <- identical(back, cfg)
    gate("config_seed", basename(root), "-", as.numeric(!(same && ok_seed)), 0,
         sprintf("parsed config equals locked except seeds.fnn=%d", seed))
  }
}

check_parquet <- function(outp, root_name, site, panel, conv_out, ratio_out,
                          ff, lk, src_spec) {
  chk <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(outp), ")")))
  chk[, label := as.integer(label)]
  fails <- character(0)
  if (nrow(chk) != nrow(lk) || !identical(chk$record_id, lk$record_id)) fails <- c(fails, "C_rows_order")
  for (cc in core_cols) if (!identical(chk[[cc]], lk[[cc]])) fails <- c(fails, paste0("C_core_", cc))
  for (cc in grep("^conv__a[0-9]+$", names(chk), value = TRUE)) {
    if (!identical(chk[[cc]], lk[[cc]])) fails <- c(fails, paste0("C_rawconv_", cc))
  }
  for (cc in intersect(grep("^ratio_conv__lr__", names(chk), value = TRUE),
                       grep("^ratio_conv__lr__", names(lk), value = TRUE))) {
    if (!identical(chk[[cc]], lk[[cc]])) fails <- c(fails, paste0("C_stored_ratio_", cc))
  }
  conv_have <- grep("^conv__", names(chk), value = TRUE)
  ratio_have <- grep("^ratio_conv__", names(chk), value = TRUE)
  if (!identical(conv_have, conv_out)) fails <- c(fails, "E_conv_prefix_columns")
  if (!identical(ratio_have, ratio_out)) fails <- c(fails, "E_ratio_conv_prefix_columns")
  for (cc in c(conv_have, ratio_have)) {
    if (any(!is.finite(chk[[cc]]))) fails <- c(fails, paste0("E_nonfinite_", cc))
  }
  if (!is.null(src_spec)) {  # values equal the feature matrix sources
    for (i in seq_len(nrow(src_spec))) {
      s <- src_spec$src[i]; o <- src_spec$out[i]
      ref <- if (startsWith(s, "p.")) lk[[sub("^p\\.", "", s)]] else ff$dt[[sub("^f\\.", "", s)]]
      if (!identical(chk[[o]], ref)) fails <- c(fails, paste0("E_values_", o))
    }
  }
  extra <- setdiff(names(chk), c(core_cols, conv_have, ratio_have))
  if (length(extra)) fails <- c(fails, paste0("E_unexpected_", extra))
  gate("C_E_parquet_contract", paste(root_name, site), panel, length(fails), 0,
       if (length(fails)) paste(fails, collapse = ",") else
         sprintf("%d rows; conv__=%d ratio_conv__=%d", nrow(chk), length(conv_have), length(ratio_have)))
}

root_names_written <- character(0)
for (panel in PANELS) for (site in SITES) {
  tag <- paste(site, panel, sep = "_")
  ff <- feat[[tag]]; a <- ff$analytes; lk <- locked_order[[tag]]
  paired <- npath(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet"))
  fcols <- c("record_id", paste0("ln__", a), grep("^ratio__", names(ff$dt), value = TRUE))
  dbWriteTable(con, "f", as.data.frame(ff$dt[, ..fcols]), overwrite = TRUE)
  specs <- root_specs(site, panel)
  ## TFT environment-consistent baseline: byte copy of the locked TFT paired parquet
  if (panel == "TFT") {
    rn <- "REPSEL_TFT_RAWBASE"; root <- file.path(ROOTS, rn)
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
    outp <- file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet"))
    stopifnot(file.copy(paired, outp, overwrite = TRUE))
    if (site == SITES[1]) write_root_config(root)
    rc <- grep("^ratio_conv__", names(lk), value = TRUE)
    check_parquet(normalizePath(outp, winslash = "/"), rn, site, panel,
                  paste0("conv__", a), rc, ff = ff, lk = lk, src_spec = NULL)
    for (cf in c("conventional", "ratio_augmented")) {
      expected_rows[[length(expected_rows) + 1L]] <- data.table(
        root_name = rn, site = site, panel = panel, configuration = cf,
        predictors = paste(c("age", paste0("conv__", a), if (cf == "ratio_augmented") rc),
                           collapse = ";"))
    }
    root_names_written <- union(root_names_written, rn)
  }
  for (rn in names(specs)) {
    sp <- specs[[rn]]; root <- file.path(ROOTS, rn)
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
    if (site == SITES[1]) write_root_config(root)
    conv_sel <- paste0(sp$conv$src, " AS ", sp$conv$out)
    ratio_sel <- paste0(sp$ratio$src, " AS ", sp$ratio$out)
    core_sel <- paste0("p.", ifelse(core_cols == "label", "\"label\"", core_cols))
    outp <- normalizePath(file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet")),
                          winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0(
      "COPY (SELECT ", paste(c(core_sel, conv_sel, ratio_sel), collapse = ","),
      " FROM read_parquet(", sqlq(paired), ") p JOIN f USING(record_id)",
      " ORDER BY p.split,p.pair_id,p.recipient_event_id,p.\"label\") TO ", sqlq(outp),
      " (FORMAT PARQUET, COMPRESSION ZSTD)"))
    check_parquet(outp, rn, site, panel, sp$conv$out, sp$ratio$out,
                  ff = ff, lk = lk, src_spec = rbind(sp$conv, sp$ratio))
    cfgs <- if (grepl("_LOG$", rn)) c("conventional", "ratio_augmented") else
      if (grepl("_RATIOONLY$", rn)) "conventional" else "ratio_augmented"
    for (cf in cfgs) {
      expected_rows[[length(expected_rows) + 1L]] <- data.table(
        root_name = rn, site = site, panel = panel, configuration = cf,
        predictors = paste(c("age", sp$conv$out, if (cf == "ratio_augmented") sp$ratio$out),
                           collapse = ";"))
    }
    root_names_written <- union(root_names_written, rn)
  }
  dbExecute(con, "DROP TABLE IF EXISTS f")
  cat(tag, ": shadow parquets written for", length(specs) + (panel == "TFT"), "roots\n")
}

## ---- seed roots (config only; data read from the base root via --paired-glob) ----
seed_bases <- c("LOG", "RAWLOG", "RAWLOGICC", "RATIOONLY", "AUC10")
for (b in seed_bases) for (s in EXTRA_SEEDS) {
  root <- file.path(ROOTS, sprintf("REPSEL_LFT_%s_S%d", b, s))
  write_root_config(root, seed = s)
}

## ---- manifest (one row per training job = one trainer invocation) ----
variant_of <- function(rn) {
  nm <- sub("^REPSEL_(LFT|TFT)_", "", rn)
  switch(nm, RAWBASE = "V0 V1", LOG = "V2 V3", RAWLOG = "V4", RAWLOGICC = "V5",
         ALL28 = "V6", RATIOONLY = "V9", AUC10 = "V10",
         if (grepl("^RAND[0-9]{2}$", nm)) sprintf("V8_k%s", sub("^RAND", "", nm)) else stop(nm))
}
configs_of <- function(rn) {
  if (grepl("_(RAWBASE|LOG)$", rn)) "conventional ratio_augmented" else
    if (grepl("_RATIOONLY$", rn)) "conventional" else "ratio_augmented"
}
man <- rbindlist(lapply(root_names_written, function(rn) data.table(
  root_name = rn, variant = variant_of(rn), panel = sub("^REPSEL_(LFT|TFT)_.*$", "\\1", rn),
  sites = "Samsung Ilsan", configurations = configs_of(rn), seed = FNN_SEED,
  paired_glob = "", base_root = rn,
  root_path = normalizePath(file.path(ROOTS, rn), winslash = "/"))))
seed_man <- rbindlist(lapply(seed_bases, function(b) rbindlist(lapply(EXTRA_SEEDS, function(s) {
  base <- paste0("REPSEL_LFT_", b)
  data.table(root_name = sprintf("%s_S%d", base, s), variant = variant_of(base), panel = "LFT",
             sites = "Samsung Ilsan", configurations = configs_of(base), seed = s,
             paired_glob = paste0(normalizePath(file.path(ROOTS, base), winslash = "/"),
                                  "/derived/modeling/*_LFT_paired.parquet"),
             base_root = base,
             root_path = normalizePath(file.path(ROOTS, sprintf("%s_S%d", base, s)), winslash = "/"))
}))))
man <- rbind(man, seed_man)
man[, `:=`(panel_order = match(panel, c("LFT", "TFT")), is_seed_root = paired_glob != "")]
setorder(man, panel_order, is_seed_root, base_root, seed)
man[, c("panel_order", "is_seed_root") := NULL]
fwrite(man, file.path(ROOTS, "manifest.csv"))
fwrite(rbindlist(expected_rows), file.path(ROOTS, "expected_predictors.csv"))
cat(sprintf("\nmanifest: %d training jobs (%d base roots, %d seed roots)\n", nrow(man),
            sum(man$paired_glob == ""), sum(man$paired_glob != "")))

## ---- reused band_dose predictions (NOT retrained; documented for the evaluation stage) ----
reuse <- rbind(
  data.table(variant = "V0", configuration = "conventional", seed = FNN_SEED,
             source_root = file.path(BD, "roots", "VALIDATE_top10")),
  data.table(variant = "V1", configuration = "ratio_augmented", seed = FNN_SEED,
             source_root = file.path(BD, "roots", "VALIDATE_top10")),
  rbindlist(lapply(EXTRA_SEEDS, function(s) rbind(
    data.table(variant = "V0", configuration = "conventional", seed = s,
               source_root = file.path(BD, "roots", sprintf("SEED_top10_%d", s))),
    data.table(variant = "V1", configuration = "ratio_augmented", seed = s,
               source_root = file.path(BD, "roots", sprintf("SEED_top10_%d", s)))))),
  data.table(variant = "V7", configuration = "ratio_augmented", seed = FNN_SEED,
             source_root = file.path(BD, "roots", "LFTM_broad7")))
reuse[, panel := "LFT"]
miss_files <- 0L
for (i in seq_len(nrow(reuse))) {
  rc <- fromJSON(file.path(reuse$source_root[i], "config", "analysis_config.json"),
                 simplifyVector = FALSE)
  if (as.integer(rc$seeds$fnn) != reuse$seed[i]) stop("reused root seed mismatch: ", reuse$source_root[i])
  for (s_ in SITES) {
    if (!file.exists(file.path(reuse$source_root[i], "outputs", "predictions", "fnn",
                               paste0(s_, "_LFT_", reuse$configuration[i], "_predictions.parquet")))) {
      miss_files <- miss_files + 1L
    }
  }
}
gate("reused_predictions_present", "both", "LFT", miss_files, 0,
     "band_dose V0/V1 (seed 20260822 and 5 additional seeds) and V7 prediction parquets exist; config seeds match")
fwrite(reuse, file.path(ROOTS, "manifest_reused.csv"))

write_gates()
cat(sprintf("\nAll %d gates passed. Runtime %.1f s\n", length(gate_rows),
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
