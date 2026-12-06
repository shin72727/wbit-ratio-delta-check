# Representation and selection analyses (REPSEL; Supplemental Tables 10-11), neural-network evaluation.
# Adapted from band_dose/05_fnn_dose.R and band_dose/18_lft_matched_eval.R.
#  * Loads validation + test predictions of every NN variant (manifest.csv + manifest_reused.csv),
#    aligned per site-panel by (pair_id, record_id) exactly as the locked evaluator orders them.
#  * Point AUROC (unit pair weights) and per-draw AUROC with the regenerated locked common draws
#    (seed 20260901; strata Ilsan CBC/LFT/TFT, Samsung CBC/LFT/TFT; CBC draws consumed, not used).
#  * Gate E: the regenerated draws applied to the LOCKED fnn predictions reproduce the stored
#    per-draw AUROC (max |diff| <= 1e-10) for conventional (and, as an added check,
#    ratio_augmented) in LFT and TFT. No result file is written unless every gate passes.
#  * Validation-derived threshold (authentic validation controls, specificity >= 0.99,
#    select_validation_threshold) and test sensitivity / specificity (alert: score > threshold).
#  * Pre-specified contrasts with 95% percentile CIs (type 6) from the paired draws.
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "auc_functions.R"))   # AUROC computation of the locked evaluator
source(file.path(AW, "scripts", "rule_functions.R"))  # select_validation_threshold (locked threshold rule)
t_start <- Sys.time()
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
replicates <- as.integer(cfg$bootstrap_replicates); stopifnot(replicates == 2000L)
target_spec <- as.numeric(cfg$operating_threshold$target_specificity); stopifnot(abs(target_spec - 0.99) < 1e-12)
LOCKED_SEED <- as.integer(cfg$seeds$fnn); stopifnot(LOCKED_SEED == 20260822L)
ALT_SEEDS <- c(1001L, 2002L, 3003L, 4004L, 5005L)
RES <- file.path(AW, "results"); dir.create(RES, showWarnings = FALSE)
ci6 <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, type = 6)

## ---------------------------------------------------------------- 1. prediction sources
man <- fread(file.path(AW, "roots", "manifest.csv"), colClasses = "character")
src_rows <- list()
for (i in seq_len(nrow(man))) {
  v <- strsplit(man$variant[i], " ", fixed = TRUE)[[1]]
  cf <- strsplit(man$configurations[i], " ", fixed = TRUE)[[1]]
  stopifnot(length(v) >= 1L, length(v) == length(cf))
  src_rows[[i]] <- data.table(variant = v, configuration = cf, seed = as.integer(man$seed[i]),
                              panel = man$panel[i], root = man$root_path[i], origin = "additional_analyses")
}
reu <- fread(file.path(AW, "roots", "manifest_reused.csv"), colClasses = "character")
src_rows[[length(src_rows) + 1L]] <- reu[, .(variant, configuration, seed = as.integer(seed), panel,
                                             root = source_root, origin = "band_dose")]
src <- rbindlist(src_rows)
stopifnot(!anyDuplicated(src[, .(panel, variant, seed)]))
lft_locked_vars <- c(paste0("V", 0:7), sprintf("V8_k%02d", 1:20), "V9", "V10")
seed_vars <- c("V0", "V1", "V2", "V3", "V4", "V5", "V9", "V10")
tft_vars <- c("V0", "V1", "V2", "V3", "V4", "V5", "V9")
stopifnot(setequal(src[panel == "LFT" & seed == LOCKED_SEED, variant], lft_locked_vars),
          nrow(src[panel == "LFT" & seed == LOCKED_SEED]) == length(lft_locked_vars))
for (s in ALT_SEEDS) stopifnot(setequal(src[panel == "LFT" & seed == s, variant], seed_vars),
                               nrow(src[panel == "LFT" & seed == s]) == length(seed_vars))
stopifnot(setequal(src[panel == "TFT", variant], tft_vars), all(src[panel == "TFT", seed] == LOCKED_SEED),
          nrow(src) == length(lft_locked_vars) + length(ALT_SEEDS) * length(seed_vars) + length(tft_vars))
src[, col := paste0(variant, "|", seed)]
cat("Prediction sources:", nrow(src), "variant x seed x panel entries\n")

pred_path <- function(root, site, panel, configuration)
  file.path(root, "outputs", "predictions", "fnn", sprintf("%s_%s_%s_predictions.parquet", site, panel, configuration))
read_pred <- function(path) {
  if (!file.exists(path)) stop("Missing predictions parquet: ", path)
  as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(split AS VARCHAR) AS split, CAST(pair_id AS VARCHAR) AS pair_id, ",
    "CAST(record_id AS VARCHAR) AS record_id, CAST(\"label\" AS INTEGER) AS \"label\", ",
    "CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS stored_threshold, ",
    "CAST(model_seed AS BIGINT) AS model_seed, CAST(\"configuration\" AS VARCHAR) AS cfg, ",
    "CAST(site AS VARCHAR) AS site, CAST(panel AS VARCHAR) AS panel ",
    "FROM read_parquet(", sqlq(normalizePath(path, winslash = "/")), ") ",
    "WHERE split IN ('validation','test') ORDER BY split, pair_id, record_id")))
}
op_metrics <- function(d) {
  thr <- select_validation_threshold(d$score, d$split, d$label, target_spec)
  te <- d[split == "test"]
  list(threshold = thr$threshold, validation_specificity = thr$specificity,
       n_validation_controls = sum(d$split == "validation" & d$label == 0L),
       sensitivity = mean(te$score[te$label == 1L] > thr$threshold),
       specificity = mean(te$score[te$label == 0L] <= thr$threshold),
       stored_threshold_identical = identical(thr$threshold, d$stored_threshold[1L]) &&
         uniqueN(d$stored_threshold) == 1L)
}

## ---------------------------------------------------------------- 2. assemble per-stratum tables
locked_metrics <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
test_tabs <- list(); metric_rows <- list(); locked_rows <- list(); env_rows <- list()
for (st in c("Samsung", "Ilsan")) for (pn in c("LFT", "TFT")) {
  tag <- paste(st, pn, sep = "_")
  s_src <- src[panel == pn]
  base <- NULL
  for (i in seq_len(nrow(s_src))) {
    r <- s_src[i]
    d <- read_pred(pred_path(r$root, st, pn, r$configuration))
    if (!all(d$model_seed == r$seed)) stop("model_seed mismatch: ", tag, " ", r$col)
    if (!all(d$cfg == r$configuration) || !all(d$site == st) || !all(d$panel == pn))
      stop("configuration/site/panel mismatch: ", tag, " ", r$col)
    if (any(!is.finite(d$score))) stop("non-finite score: ", tag, " ", r$col)
    m <- op_metrics(d)
    if (!m$stored_threshold_identical) stop("threshold not bit-identical to trainer threshold: ", tag, " ", r$col)
    te <- d[split == "test"]
    if (is.null(base)) {
      base <- te[, .(pair_id, record_id, label)]
    } else if (!identical(te$record_id, base$record_id) || !identical(te$pair_id, base$pair_id) ||
               !identical(te$label, base$label)) stop("test record alignment failed: ", tag, " ", r$col)
    base[[r$col]] <- te$score
    metric_rows[[paste(tag, r$col)]] <- data.table(
      variant = r$variant, site = st, panel = pn, seed = r$seed, col = r$col,
      threshold = m$threshold, sensitivity = m$sensitivity, specificity = m$specificity,
      configuration = r$configuration, source_root = r$root, n_test_records = nrow(te),
      n_validation_controls = m$n_validation_controls, validation_specificity = m$validation_specificity)
  }
  ## locked predictions (gate E input and environment check)
  for (cf in c("conventional", "ratio_augmented")) {
    d <- read_pred(pred_path(LOCKED, st, pn, cf))
    stopifnot(all(d$cfg == cf), all(d$site == st), all(d$panel == pn), all(d$model_seed == LOCKED_SEED))
    te <- d[split == "test"]
    if (!identical(te$record_id, base$record_id) || !identical(te$pair_id, base$pair_id) ||
        !identical(te$label, base$label)) stop("locked test record alignment failed: ", tag, " ", cf)
    lc <- paste0("LOCKED_", cf)
    base[[lc]] <- te$score
    m <- op_metrics(d)
    lm <- locked_metrics[site == st & panel == pn & detector == "fnn" & configuration == cf]
    stopifnot(nrow(lm) == 1L)
    locked_rows[[paste(tag, cf)]] <- data.table(site = st, panel = pn, configuration = cf,
      my_threshold = m$threshold, locked_threshold = lm$threshold,
      my_sensitivity = m$sensitivity, locked_sensitivity = lm$sensitivity,
      my_specificity = m$specificity, locked_specificity = lm$specificity,
      locked_auroc = lm$auroc, stored_threshold_identical = m$stored_threshold_identical)
    # environment check: this-environment locked-seed retrain vs the locked predictions
    env_var <- if (cf == "conventional") "V0" else "V1"
    ec <- paste0(env_var, "|", LOCKED_SEED)
    env_rows[[paste(tag, cf)]] <- data.table(site = st, panel = pn, configuration = cf,
      env_source = src[panel == pn & col == ec, root],
      max_abs_score_diff = max(abs(base[[ec]] - base[[lc]])))
  }
  test_tabs[[tag]] <- base
  cat(tag, ": aligned", ncol(base) - 3L, "score columns on", nrow(base), "test records\n")
}
metrics <- rbindlist(metric_rows); locked_chk <- rbindlist(locked_rows); env_chk <- rbindlist(env_rows)

## ---------------------------------------------------------------- 3. regenerated common draws
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
set.seed(as.integer(cfg$seeds$bootstrap))
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"), unique = TRUE)
setorder(jobs, site, panel)
stopifnot(identical(paste(jobs$site, jobs$panel),
                    c("Ilsan CBC", "Ilsan LFT", "Ilsan TFT", "Samsung CBC", "Samsung LFT", "Samsung TFT")))
draws <- list(); points <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]; tag <- paste(st, pn, sep = "_")
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]; stopifnot(length(bc) == 1L)
  if (pn == "CBC") {   # consume the RNG exactly as the locked evaluator did, compute nothing
    for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE))
    next
  }
  t0 <- Sys.time()
  s <- test_tabs[[tag]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  stopifnot(max(pair_index) == bc, all(tabulate(pair_index, nbins = bc) == 4L))
  score_cols <- setdiff(names(s), c("pair_id", "record_id", "label"))
  prepared <- lapply(score_cols, function(cn) prepare_weighted_auc(s$label, s[[cn]], pair_index))
  names(prepared) <- score_cols
  points[[tag]] <- vapply(prepared, function(p) weighted_auc_prepared(p, rep(1, bc)), numeric(1))
  mat <- matrix(NA_real_, nrow = replicates, ncol = length(score_cols), dimnames = list(NULL, score_cols))
  for (r in seq_len(replicates)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
  }
  stopifnot(!anyNA(mat))
  draws[[tag]] <- mat
  cat(tag, ": bootstrap done,", length(score_cols), "columns,",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
}

## ---------------------------------------------------------------- 4. gate E
stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
gate_rows <- list()
for (st in c("Samsung", "Ilsan")) for (pn in c("LFT", "TFT")) for (cf in c("conventional", "ratio_augmented")) {
  tag <- paste(st, pn, sep = "_")
  ref <- stored[detector == "fnn" & site == st & panel == pn & configuration == cf][order(replicate)]
  stopifnot(nrow(ref) == replicates, identical(ref$replicate, seq_len(replicates)))
  lc <- paste0("LOCKED_", cf)
  lk <- locked_chk[site == st & panel == pn & configuration == cf]
  gate_rows[[paste(tag, cf)]] <- data.table(
    gate = if (cf == "conventional") "E" else "E_added_ratio_augmented", site = st, panel = pn,
    configuration = cf, replicates = nrow(ref),
    max_abs_diff_draw_auroc = max(abs(draws[[tag]][, lc] - ref$auroc)),
    abs_diff_point_auroc_vs_test_metrics = abs(points[[tag]][[lc]] - lk$locked_auroc),
    abs_diff_threshold_vs_test_metrics = abs(lk$my_threshold - lk$locked_threshold),
    abs_diff_sensitivity_vs_test_metrics = abs(lk$my_sensitivity - lk$locked_sensitivity),
    abs_diff_specificity_vs_test_metrics = abs(lk$my_specificity - lk$locked_specificity),
    stored_threshold_identical = lk$stored_threshold_identical)
}
gate <- rbindlist(gate_rows)
gate[, passed := max_abs_diff_draw_auroc <= 1e-10 & abs_diff_point_auroc_vs_test_metrics <= 1e-10 &
                 abs_diff_threshold_vs_test_metrics <= 1e-12 & abs_diff_sensitivity_vs_test_metrics <= 1e-12 &
                 abs_diff_specificity_vs_test_metrics <= 1e-12 & stored_threshold_identical]
fwrite(gate, file.path(AW, "logs", "03_gateE_check.csv"))
print(as.data.frame(gate[, .(gate, site, panel, configuration, max_abs_diff_draw_auroc,
                             abs_diff_point_auroc_vs_test_metrics, passed)]), row.names = FALSE)
if (!all(gate$passed)) stop("Gate E FAILED: regenerated draws / locked metrics not reproduced. No results written.")
cat("Gate E passed: regenerated draws reproduce the stored per-draw fnn AUROC (LFT, TFT).\n")
cat("All", nrow(metrics), "variant thresholds are bit-identical to the trainer-stored thresholds.\n")

## ---------------------------------------------------------------- 5. AUROC table
metrics[, `:=`(auroc = NA_real_, auroc_ci_lower = NA_real_, auroc_ci_upper = NA_real_)]
for (i in seq_len(nrow(metrics))) {
  tag <- paste(metrics$site[i], metrics$panel[i], sep = "_"); cn <- metrics$col[i]
  q <- ci6(draws[[tag]][, cn])
  set(metrics, i, c("auroc", "auroc_ci_lower", "auroc_ci_upper"), list(points[[tag]][[cn]], q[1], q[2]))
}
var_order <- c(paste0("V", 0:7), sprintf("V8_k%02d", 1:20), "V9", "V10")
metrics[, vord := match(variant, var_order)]
setorder(metrics, panel, site, seed, vord)
auroc_out <- metrics[, .(variant, site, panel, seed, auroc, threshold, sensitivity, specificity,
                         auroc_ci_lower, auroc_ci_upper, configuration, source_root, n_test_records,
                         n_validation_controls, validation_specificity)]
fwrite(auroc_out, file.path(RES, "repsel_nn_auroc.csv"))

## ---------------------------------------------------------------- 6. contrasts
family_of <- c("V1-V0" = "primary", "V2-V0" = "representation", "V4-V0" = "representation",
               "V3-V2" = "ratios_beyond_log", "V5-V4" = "ratios_beyond_log", "V9-V0" = "ratio_only",
               "V6-V1" = "dimensions", "V7-V1" = "dimensions", "V10-V1" = "selection")
contrast_row <- function(st, pn, seed, a, b, name, family) {
  tag <- paste(st, pn, sep = "_")
  ca <- paste0(a, "|", seed); cb <- paste0(b, "|", seed)
  pa <- points[[tag]][[ca]]; pb <- points[[tag]][[cb]]
  q <- ci6(draws[[tag]][, ca] - draws[[tag]][, cb])
  data.table(contrast = name, site = st, panel = pn, seed = seed, delta = pa - pb,
             ci_lower = q[1], ci_upper = q[2], family = family, auroc_minuend = pa, auroc_subtrahend = pb)
}
pre_lft <- c("V1-V0", "V2-V0", "V4-V0", "V3-V2", "V5-V4", "V9-V0", "V6-V1", "V7-V1", "V10-V1")
pre_tft <- c("V1-V0", "V2-V0", "V4-V0", "V3-V2", "V5-V4", "V9-V0")
pre_seed <- c("V1-V0", "V2-V0", "V4-V0", "V3-V2", "V5-V4", "V9-V0", "V10-V1")
rand_vars <- sprintf("V8_k%02d", 1:20)
crows <- list()
for (st in c("Samsung", "Ilsan")) {
  for (cn in pre_lft) { ab <- strsplit(cn, "-", fixed = TRUE)[[1]]
    crows[[length(crows) + 1L]] <- contrast_row(st, "LFT", LOCKED_SEED, ab[1], ab[2], cn, family_of[[cn]]) }
  for (k in rand_vars) {
    crows[[length(crows) + 1L]] <- contrast_row(st, "LFT", LOCKED_SEED, "V1", k, paste0("V1-", k), "selection_random")
    crows[[length(crows) + 1L]] <- contrast_row(st, "LFT", LOCKED_SEED, k, "V0", paste0(k, "-V0"), "random_gain")
  }
  ## V1 minus the median random set (per draw: median over the 20 random-set AUROCs)
  tag <- paste(st, "LFT", sep = "_"); rc <- paste0(rand_vars, "|", LOCKED_SEED); v1c <- paste0("V1|", LOCKED_SEED)
  med_draw <- apply(draws[[tag]][, rc, drop = FALSE], 1L, median)
  med_pt <- median(points[[tag]][rc])
  q <- ci6(draws[[tag]][, v1c] - med_draw)
  crows[[length(crows) + 1L]] <- data.table(contrast = "V1-V8_median", site = st, panel = "LFT", seed = LOCKED_SEED,
    delta = points[[tag]][[v1c]] - med_pt, ci_lower = q[1], ci_upper = q[2], family = "selection",
    auroc_minuend = points[[tag]][[v1c]], auroc_subtrahend = med_pt)
  for (cn in pre_tft) { ab <- strsplit(cn, "-", fixed = TRUE)[[1]]
    crows[[length(crows) + 1L]] <- contrast_row(st, "TFT", LOCKED_SEED, ab[1], ab[2], cn, family_of[[cn]]) }
  for (s in ALT_SEEDS) for (cn in pre_seed) { ab <- strsplit(cn, "-", fixed = TRUE)[[1]]
    crows[[length(crows) + 1L]] <- contrast_row(st, "LFT", s, ab[1], ab[2], cn, family_of[[cn]]) }
}
contr <- rbindlist(crows)
setorder(contr, panel, site, seed)
fwrite(contr, file.path(RES, "repsel_nn_contrasts.csv"))

## ---------------------------------------------------------------- 7. random sets (V8)
rsets <- fread(file.path(RES, "repsel_lft_random_sets.csv"))[used_for_nn == TRUE]
stopifnot(nrow(rsets) == 40L)
rrows <- list(); rsum <- list()
for (st in c("Samsung", "Ilsan")) {
  tag <- paste(st, "LFT", sep = "_"); p <- points[[tag]]
  v0 <- p[[paste0("V0|", LOCKED_SEED)]]; v1 <- p[[paste0("V1|", LOCKED_SEED)]]
  ra <- p[paste0(rand_vars, "|", LOCKED_SEED)]
  rr <- data.table(site = st, k = 1:20, auroc = unname(ra), gain_over_v0 = unname(ra) - v0)
  rr <- merge(rr, rsets[site == st, .(site, k, n_overlap_icc10, mean_icc, ranks)], by = c("site", "k"))
  setorder(rr, k); rrows[[st]] <- rr
  vm <- contr[site == st & contrast == "V1-V8_median"]
  rsum[[st]] <- data.table(site = st, panel = "LFT", seed = LOCKED_SEED, v0_auroc = v0, v1_auroc = v1,
    v1_gain_over_v0 = v1 - v0, n_random = length(ra),
    v1_rank_among_random = 1L + sum(ra > v1), n_random_above_v1 = sum(ra > v1),
    n_random_tied_v1 = sum(ra == v1), frac_random_below_v1 = mean(ra < v1),
    random_auroc_median = median(ra), random_auroc_min = min(ra), random_auroc_max = max(ra),
    random_gain_median = median(ra - v0), random_gain_min = min(ra - v0), random_gain_max = max(ra - v0),
    v1_minus_median_random = vm$delta, v1_minus_median_random_ci_lower = vm$ci_lower,
    v1_minus_median_random_ci_upper = vm$ci_upper,
    n_random_v1_minus_k_ci_above_0 = contr[site == st & family == "selection_random" & ci_lower > 0, .N],
    n_random_gain_ci_above_0 = contr[site == st & family == "random_gain" & ci_lower > 0, .N])
}
fwrite(rbindlist(rrows), file.path(RES, "repsel_nn_random_sets.csv"))
rand_summary <- rbindlist(rsum)
fwrite(rand_summary, file.path(RES, "repsel_nn_random_sets_summary.csv"))

## ---------------------------------------------------------------- 8. seed summary (LFT)
all_seeds <- c(LOCKED_SEED, ALT_SEEDS)
sc <- contr[panel == "LFT" & contrast %in% pre_seed & seed %in% all_seeds]
seed_c <- sc[, .(quantity_type = "contrast", n_seeds = .N, mean = mean(delta), sd = sd(delta),
                 min = min(delta), max = max(delta), n_positive = sum(delta > 0),
                 n_ci_above_0 = sum(ci_lower > 0), n_ci_below_0 = sum(ci_upper < 0),
                 value_locked_seed = delta[seed == LOCKED_SEED]), by = .(quantity = contrast, site, panel)]
sa <- metrics[panel == "LFT" & variant %in% seed_vars & seed %in% all_seeds]
seed_a <- sa[, .(quantity_type = "auroc", n_seeds = .N, mean = mean(auroc), sd = sd(auroc),
                 min = min(auroc), max = max(auroc), n_positive = NA_integer_,
                 n_ci_above_0 = NA_integer_, n_ci_below_0 = NA_integer_,
                 value_locked_seed = auroc[seed == LOCKED_SEED]), by = .(quantity = variant, site, panel)]
stopifnot(all(seed_c$n_seeds == 6L), all(seed_a$n_seeds == 6L))
seed_sum <- rbind(seed_c, seed_a)
setcolorder(seed_sum, c("quantity_type", "quantity", "site", "panel", "n_seeds"))
seed_sum[, qord := match(quantity, c(pre_seed, seed_vars))]
setorder(seed_sum, site, quantity_type, qord); seed_sum[, qord := NULL]
fwrite(seed_sum, file.path(RES, "repsel_nn_seed_summary.csv"))
## per-seed AUROC wide (for the report)
seed_wide <- dcast(sa, site + seed ~ variant, value.var = "auroc")

## ---------------------------------------------------------------- 9. checks + draws archive
fwrite(env_chk, file.path(RES, "repsel_nn_environment_check.csv"))
saveRDS(list(draws = draws, points = points, gate = gate), file.path(RES, "repsel_nn_bootstrap_draws.rds"))

## ---------------------------------------------------------------- 10. console report
f4 <- function(x) sprintf("%.4f", x); fs <- function(x) sprintf("%+.4f", x)
cat("\n=== Environment check (this-environment locked-seed retrain vs locked predictions) ===\n")
print(as.data.frame(env_chk[, .(site, panel, configuration, env_source = basename(env_source), max_abs_score_diff)]), row.names = FALSE)
cat("\n=== Point AUROC, locked seed ===\n")
print(as.data.frame(metrics[seed == LOCKED_SEED & !grepl("^V8_", variant),
  .(panel, site, variant, auroc = f4(auroc), ci = sprintf("[%s, %s]", f4(auroc_ci_lower), f4(auroc_ci_upper)),
    thr = signif(threshold, 5), sens = f4(sensitivity), spec = f4(specificity))]), row.names = FALSE)
cat("\n=== Pre-specified contrasts, locked seed ===\n")
print(as.data.frame(contr[seed == LOCKED_SEED & !family %in% c("selection_random", "random_gain"),
  .(panel, site, contrast, delta = fs(delta), ci = sprintf("[%s, %s]", fs(ci_lower), fs(ci_upper)))]), row.names = FALSE)
cat("\n=== V8 random sets (NN, locked seed) ===\n")
print(as.data.frame(rbindlist(rrows)[, .(site, k, auroc = f4(auroc), gain = fs(gain_over_v0), n_overlap_icc10)]), row.names = FALSE)
print(as.data.frame(rand_summary), row.names = FALSE)
cat("\n=== Seed replicate AUROC (LFT) ===\n")
print(as.data.frame(seed_wide), row.names = FALSE)
cat("\n=== Seed summary (LFT, 6 seeds) ===\n")
print(as.data.frame(seed_sum[quantity_type == "contrast", .(site, quantity, mean = fs(mean), sd = f4(sd),
  min = fs(min), max = fs(max), n_positive, n_ci_above_0, locked = fs(value_locked_seed))]), row.names = FALSE)
cat("\nEvaluation runtime:", round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), "s\n")
cat("03_eval_repsel_nn.R complete.\n")
