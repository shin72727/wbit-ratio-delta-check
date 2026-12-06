# Representation and selection analyses (REPSEL; Supplemental Tables 10-11), stage 2: RULE-BASED
# DETECTOR.
#
# Scores every pre-specified input variant with the locked training-free rule
# (median/MAD standardisation on authentic TRAINING controls, IQR/1.349 fallback,
# score = max |z|, threshold from authentic VALIDATION controls at specificity >= 0.99),
# evaluates on the test split, regenerates the locked common bootstrap draws exactly
# (band_dose/03_bootstrap_rule.R pattern) and computes the pre-specified contrasts.
#
# Variants: V0, V1, V2, V3, V4, V5, V9 (LFT and TFT); V6, V7, V8 (k = 1..200), V10 (LFT).
# Gates (all must pass before any result file is written):
#   verbatim_functions  rule + AUROC functions identical to band_dose sources
#   rand_sets_regen     results/repsel_lft_random_sets.csv regenerates from seed 20261021
#   D2                  V0 / V1 rule scores == locked rule predictions per record (<= 1e-9)
#   D2_metrics          V0 / V1 threshold, AUROC, sensitivity, specificity == locked test_metrics
#   D3_V7_broad7        V7 rule scores == band_dose rule/lftm_rule_scores.rds broad7 (<= 1e-9)
#   E2                  regenerated per-draw AUROC (V0 = rule conventional, V1 = rule
#                       ratio_augmented) == stored locked bootstrap file, LFT + TFT (<= 1e-10)
#
# Reads the locked workspace and band_dose READ-ONLY; writes only under additional_analyses.
# Outputs
#   results/repsel_rule_auroc.csv        per site/panel/variant: AUROC (+ bootstrap CI), threshold,
#                                      sensitivity, specificity
#   results/repsel_rule_contrasts.csv    pre-specified contrasts with type-6 percentile CIs
#   results/repsel_rule_random_sets.csv  V8: site, k, auroc, gain_over_v0 (+ CI and set info)
#   results/repsel_rule_flags.csv        test records flagged at the validation threshold vs V0
#   results/repsel_rule_gates.csv        gate values
#   results/repsel_rule_bootstrap_draws.rds  per-draw AUROC matrices (audit)

t_start <- Sys.time()
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
LOG <- file.path(OUT, "logs", "02_rule_repsel.log")
dir.create(dirname(LOG), recursive = TRUE, showWarnings = FALSE)
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
elapsed <- function() sprintf("%.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs")))
say("REPSEL rule stage started ", format(t_start))

## ---- copied from band_dose/02_rule_dose.R (same computation as scripts/04_rule_score.R) ----
fit_robust_rule_scales <- function(X, train_controls) {
  X0 <- X[train_controls, , drop = FALSE]
  centres <- apply(X0, 2L, median)
  raw_mad <- vapply(seq_len(ncol(X0)), function(j) {
    median(abs(X0[, j] - centres[j]))
  }, numeric(1))
  mad_scale <- 1.4826 * raw_mad
  iqr_scale <- apply(X0, 2L, IQR, type = 7) / 1.349
  use_iqr <- !is.finite(mad_scale) | mad_scale <= 0
  scales <- mad_scale
  scales[use_iqr] <- iqr_scale[use_iqr]
  if (any(!is.finite(scales) | scales <= 0)) stop("zero/non-finite robust scale")
  list(centres = centres, scales = scales)
}
rule_score <- function(X, sc) {
  Z <- sweep(sweep(X, 2L, sc$centres, "-"), 2L, sc$scales, "/")
  apply(abs(Z), 1L, max)
}
select_validation_threshold <- function(scores, split, label, target_specificity) {
  keep <- split == "validation" & label == 0L
  control_scores <- scores[keep]
  ordered <- sort(control_scores, method = "radix")
  order_index <- max(1L, ceiling(target_specificity * length(ordered)))
  threshold <- ordered[order_index]
  list(threshold = unname(threshold),
       specificity = mean(control_scores <= threshold))
}
## ---- AUROC functions copied from band_dose/auc_functions.R (computation of scripts/06_evaluate.R) ----
prepare_weighted_auc <- function(label, score, block_index) {
  label <- as.integer(label); score <- as.numeric(score)
  block_index <- as.integer(block_index)
  order_index <- order(score, method = "radix")
  ordered_score <- score[order_index]
  new_group <- c(TRUE, if (length(ordered_score) > 1L)
    ordered_score[-1L] != ordered_score[-length(ordered_score)] else logical())
  score_group <- cumsum(new_group)
  ordered_label <- label[order_index]
  ordered_block <- block_index[order_index]
  group_starts <- which(new_group)
  group_start_by_row <- rep.int(group_starts,
                                diff(c(group_starts, length(label) + 1L)))
  group_class_counts <- rowsum(cbind(positive = as.numeric(ordered_label == 1L),
                                     negative = as.numeric(ordered_label == 0L)),
                               score_group, reorder = FALSE)
  mixed_groups <- which(group_class_counts[, "positive"] > 0 &
                          group_class_counts[, "negative"] > 0)
  mixed_group_by_row <- match(score_group, mixed_groups, nomatch = 0L)
  list(ordered_block = ordered_block,
       positive_rows = which(ordered_label == 1L),
       negative_rows = which(ordered_label == 0L),
       group_start_by_row = group_start_by_row,
       mixed_group_by_row = mixed_group_by_row,
       mixed_groups = length(mixed_groups),
       blocks = max(block_index))
}
weighted_auc_prepared <- function(prepared, block_weights) {
  block_weights <- as.numeric(block_weights)
  row_weights <- block_weights[prepared$ordered_block]
  negative_weights <- row_weights
  negative_weights[prepared$positive_rows] <- 0
  negative_before <- cumsum(negative_weights) - negative_weights
  positive_weights <- row_weights[prepared$positive_rows]
  total_positive <- sum(positive_weights)
  total_negative <- sum(row_weights[prepared$negative_rows])
  if (total_positive <= 0 || total_negative <= 0) return(NA_real_)
  numerator <- sum(positive_weights * negative_before[prepared$positive_rows])
  if (prepared$mixed_groups > 0L) {
    positive_mixed_rows <- prepared$positive_rows[
      prepared$mixed_group_by_row[prepared$positive_rows] > 0L]
    negative_mixed_rows <- prepared$negative_rows[
      prepared$mixed_group_by_row[prepared$negative_rows] > 0L]
    weighted_bins <- function(group, weight, groups) {
      summed <- rowsum(weight, group, reorder = FALSE, na.rm = FALSE)
      out <- numeric(groups)
      out[as.integer(rownames(summed))] <- summed[, 1L]
      out
    }
    positive_by_mixed_group <- weighted_bins(
      prepared$mixed_group_by_row[positive_mixed_rows],
      row_weights[positive_mixed_rows], prepared$mixed_groups)
    negative_by_mixed_group <- weighted_bins(
      prepared$mixed_group_by_row[negative_mixed_rows],
      row_weights[negative_mixed_rows], prepared$mixed_groups)
    within_group_strict <- sum(row_weights[positive_mixed_rows] *
      (negative_before[positive_mixed_rows] -
         negative_before[prepared$group_start_by_row[positive_mixed_rows]]))
    numerator <- numerator - within_group_strict +
      0.5 * sum(positive_by_mixed_group * negative_by_mixed_group)
  }
  value <- numerator / (total_positive * total_negative)
  min(1, max(0, value))
}
point_auc <- function(label, score, block_index) {
  p <- prepare_weighted_auc(label, score, block_index)
  weighted_auc_prepared(p, rep(1, p$blocks))
}
## ---- end of copied block ----

## ---- gate bookkeeping: every gate must pass, otherwise stop ----
gate_rows <- list()
write_gates <- function() {
  if (length(gate_rows)) {
    fwrite(rbindlist(gate_rows, fill = TRUE), file.path(OUT, "results", "repsel_rule_gates.csv"))
  }
}
gate <- function(name, site, panel, value, tol, detail = "") {
  passed <- isTRUE(is.finite(value) && value <= tol)
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(
    gate = name, site = site, panel = panel, value = value, tolerance = tol,
    passed = passed, detail = detail)
  say(sprintf("[gate %s] %s %s: value=%.3g tol=%.3g -> %s %s", name, site, panel,
              value, tol, if (passed) "PASS" else "FAIL", detail))
  if (!passed) {
    write_gates()
    stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail)
  }
  invisible(TRUE)
}

## ---- gate: functions are verbatim copies of the band_dose sources ----
fn_names <- c("fit_robust_rule_scales", "rule_score", "select_validation_threshold",
              "prepare_weighted_auc", "weighted_auc_prepared", "point_auc")
load_defs <- function(path, names_wanted) {
  env <- new.env(parent = baseenv())
  ex <- parse(path, keep.source = FALSE, encoding = "UTF-8")
  for (e in ex) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% names_wanted) eval(e, env)
  }
  env
}
ref_rule <- load_defs(file.path(BD, "02_rule_dose.R"), fn_names)
ref_auc <- load_defs(file.path(BD, "auc_functions.R"), fn_names)
same_fn <- function(n, env) {
  exists(n, envir = env, inherits = FALSE) &&
    identical(deparse(get(n, envir = env)), deparse(get(n, envir = globalenv())))
}
n_bad_rule <- sum(!vapply(fn_names, same_fn, logical(1), env = ref_rule))
n_bad_auc <- sum(!vapply(c("prepare_weighted_auc", "weighted_auc_prepared", "point_auc"),
                         same_fn, logical(1), env = ref_auc))
gate("verbatim_functions", "all", "-", n_bad_rule + n_bad_auc, 0,
     "deparsed rule/AUROC functions identical to band_dose/02_rule_dose.R and auc_functions.R")

## ---- locked inputs ----
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
TARGET_SPEC <- as.numeric(cfg$operating_threshold$target_specificity)
REPS <- as.integer(cfg$bootstrap_replicates)
BOOT_SEED <- as.integer(cfg$seeds$bootstrap)
stopifnot(abs(TARGET_SPEC - 0.99) < 1e-12, REPS == 2000L, BOOT_SEED == 20260901L)
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
stored <- fread(file.path(LOCKED, "outputs", "evaluation",
                          "bootstrap_auroc_site_panel.csv"))
locked_metrics <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
rand <- fread(file.path(OUT, "results", "repsel_lft_random_sets.csv"), encoding = "UTF-8")
selection <- fread(file.path(OUT, "results", "repsel_lft_train_auroc_selection.csv"), encoding = "UTF-8")
b7def <- fread(file.path(BD, "lftm_sets_definition.csv"), encoding = "UTF-8")
lftm <- readRDS(file.path(BD, "rule", "lftm_rule_scores.rds"))
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
DEFAULT_RNG <- c("Mersenne-Twister", "Inversion", "Rejection")

## ---- gate: the recorded random sets regenerate from the pre-specified seed ----
stopifnot(identical(RNGkind(), DEFAULT_RNG))
set.seed(20261021L)
regen <- rbindlist(lapply(c("Samsung", "Ilsan"), function(s)
  rbindlist(lapply(seq_len(200L), function(k)
    data.table(site = s, k = k, regen = paste(sample(28, 10), collapse = ";"))))))
chk <- merge(regen, rand[, .(site, k, ranks_draw_order)], by = c("site", "k"), all = TRUE)
gate("rand_sets_regen", "both", "LFT",
     as.numeric(nrow(chk) != 400L) + chk[, sum(is.na(regen) | is.na(ranks_draw_order) |
                                               regen != ranks_draw_order)], 0,
     "set.seed(20261021); 200 x sample(28,10) Samsung then Ilsan == repsel_lft_random_sets.csv")
say(sprintf("Random sets identical to ICC10 (kept and flagged per plan): %d; duplicated within site: %d",
            rand[, sum(identical_to_icc10)], sum(duplicated(rand[, .(site, ranks)]))))

## ---- per site-panel scoring ----
SITES <- c("Samsung", "Ilsan")
PANELS <- c("LFT", "TFT")
variant_label <- function(v, panel) {
  icc <- if (panel == "TFT") "ICC3" else "ICC10"
  switch(v, V0 = "RAW", V1 = paste0("RAW+", icc), V2 = "LOG", V3 = paste0("LOG+", icc),
         V4 = "RAW+LOG", V5 = paste0("RAW+LOG+", icc), V6 = "RAW+ALL28", V7 = "RAW+BROAD7",
         V8 = "RAW+RAND10", V9 = paste0("RATIO-ONLY (", icc, ")"), V10 = "RAW+AUC10")
}
store <- list()
for (site in SITES) for (panel in PANELS) {
  tag <- paste(site, panel, sep = "_")
  S_ <- site; P_ <- panel  # non-column names for data.table subsetting
  say("\n==== ", tag, " ==== (", elapsed(), ")")
  ff <- readRDS(file.path(OUT, "features", paste0(tag, "_repsel_features.rds")))
  F <- ff$dt; a <- ff$analytes; e <- ff$ratio_defs; K <- ff$K_icc
  stopifnot(identical(ff$icc_fids, e$feature_id[seq_len(K)]))
  if (panel == "LFT") stopifnot(K == 10L, nrow(e) == 28L, length(a) == 8L)
  if (panel == "TFT") stopifnot(K == 3L, nrow(e) == 3L, length(a) == 3L)
  conv <- paste0("conv__", a); lnc <- paste0("ln__", a); icc <- paste0("ratio__", ff$icc_fids)
  vdefs <- list(V0 = conv, V1 = c(conv, icc), V2 = lnc, V3 = c(lnc, icc), V4 = c(conv, lnc),
                V5 = c(conv, lnc, icc), V9 = icc)
  vmeta <- data.table(column = names(vdefs), variant = names(vdefs), k = NA_integer_)
  if (panel == "LFT") {
    this_site <- site
    vdefs$V6 <- c(conv, paste0("ratio__", e$feature_id))
    b7 <- b7def[b7def$site == this_site & b7def$set == "broad7"]
    stopifnot(nrow(b7) == 7L, all(b7$feature_id %in% e$feature_id))
    vdefs$V7 <- c(conv, paste0("ratio__", b7$feature_id))
    sel <- selection[selection$site == this_site]
    stopifnot(nrow(sel) == 28L, identical(sel[order(eligible_icc_rank), feature_id], e$feature_id))
    a10 <- sel[in_auc10 == TRUE][order(auc_rank), feature_id]
    stopifnot(length(a10) == 10L)
    vdefs$V10 <- c(conv, paste0("ratio__", a10))
    vmeta <- rbind(vmeta, data.table(column = c("V6", "V7", "V10"),
                                     variant = c("V6", "V7", "V10"), k = NA_integer_))
    for (kk in seq_len(200L)) {
      rr <- rand[rand$site == this_site & rand$k == kk]
      stopifnot(nrow(rr) == 1L)
      rk <- as.integer(strsplit(rr$ranks, ";", fixed = TRUE)[[1L]])
      fids <- strsplit(rr$feature_ids, ";", fixed = TRUE)[[1L]]
      stopifnot(length(rk) == 10L, identical(fids, e$feature_id[rk]))
      cn <- sprintf("V8_k%03d", kk)
      vdefs[[cn]] <- c(conv, paste0("ratio__", fids))
      vmeta <- rbind(vmeta, data.table(column = cn, variant = "V8", k = kk))
    }
  }
  miss <- setdiff(unique(unlist(vdefs)), names(F))
  if (length(miss)) stop(tag, ": feature matrix lacks ", paste(miss, collapse = ","))
  stopifnot(identical(vmeta$column, names(vdefs)))
  vmeta[, `:=`(n_inputs = vapply(vdefs, length, integer(1)),
               inputs = vapply(vdefs, paste, character(1), collapse = ";"))]
  stopifnot(all(vmeta$n_inputs == vapply(vdefs, function(x) length(unique(x)), integer(1))))

  lab_all <- as.integer(F$label)
  tc <- F$split == "train" & lab_all == 0L
  ti <- which(F$split == "test")
  pid <- F$pair_id[ti]
  pair_index <- cumsum(c(TRUE, pid[-1L] != pid[-length(pid)]))
  bc <- test_blocks[test_blocks$site == S_ & test_blocks$panel == P_, test_pair_blocks]
  stopifnot(length(bc) == 1L, max(pair_index) == bc, uniqueN(pid) == bc,
            all(tabulate(pair_index, nbins = bc) == 4L))
  lab_t <- lab_all[ti]
  nt <- F$split != "train"

  S_test <- matrix(NA_real_, nrow = length(ti), ncol = length(vdefs),
                   dimnames = list(NULL, names(vdefs)))
  S_nontrain <- list()
  thr <- val_spec <- auc <- sens <- spec <- setNames(numeric(length(vdefs)), names(vdefs))
  for (v in names(vdefs)) {
    cols <- vdefs[[v]]
    X <- as.matrix(F[, ..cols]); storage.mode(X) <- "double"
    if (any(!is.finite(X))) stop(tag, " ", v, ": non-finite inputs")
    s <- rule_score(X, fit_robust_rule_scales(X, tc))
    if (any(!is.finite(s))) stop(tag, " ", v, ": non-finite rule scores")
    cal <- select_validation_threshold(s, F$split, lab_all, TARGET_SPEC)
    if (!is.finite(cal$threshold) || cal$specificity + .Machine$double.eps^0.5 < TARGET_SPEC) {
      stop(tag, " ", v, ": validation threshold failed the specificity target")
    }
    st <- s[ti]
    S_test[, v] <- st
    if (v %in% c("V0", "V1", "V7")) S_nontrain[[v]] <- s[nt]
    thr[v] <- cal$threshold; val_spec[v] <- cal$specificity
    auc[v] <- point_auc(lab_t, st, pair_index)
    sens[v] <- mean(st[lab_t == 1L] > cal$threshold)
    spec[v] <- mean(st[lab_t == 0L] <= cal$threshold)
  }
  say(sprintf("%s: %d variants scored (%s)", tag, length(vdefs), elapsed()))

  ## Gate D2: V0 / V1 scores reproduce the locked rule predictions per record
  for (cf in c("conventional", "ratio_augmented")) {
    v <- if (cf == "conventional") "V0" else "V1"
    pp <- npath(LOCKED, "outputs", "predictions", "rule",
                paste0(tag, "_", cf, "_predictions.parquet"))
    locked_rule <- as.data.table(dbGetQuery(con, paste0(
      "SELECT record_id, score FROM read_parquet(", sqlq(pp), ")")))
    m <- merge(data.table(record_id = F$record_id[nt], my = S_nontrain[[v]]),
               locked_rule, by = "record_id")
    if (nrow(m) != nrow(locked_rule) || nrow(m) != sum(nt)) {
      stop(tag, " ", cf, ": rule prediction join mismatch")
    }
    gate("D2", site, panel, m[, max(abs(my - score))], 1e-9,
         sprintf("%s vs locked rule %s scores, per record (%d validation+test rows)",
                 v, cf, nrow(m)))
    lm <- locked_metrics[locked_metrics$site == S_ & locked_metrics$panel == P_ &
                           detector == "rule" & configuration == cf]
    stopifnot(nrow(lm) == 1L)
    gate("D2_metrics", site, panel,
         max(abs(lm$threshold - thr[v]), abs(lm$auroc - auc[v]),
             abs(lm$sensitivity - sens[v]), abs(lm$specificity - spec[v])), 1e-9,
         sprintf("%s threshold/AUROC/sensitivity/specificity vs locked test_metrics (%s)", v, cf))
  }
  ## Gate D3: V7 broad7 reproduces band_dose lftm_rule_scores.rds broad7
  if (panel == "LFT") {
    lr <- lftm[[tag]]
    m7 <- merge(data.table(record_id = F$record_id[nt], my = S_nontrain[["V7"]]),
                lr[, .(record_id, broad7)], by = "record_id")
    if (nrow(m7) != nrow(lr) || nrow(m7) != sum(nt)) stop(tag, ": broad7 join mismatch")
    gate("D3_V7_broad7", site, panel, m7[, max(abs(my - broad7))], 1e-9,
         sprintf("V7 vs band_dose rule/lftm_rule_scores.rds broad7 (%d rows)", nrow(m7)))
  }

  vmeta[, `:=`(site = site, panel = panel, auroc = unname(auc[column]),
               threshold = unname(thr[column]), validation_specificity = unname(val_spec[column]),
               sensitivity = unname(sens[column]), specificity = unname(spec[column]),
               test_records = length(ti), test_pair_blocks = bc)]
  store[[tag]] <- list(vmeta = vmeta, S = S_test, lab = lab_t, pair_index = pair_index,
                       bc = bc, record_id = F$record_id[ti], thr = thr)
  rm(F, ff, S_nontrain); gc(verbose = FALSE)
}

## ---- regenerate the locked common draws exactly (all six strata consumed in order) ----
say("\n==== bootstrap (", elapsed(), ") ====")
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"), unique = TRUE)
setorder(jobs, site, panel)
jobs_locked <- CJ(site = names(cfg$sites), panel = names(cfg$panels), unique = TRUE)
setorder(jobs_locked, site, panel)
stopifnot(identical(jobs$site, jobs_locked$site), identical(jobs$panel, jobs_locked$panel))
stopifnot(identical(RNGkind(), DEFAULT_RNG))
set.seed(BOOT_SEED)
draws <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]; tag <- paste(st, pn, sep = "_")
  bc <- test_blocks[test_blocks$site == st & test_blocks$panel == pn, test_pair_blocks]
  stopifnot(length(bc) == 1L)
  if (is.null(store[[tag]])) {
    # consume the RNG exactly as the locked evaluator did, compute nothing
    for (r in seq_len(REPS)) invisible(sample.int(bc, bc, replace = TRUE))
    say(tag, ": RNG consumed (", REPS, " x sample.int(", bc, ")) (", elapsed(), ")")
    next
  }
  so <- store[[tag]]
  stopifnot(so$bc == bc)
  cols <- colnames(so$S)
  prepared <- lapply(cols, function(cn) prepare_weighted_auc(so$lab, so$S[, cn], so$pair_index))
  mat <- matrix(NA_real_, nrow = REPS, ncol = length(cols), dimnames = list(NULL, cols))
  for (r in seq_len(REPS)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
    if (r %% 250L == 0L) say(sprintf("%s: replicate %d/%d (%s)", tag, r, REPS, elapsed()))
  }
  if (any(!is.finite(mat))) stop(tag, ": non-finite bootstrap AUROC")
  draws[[tag]] <- mat
  rm(prepared); gc(verbose = FALSE)
}

## Gate E2: regenerated V0/V1 draws == stored locked rule conventional/ratio_augmented
for (tag in names(draws)) {
  st <- sub("_.*$", "", tag); pn <- sub("^.*_", "", tag)
  for (cf in c("conventional", "ratio_augmented")) {
    v <- if (cf == "conventional") "V0" else "V1"
    ref <- stored[stored$site == st & stored$panel == pn & detector == "rule" &
                    configuration == cf][order(replicate)]
    stopifnot(nrow(ref) == REPS, identical(ref$replicate, seq_len(REPS)))
    gate("E2", st, pn, max(abs(draws[[tag]][, v] - ref$auroc)), 1e-10,
         sprintf("regenerated per-draw AUROC %s vs stored locked rule %s (%d draws)", v, cf, REPS))
  }
}
saveRDS(draws, file.path(OUT, "results", "repsel_rule_bootstrap_draws.rds"))
write_gates()
say("All gates passed (", elapsed(), "). Producing results.")

## ---- results ----
ci6 <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, type = 6)
auroc_rows <- list(); contrast_rows <- list(); rand_rows <- list(); flag_rows <- list()
for (tag in names(store)) {
  so <- store[[tag]]; vm <- copy(so$vmeta); mat <- draws[[tag]]
  st <- vm$site[1]; pn <- vm$panel[1]
  au <- setNames(vm$auroc, vm$column)
  ## per-variant AUROC with bootstrap CI
  vm[, `:=`(auroc_boot_mean = colMeans(mat[, column, drop = FALSE]),
            auroc_ci_lower = vapply(column, function(cn) ci6(mat[, cn])[1], numeric(1)),
            auroc_ci_upper = vapply(column, function(cn) ci6(mat[, cn])[2], numeric(1)),
            label = vapply(variant, variant_label, character(1), panel = pn))]
  auroc_rows[[tag]] <- vm[, .(site, panel, variant, k, label, n_inputs, auroc, auroc_boot_mean,
                              auroc_ci_lower, auroc_ci_upper, threshold, validation_specificity,
                              sensitivity, specificity, test_records, test_pair_blocks, inputs)]

  ## pairwise pre-specified contrasts
  pairs <- list(c("Primary", "V1", "V0"), c("Representation", "V2", "V0"),
                c("Representation", "V4", "V0"), c("Ratios beyond log", "V3", "V2"),
                c("Ratios beyond log", "V5", "V4"))
  if (pn == "LFT") pairs <- c(pairs, list(c("Selection", "V10", "V1"),
                                          c("Dimensions", "V6", "V1"), c("Dimensions", "V7", "V1")))
  pairs <- c(pairs, list(c("Ratio-only", "V9", "V0")))
  for (p in pairs) {
    d <- mat[, p[2]] - mat[, p[3]]; q <- ci6(d)
    contrast_rows[[length(contrast_rows) + 1L]] <- data.table(
      site = st, panel = pn, family = p[1], contrast = paste0(p[2], "-", p[3]),
      statistic = "delta_auroc", estimate = au[[p[2]]] - au[[p[3]]],
      ci_lower = q[1], ci_upper = q[2], boot_mean = mean(d), n_draws = length(d),
      auroc_minuend = au[[p[2]]], auroc_subtrahend = au[[p[3]]],
      note = paste0(variant_label(p[2], pn), " minus ", variant_label(p[3], pn)))
  }

  ## flags at the validation threshold vs V0
  f0 <- so$S[, "V0"] > so$thr[["V0"]]
  for (cn in vm$column) {
    fv <- so$S[, cn] > so$thr[[cn]]
    gained <- fv & !f0; lost <- !fv & f0
    flag_rows[[length(flag_rows) + 1L]] <- data.table(
      site = st, panel = pn, variant = vm[column == cn, variant], k = vm[column == cn, k],
      threshold = so$thr[[cn]], threshold_v0 = so$thr[["V0"]],
      n_flagged = sum(fv), n_flagged_v0 = sum(f0),
      n_flagged_simulated = sum(fv & so$lab == 1L), n_flagged_authentic = sum(fv & so$lab == 0L),
      n_gained = sum(gained), n_lost = sum(lost),
      n_gained_simulated = sum(gained & so$lab == 1L), n_gained_authentic = sum(gained & so$lab == 0L),
      n_lost_simulated = sum(lost & so$lab == 1L), n_lost_authentic = sum(lost & so$lab == 0L),
      differs_from_v0 = any(gained | lost))
  }

  ## V8 random sets (LFT)
  if (pn == "LFT") {
    rc <- vm[variant == "V8", column]; stopifnot(length(rc) == 200L)
    ra <- au[rc]; gain <- ra - au[["V0"]]
    gd <- mat[, rc, drop = FALSE] - mat[, "V0"]
    rinfo <- rand[rand$site == st][order(k)]
    stopifnot(identical(rinfo$k, seq_len(200L)))
    rand_rows[[tag]] <- data.table(
      site = st, k = seq_len(200L), auroc = unname(ra), gain_over_v0 = unname(gain),
      gain_ci_lower = apply(gd, 2L, function(x) ci6(x)[1]),
      gain_ci_upper = apply(gd, 2L, function(x) ci6(x)[2]),
      v1_minus_set = au[["V1"]] - unname(ra),
      sensitivity = vm[variant == "V8", sensitivity], specificity = vm[variant == "V8", specificity],
      threshold = vm[variant == "V8", threshold],
      n_overlap_icc10 = rinfo$n_overlap_icc10, mean_icc = rinfo$mean_icc,
      used_for_nn = rinfo$used_for_nn, ranks = rinfo$ranks)
    med_draw <- apply(mat[, rc, drop = FALSE], 1L, median)
    d1 <- mat[, "V1"] - med_draw; q1 <- ci6(d1)
    d2 <- med_draw - mat[, "V0"]; q2 <- ci6(d2)
    v1 <- au[["V1"]]
    n_above <- sum(ra > v1); n_below <- sum(ra < v1); n_tie <- sum(ra == v1)
    p90 <- quantile(ra, 0.90, names = FALSE, type = 6)
    gq <- quantile(gain, c(0.05, 0.5, 0.95), names = FALSE, type = 6)
    sel_s <- selection[selection$site == st]
    mk <- function(contrast, statistic, estimate, ci = c(NA_real_, NA_real_), bm = NA_real_,
                   nd = NA_integer_, am = NA_real_, as_ = NA_real_, note = "") data.table(
      site = st, panel = pn, family = "Selection", contrast = contrast, statistic = statistic,
      estimate = estimate, ci_lower = ci[1], ci_upper = ci[2], boot_mean = bm, n_draws = nd,
      auroc_minuend = am, auroc_subtrahend = as_, note = note)
    contrast_rows[[length(contrast_rows) + 1L]] <- rbind(
      mk("V1-median(V8)", "delta_auroc", v1 - median(ra), q1, mean(d1), length(d1), v1, median(ra),
         "V1 minus the median of the 200 random sets; CI over draws of V1 minus the per-draw median"),
      mk("V1 among V8", "n_random_sets_above_V1", n_above, note = "of 200 random sets"),
      mk("V1 among V8", "n_random_sets_below_V1", n_below, note = "of 200 random sets"),
      mk("V1 among V8", "n_random_sets_tied_V1", n_tie, note = "of 200 random sets"),
      mk("V1 among V8", "V1_rank_desc_among_201", 1 + n_above,
         note = "1 = highest AUROC among V1 and the 200 random sets"),
      mk("V1 among V8", "V1_percentile_among_random", 100 * (n_below + 0.5 * n_tie) / 200,
         note = "percent of random sets with lower AUROC (ties count one half)"),
      mk("V1 among V8", "random_auroc_p90", p90, note = "90th percentile of random-set AUROC (type 6)"),
      mk("V1 among V8", "V1_above_random_p90", as.numeric(v1 > p90), note = "1 = yes"),
      mk("V8 gain over V0", "gain_median", gq[2], q2, mean(d2), length(d2), median(ra), au[["V0"]],
         "median over sets of AUROC(V8_k) - AUROC(V0); CI over draws of per-draw median minus V0"),
      mk("V8 gain over V0", "gain_p05", gq[1], note = "5th percentile over the 200 sets (type 6)"),
      mk("V8 gain over V0", "gain_p95", gq[3], note = "95th percentile over the 200 sets (type 6)"),
      mk("V8 gain over V0", "gain_min", min(gain), note = "minimum over the 200 sets"),
      mk("V8 gain over V0", "gain_max", max(gain), note = "maximum over the 200 sets"),
      mk("V8 gain over V0", "n_sets_gain_ci_above_0", sum(rand_rows[[tag]]$gain_ci_lower > 0),
         note = "random sets whose own V8_k - V0 CI lies above 0"),
      mk("ICC10 vs AUC10 lists", "n_shared_ratios", sum(sel_s$in_icc10 & sel_s$in_auc10),
         note = "training-split AUROC selection (results/repsel_lft_train_auroc_selection.csv)"),
      mk("ICC10 vs AUC10 lists", "spearman_icc_vs_train_auroc",
         cor(sel_s$icc, sel_s$train_auroc, method = "spearman"), note = "over the 28 eligible ratios"))
  }
}
auroc_out <- rbindlist(auroc_rows)
contr_out <- rbindlist(contrast_rows)
contr_out[, ci_excludes_zero := !is.na(ci_lower) & !is.na(ci_upper) & (ci_lower > 0 | ci_upper < 0)]
rand_out <- rbindlist(rand_rows)
flag_out <- rbindlist(flag_rows)
fwrite(auroc_out, file.path(OUT, "results", "repsel_rule_auroc.csv"))
fwrite(contr_out, file.path(OUT, "results", "repsel_rule_contrasts.csv"))
fwrite(rand_out, file.path(OUT, "results", "repsel_rule_random_sets.csv"))
fwrite(flag_out, file.path(OUT, "results", "repsel_rule_flags.csv"))

## ---- console summary ----
op <- options(width = 200)
say("\nAUROC (non-random variants):")
x <- auroc_out[variant != "V8", .(site, panel, variant, label, n_inputs,
                                  auroc = sprintf("%.4f", auroc),
                                  ci = sprintf("[%.4f, %.4f]", auroc_ci_lower, auroc_ci_upper),
                                  thr = sprintf("%.3f", threshold),
                                  sens = sprintf("%.4f", sensitivity),
                                  spec = sprintf("%.4f", specificity))]
say(paste(capture.output(print(as.data.frame(x), row.names = FALSE)), collapse = "\n"))
say("\nContrasts:")
y <- contr_out[, .(site, panel, contrast, statistic,
                   est = sprintf("%+.4f", estimate),
                   ci = ifelse(is.na(ci_lower), "", sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper)))]
say(paste(capture.output(print(as.data.frame(y), row.names = FALSE)), collapse = "\n"))
say("\nFlags vs V0 (non-random variants):")
z <- flag_out[variant != "V8", .(site, panel, variant, threshold = sprintf("%.3f", threshold),
                                 n_flagged, n_flagged_v0, n_gained, n_lost, differs_from_v0)]
say(paste(capture.output(print(as.data.frame(z), row.names = FALSE)), collapse = "\n"))
say("\nV8 random sets differing from V0 in flagged set: ",
    paste(flag_out[variant == "V8", .(n = sum(differs_from_v0)), by = site][, paste0(site, " ", n, "/200")],
          collapse = "; "))
options(op)
say("\nREPSEL rule stage complete in ", elapsed(), ".")
