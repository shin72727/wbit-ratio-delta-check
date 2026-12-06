# Rule-based check without raw differences (Supplemental Table 12): RULE-BASED DETECTOR, LFT, both
# hospitals.
#
# Added, with its criterion, after the results of Supplemental Tables 10 and 11 were seen.
#   (i) RATIO-ONLY with random sets: the 200 random 10-ratio sets of V8 without analyte deltas
#      (V9R_k), compared with V9 (ICC top-10 ratios only).
#   (ii) LOG + random sets: the 8 log analyte deltas plus random set k (V3R_k), compared with V3.
#   (iii) reference inputs: RATIO-ONLY with the AUC10 set (V9A) and with all 28 ratios (V9F).
# Rule definition, scaling (authentic training controls) and threshold rule (authentic
# validation controls, specificity >= 0.99) unchanged (scripts/rule_functions.R).
# Uncertainty: the locked common bootstrap draws (seed 20260901, 2,000 resamples of patient
# pairs, all six strata consumed in the locked order), regenerated exactly as in
# scripts/02_rule_repsel.R. Thresholds stay fixed at the validation value; per draw the
# pair-block weights (tabulate) are applied to the test records:
#   weighted AUROC  = locked weighted_auc_prepared()
#   weighted sens.  = sum(w * flag * y) / sum(w * y)
#
# Also writes the reproducible table of the EXPLORATORY span analysis (computed after the results
# of Supplemental Tables 10 and 11 were seen): number of linearly independent log contrasts
# spanned by each ratio set vs neural-network and rule AUROC.
#
# Gates (all must pass before any result file is written):
#   verbatim_functions  sourced rule/AUROC functions identical to the band_dose sources
#   rand_sets_regen     results/repsel_lft_random_sets.csv regenerates from seed 20261021
#   mean_icc            recorded mean ICC of each random set == mean of the training ICCs
#   span_consistency    rank of the contrast matrix == n_analytes - n_connected_components
#   inputs_consistency  NN / rule random-set files agree with the set definitions and
#                       repsel_nn_auroc.csv (seed 20260822)
#   A_V9_V3             (a) V9 and V3 recomputed here == repsel_rule_auroc.csv
#                       AUROC, threshold, sensitivity, specificity (<= 1e-12); V0 likewise
#   B_E2_V0             (b) regenerated per-draw AUROC of V0 == stored locked rule
#                       conventional LFT bootstrap AUROC (<= 1e-10)
#   C_draws_V9_V3       regenerated per-draw AUROC of V9 / V3 == repsel_rule_bootstrap_draws.rds
#   D_weighted_sens     unit weights reproduce the point sensitivity of every input set
#
# Reads the locked workspace, band_dose and the results of scripts 01-03 READ-ONLY;
# writes only under additional_analyses.
# Outputs
#   results/repsel_noraw_rule_sets.csv       per site / family (V9R, V3R) / k
#   results/repsel_noraw_rule_summary.csv    ranks, percentiles, ICC-minus-median-random with
#                                             CIs, reference sets, exploratory Spearman, verdict
#   results/repsel_exploratory_span_nn.csv      exploratory span table (random sets + references)
#   results/repsel_noraw_rule_gates.csv      gate values
#   results/repsel_noraw_rule_bootstrap_draws.rds  per-draw AUROC / sensitivity (audit)

t_start <- Sys.time()
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(data.table); library(jsonlite)
})
LOG <- file.path(OUT, "logs", "04_rule_noraw.log")
dir.create(dirname(LOG), recursive = TRUE, showWarnings = FALSE)
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
elapsed <- function() sprintf("%.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs")))
say("Rule-based check without raw differences started ", format(t_start))

## ---- rule and AUROC functions (band-analysis copies; checked below) ----
source(file.path(OUT, "scripts", "rule_functions.R"), local = FALSE)
source(file.path(OUT, "scripts", "auc_functions.R"), local = FALSE)

## ---- gate bookkeeping (pattern of 02_rule_repsel.R) ----
GATE_FILE <- file.path(OUT, "results", "repsel_noraw_rule_gates.csv")
gate_rows <- list()
write_gates <- function() {
  if (length(gate_rows)) fwrite(rbindlist(gate_rows, fill = TRUE), GATE_FILE)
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

## ---- gate: sourced functions are verbatim copies of the band_dose sources ----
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
n_bad_rule <- sum(!vapply(c("fit_robust_rule_scales", "rule_score", "select_validation_threshold"),
                          same_fn, logical(1), env = ref_rule))
n_bad_auc <- sum(!vapply(c("prepare_weighted_auc", "weighted_auc_prepared", "point_auc"),
                         same_fn, logical(1), env = ref_auc))
gate("verbatim_functions", "all", "-", n_bad_rule + n_bad_auc, 0,
     "sourced rule/AUROC functions identical to band_dose/02_rule_dose.R and auc_functions.R")

## ---- inputs ----
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
TARGET_SPEC <- as.numeric(cfg$operating_threshold$target_specificity)
REPS <- as.integer(cfg$bootstrap_replicates)
BOOT_SEED <- as.integer(cfg$seeds$bootstrap)
stopifnot(abs(TARGET_SPEC - 0.99) < 1e-12, REPS == 2000L, BOOT_SEED == 20260901L)
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
stored <- fread(file.path(LOCKED, "outputs", "evaluation",
                          "bootstrap_auroc_site_panel.csv"))
RES <- file.path(OUT, "results")
rand <- fread(file.path(RES, "repsel_lft_random_sets.csv"), encoding = "UTF-8")
selection <- fread(file.path(RES, "repsel_lft_train_auroc_selection.csv"), encoding = "UTF-8")
prior_auroc <- fread(file.path(RES, "repsel_rule_auroc.csv"), encoding = "UTF-8")
prior_draws <- readRDS(file.path(RES, "repsel_rule_bootstrap_draws.rds"))
rule_rand <- fread(file.path(RES, "repsel_rule_random_sets.csv"), encoding = "UTF-8")
nn_rand <- fread(file.path(RES, "repsel_nn_random_sets.csv"), encoding = "UTF-8")
nn_auc <- fread(file.path(RES, "repsel_nn_auroc.csv"), encoding = "UTF-8")
b7def <- fread(file.path(BD, "lftm_sets_definition.csv"), encoding = "UTF-8")
DEFAULT_RNG <- c("Mersenne-Twister", "Inversion", "Rejection")
SITES <- c("Samsung", "Ilsan")
NN_SEED <- 20260822L

## ---- gate: the recorded random sets regenerate from the pre-specified seed ----
stopifnot(identical(RNGkind(), DEFAULT_RNG))
set.seed(20261021L)
regen <- rbindlist(lapply(SITES, function(s)
  rbindlist(lapply(seq_len(200L), function(k)
    data.table(site = s, k = k, regen = paste(sample(28, 10), collapse = ";"))))))
chk <- merge(regen, rand[, .(site, k, ranks_draw_order)], by = c("site", "k"), all = TRUE)
gate("rand_sets_regen", "both", "LFT",
     as.numeric(nrow(chk) != 400L) + chk[, sum(is.na(regen) | is.na(ranks_draw_order) |
                                               regen != ranks_draw_order)], 0,
     "set.seed(20261021); 200 x sample(28,10) Samsung then Ilsan == repsel_lft_random_sets.csv")
say(sprintf("Random sets identical to ICC10: %d; duplicated within site: %d",
            rand[, sum(identical_to_icc10)], sum(duplicated(rand[, .(site, ranks)]))))

## ---- geometry of a ratio set: analytes covered and independent log contrasts spanned ----
split_fid <- function(fids) do.call(rbind, strsplit(sub("^lr__", "", fids), "__", fixed = TRUE))
set_geometry <- function(fids, analytes) {
  pr <- split_fid(fids)
  i1 <- match(pr[, 1], analytes); i2 <- match(pr[, 2], analytes)
  if (anyNA(i1) || anyNA(i2)) stop("unknown analyte in ratio set")
  M <- matrix(0, nrow(pr), length(analytes))
  M[cbind(seq_len(nrow(pr)), i1)] <- 1
  M[cbind(seq_len(nrow(pr)), i2)] <- -1
  span <- qr(M)$rank
  covered <- sort(unique(c(i1, i2)))
  # connected components of the analyte graph (edges = ratios), union-find
  parent <- seq_along(analytes)
  findr <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  for (r in seq_len(nrow(pr))) {
    a_ <- findr(i1[r]); b_ <- findr(i2[r])
    if (a_ != b_) parent[max(a_, b_)] <- min(a_, b_)
  }
  n_comp <- length(unique(vapply(covered, function(x) as.integer(findr(x)), integer(1))))
  list(n_ratios = length(fids), n_analytes = length(covered), span = span,
       span_graph = length(covered) - n_comp)
}

## ---- per-site scoring (LFT) ----
store <- list(); geo_rows <- list(); span_bad <- 0; icc_bad <- 0
for (site in SITES) {
  this_site <- site
  tag <- paste(site, "LFT", sep = "_")
  say("\n==== ", tag, " ==== (", elapsed(), ")")
  ff <- readRDS(file.path(OUT, "features", paste0(tag, "_repsel_features.rds")))
  F <- ff$dt; a <- ff$analytes; e <- ff$ratio_defs; K <- ff$K_icc
  stopifnot(identical(ff$icc_fids, e$feature_id[seq_len(K)]),
            K == 10L, nrow(e) == 28L, length(a) == 8L)
  conv <- paste0("conv__", a); lnc <- paste0("ln__", a); icc <- paste0("ratio__", ff$icc_fids)
  sel <- selection[selection$site == this_site]
  stopifnot(nrow(sel) == 28L, identical(sel[order(eligible_icc_rank), feature_id], e$feature_id))
  stopifnot(setequal(unique(c(sel$numerator_id, sel$denominator_id)), a))
  icc_of <- setNames(sel$icc, sel$feature_id)
  a10 <- sel[in_auc10 == TRUE][order(auc_rank), feature_id]
  stopifnot(length(a10) == 10L)
  b7 <- b7def[b7def$site == this_site & b7def$set == "broad7", feature_id]
  stopifnot(length(b7) == 7L, all(b7 %in% e$feature_id))
  rr_all <- rand[rand$site == this_site][order(k)]
  stopifnot(identical(rr_all$k, seq_len(200L)))

  vdefs <- list(V0 = conv, V9 = icc, V3 = c(lnc, icc),
                V9A = paste0("ratio__", a10), V9F = paste0("ratio__", e$feature_id))
  vmeta <- data.table(column = names(vdefs), family = names(vdefs), k = NA_integer_)
  rand_fids <- vector("list", 200L)
  for (kk in seq_len(200L)) {
    rr <- rr_all[kk]
    rk <- as.integer(strsplit(rr$ranks, ";", fixed = TRUE)[[1L]])
    fids <- strsplit(rr$feature_ids, ";", fixed = TRUE)[[1L]]
    stopifnot(length(rk) == 10L, identical(fids, e$feature_id[rk]))
    rand_fids[[kk]] <- fids
    icc_bad <- icc_bad + abs(mean(icc_of[fids]) - rr$mean_icc)
    vdefs[[sprintf("V9R_k%03d", kk)]] <- paste0("ratio__", fids)
    vdefs[[sprintf("V3R_k%03d", kk)]] <- c(lnc, paste0("ratio__", fids))
    vmeta <- rbind(vmeta, data.table(column = sprintf(c("V9R_k%03d", "V3R_k%03d"), kk),
                                     family = c("V9R", "V3R"), k = kk))
  }
  miss <- setdiff(unique(unlist(vdefs)), names(F))
  if (length(miss)) stop(tag, ": feature matrix lacks ", paste(miss, collapse = ","))
  stopifnot(identical(vmeta$column, names(vdefs)))
  vmeta[, `:=`(n_inputs = vapply(vdefs, length, integer(1)),
               inputs = vapply(vdefs, paste, character(1), collapse = ";"))]
  stopifnot(all(vmeta$n_inputs == vapply(vdefs, function(x) length(unique(x)), integer(1))))

  ## ratio-set geometry (random sets + reference sets)
  geo_one <- function(set, k, fids) {
    g <- set_geometry(fids, a)
    span_bad <<- span_bad + abs(g$span - g$span_graph)
    data.table(site = site, set = set, k = k, n_ratios = g$n_ratios, n_analytes = g$n_analytes,
               span = g$span, mean_icc = mean(icc_of[fids]), feature_ids = paste(fids, collapse = ";"))
  }
  geo <- rbindlist(c(lapply(seq_len(200L), function(kk) geo_one("RAND10", kk, rand_fids[[kk]])),
                     list(geo_one("ICC10", NA_integer_, ff$icc_fids),
                          geo_one("AUC10", NA_integer_, a10),
                          geo_one("ALL28", NA_integer_, e$feature_id),
                          geo_one("BROAD7", NA_integer_, b7))))
  geo_rows[[site]] <- geo

  ## score every input set with the locked rule
  lab_all <- as.integer(F$label)
  tc <- F$split == "train" & lab_all == 0L
  ti <- which(F$split == "test")
  pid <- F$pair_id[ti]
  pair_index <- cumsum(c(TRUE, pid[-1L] != pid[-length(pid)]))
  bc <- test_blocks[test_blocks$site == this_site & test_blocks$panel == "LFT", test_pair_blocks]
  stopifnot(length(bc) == 1L, max(pair_index) == bc, uniqueN(pid) == bc,
            all(tabulate(pair_index, nbins = bc) == 4L))
  lab_t <- lab_all[ti]
  S_test <- matrix(NA_real_, nrow = length(ti), ncol = length(vdefs),
                   dimnames = list(NULL, names(vdefs)))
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
    thr[v] <- cal$threshold; val_spec[v] <- cal$specificity
    auc[v] <- point_auc(lab_t, st, pair_index)
    sens[v] <- mean(st[lab_t == 1L] > cal$threshold)
    spec[v] <- mean(st[lab_t == 0L] <= cal$threshold)
  }
  say(sprintf("%s: %d input sets scored (%s)", tag, length(vdefs), elapsed()))

  ## Gate (a): V9, V3 (and V0) reproduce repsel_rule_auroc.csv
  for (v in c("V0", "V9", "V3")) {
    pr <- prior_auroc[prior_auroc$site == this_site & prior_auroc$panel == "LFT" &
                        prior_auroc$variant == v]
    stopifnot(nrow(pr) == 1L)
    gate("A_V9_V3", site, "LFT",
         max(abs(pr$auroc - auc[[v]]), abs(pr$threshold - thr[[v]]),
             abs(pr$sensitivity - sens[[v]]), abs(pr$specificity - spec[[v]])), 1e-12,
         sprintf("%s AUROC/threshold/sensitivity/specificity vs repsel_rule_auroc.csv", v))
  }
  vmeta[, `:=`(site = site, panel = "LFT", auroc = unname(auc[column]),
               threshold = unname(thr[column]), validation_specificity = unname(val_spec[column]),
               sensitivity = unname(sens[column]), specificity = unname(spec[column]),
               test_records = length(ti), test_pair_blocks = bc)]
  store[[tag]] <- list(vmeta = vmeta, S = S_test, lab = lab_t, pair_index = pair_index,
                       bc = bc, thr = thr, site = site)
  rm(F, ff); gc(verbose = FALSE)
}
gate("mean_icc", "both", "LFT", icc_bad, 1e-10,
     "sum |recorded mean_icc - mean(training ICC of the 10 ratios)| over 400 random sets")
gate("span_consistency", "both", "LFT", span_bad, 0,
     "rank of the +1/-1 contrast matrix == n_analytes - connected components, every set")

## ---- gate: NN / rule random-set inputs agree with the definitions ----
geo_all <- rbindlist(geo_rows)
gr <- geo_all[set == "RAND10"]
nn_chk <- merge(nn_rand[, .(site, k, nn_auroc = auroc, nn_mean_icc = mean_icc, nn_ranks = ranks)],
                rand[, .(site, k, mean_icc, ranks)], by = c("site", "k"))
nn_v8 <- nn_auc[nn_auc$seed == NN_SEED & grepl("^V8_k", nn_auc$variant)]
nn_v8[, k := as.integer(sub("^V8_k", "", variant))]
nn_chk <- merge(nn_chk, nn_v8[, .(site, k, nn_auroc2 = auroc)], by = c("site", "k"))
rr_chk <- merge(rule_rand[, .(site, k, r_mean_icc = mean_icc, r_ranks = ranks)],
                rand[, .(site, k, mean_icc, ranks)], by = c("site", "k"))
gate("inputs_consistency", "both", "LFT",
     as.numeric(nrow(nn_chk) != 40L) + as.numeric(nrow(rr_chk) != 400L) +
       nn_chk[, sum(nn_ranks != ranks) + sum(abs(nn_mean_icc - mean_icc)) +
                sum(abs(nn_auroc - nn_auroc2))] +
       rr_chk[, sum(r_ranks != ranks) + sum(abs(r_mean_icc - mean_icc))], 1e-10,
     "repsel_nn_random_sets.csv (20/site) and repsel_rule_random_sets.csv (200/site) vs set definitions and repsel_nn_auroc.csv")

## ---- regenerate the locked common draws exactly (all six strata consumed in order) ----
say("\n==== bootstrap (", elapsed(), ") ====")
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"), unique = TRUE)
setorder(jobs, site, panel)
jobs_locked <- CJ(site = names(cfg$sites), panel = names(cfg$panels), unique = TRUE)
setorder(jobs_locked, site, panel)
stopifnot(identical(jobs$site, jobs_locked$site), identical(jobs$panel, jobs_locked$panel))
stopifnot(identical(RNGkind(), DEFAULT_RNG))
set.seed(BOOT_SEED)
draws <- list(); sens_draws <- list(); sens_unit_bad <- list()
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
  ## flagged simulated records per pair block (thresholds fixed at the validation value)
  pos <- so$lab == 1L
  flag_pos <- sweep(so$S[pos, , drop = FALSE], 2L, so$thr[cols], ">") * 1
  rs <- rowsum(flag_pos, so$pair_index[pos], reorder = TRUE)
  Fblk <- matrix(0, nrow = bc, ncol = length(cols), dimnames = list(NULL, cols))
  Fblk[as.integer(rownames(rs)), ] <- rs
  npos_blk <- tabulate(so$pair_index[pos], nbins = bc)
  unit <- as.vector(crossprod(rep(1, bc), Fblk)) / sum(npos_blk)
  sens_unit_bad[[tag]] <- max(abs(unit - so$vmeta$sensitivity))
  mat <- matrix(NA_real_, nrow = REPS, ncol = length(cols), dimnames = list(NULL, cols))
  smat <- matrix(NA_real_, nrow = REPS, ncol = length(cols), dimnames = list(NULL, cols))
  for (r in seq_len(REPS)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
    smat[r, ] <- as.vector(crossprod(w, Fblk)) / sum(w * npos_blk)
    if (r %% 250L == 0L) say(sprintf("%s: replicate %d/%d (%s)", tag, r, REPS, elapsed()))
  }
  if (any(!is.finite(mat)) || any(!is.finite(smat))) stop(tag, ": non-finite bootstrap values")
  draws[[tag]] <- mat; sens_draws[[tag]] <- smat
  rm(prepared); gc(verbose = FALSE)
}

for (tag in names(draws)) {
  st <- sub("_.*$", "", tag); pn <- sub("^.*_", "", tag)
  ## Gate (b): regenerated V0 draws == stored locked rule conventional
  ref <- stored[stored$site == st & stored$panel == pn & detector == "rule" &
                  configuration == "conventional"][order(replicate)]
  stopifnot(nrow(ref) == REPS, identical(ref$replicate, seq_len(REPS)))
  gate("B_E2_V0", st, pn, max(abs(draws[[tag]][, "V0"] - ref$auroc)), 1e-10,
       sprintf("regenerated per-draw AUROC V0 vs stored locked rule conventional (%d draws)", REPS))
  ## Gate C: regenerated V9 / V3 draws == repsel_rule_bootstrap_draws.rds
  pd <- prior_draws[[tag]]
  stopifnot(!is.null(pd), nrow(pd) == REPS)
  gate("C_draws_V9_V3", st, pn,
       max(abs(draws[[tag]][, "V9"] - pd[, "V9"]), abs(draws[[tag]][, "V3"] - pd[, "V3"])), 1e-10,
       "regenerated per-draw AUROC V9 and V3 vs results/repsel_rule_bootstrap_draws.rds")
  ## Gate D: unit weights reproduce the point sensitivity
  gate("D_weighted_sens", st, pn, sens_unit_bad[[tag]], 1e-12,
       "sum(flag*y)/sum(y) with unit pair-block weights == point sensitivity, every input set")
}
saveRDS(list(auroc = draws, sensitivity = sens_draws),
        file.path(RES, "repsel_noraw_rule_bootstrap_draws.rds"))
write_gates()
say("All gates passed (", elapsed(), "). Producing results.")

## ---- results ----
ci6 <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, type = 6)
q6 <- function(x, p) quantile(x, p, names = FALSE, type = 6)
position <- function(x, xr) {
  n_above <- sum(xr > x); n_below <- sum(xr < x); n_tie <- sum(xr == x)
  list(rank = 1 + n_above + 0.5 * n_tie, percentile = 100 * (n_below + 0.5 * n_tie) / length(xr),
       n_above = n_above, n_tie = n_tie, p90 = q6(xr, 0.90), median = median(xr),
       p05 = q6(xr, 0.05), p95 = q6(xr, 0.95))
}
srow <- function(site, comparison, metric, estimate, ci = c(NA_real_, NA_real_), pos = NULL,
                 value = NA_real_, n_sets = NA_integer_, note = "") {
  data.table(site = site, comparison = comparison, metric = metric, estimate = estimate,
             ci_lower = ci[1], ci_upper = ci[2],
             rank = if (is.null(pos)) NA_real_ else pos$rank,
             percentile = if (is.null(pos)) NA_real_ else pos$percentile,
             p90 = if (is.null(pos)) NA_real_ else pos$p90,
             median_random = if (is.null(pos)) NA_real_ else pos$median,
             p05 = if (is.null(pos)) NA_real_ else pos$p05,
             p95 = if (is.null(pos)) NA_real_ else pos$p95,
             value = value,
             n_random_above = if (is.null(pos)) NA_real_ else pos$n_above,
             n_random_tied = if (is.null(pos)) NA_real_ else pos$n_tie,
             above_p90 = if (is.null(pos)) NA else value > pos$p90,
             ci_above_0 = if (all(is.na(ci))) NA else ci[1] > 0,
             n_sets = n_sets, note = note)
}
set_rows <- list(); summ <- list(); verdict_rows <- list()
for (tag in names(store)) {
  so <- store[[tag]]; vm <- so$vmeta; st <- so$site
  A <- draws[[tag]]; Sd <- sens_draws[[tag]]
  val <- function(col, metric) vm[column == col][[metric]]
  geo <- geo_rows[[st]]
  g_r <- geo[set == "RAND10"][order(k)]
  stopifnot(identical(g_r$k, seq_len(200L)))
  rinfo <- rand[rand$site == st][order(k)]

  ## per random set
  for (fam in c("V9R", "V3R")) {
    rc <- vm[family == fam][order(k), column]; stopifnot(length(rc) == 200L)
    x <- vm[match(rc, column)]
    set_rows[[paste(tag, fam)]] <- data.table(
      site = st, family = fam, k = x$k, auroc = x$auroc, threshold = x$threshold,
      sensitivity = x$sensitivity, specificity = x$specificity, mean_icc = g_r$mean_icc,
      span = g_r$span, n_analytes = g_r$n_analytes,
      auroc_ci_lower = apply(A[, rc, drop = FALSE], 2L, function(z) ci6(z)[1]),
      auroc_ci_upper = apply(A[, rc, drop = FALSE], 2L, function(z) ci6(z)[2]),
      validation_specificity = x$validation_specificity,
      n_overlap_icc10 = rinfo$n_overlap_icc10, identical_to_icc10 = rinfo$identical_to_icc10,
      ranks = rinfo$ranks)
  }

  ## ICC set vs random sets (pre-specified)
  for (cmp in list(c("V9", "V9R", "V9 (ICC10 ratio-only) vs V9R (random ratio-only)"),
                   c("V3", "V3R", "V3 (LOG+ICC10) vs V3R (LOG+random)"))) {
    v <- cmp[1]; fam <- cmp[2]
    rc <- vm[family == fam][order(k), column]
    for (metric in c("auroc", "sensitivity", "specificity")) {
      xr <- vm[match(rc, column)][[metric]]; x <- val(v, metric)
      pos <- position(x, xr)
      ci <- c(NA_real_, NA_real_); note <- ""
      if (metric == "auroc") {
        d <- A[, v] - apply(A[, rc, drop = FALSE], 1L, median); ci <- ci6(d)
        note <- "estimate = ICC set minus median of 200 random sets; CI = type-6 percentiles over 2,000 draws of ICC set minus per-draw median"
      } else if (metric == "sensitivity") {
        d <- Sd[, v] - apply(Sd[, rc, drop = FALSE], 1L, median); ci <- ci6(d)
        note <- "test sensitivity at the fixed validation threshold; estimate = ICC set minus median random; CI over draws with pair-block weights"
      } else {
        note <- "test specificity at the fixed validation threshold (descriptive, no CI)"
      }
      summ[[length(summ) + 1L]] <- srow(st, cmp[3], metric, x - pos$median, ci, pos, x, 200L, note)
    }
    ## pre-stated interpretation rule, per site
    sr <- summ[[length(summ) - 1L]]; ar <- summ[[length(summ) - 2L]]
    stopifnot(sr$metric == "sensitivity", ar$metric == "auroc")
    verdict_rows[[length(verdict_rows) + 1L]] <- data.table(
      site = st, comparison = cmp[3], icc_set = v,
      sens_above_p90 = sr$above_p90, sens_ci_above_0 = sr$ci_above_0,
      auroc_above_p90 = ar$above_p90, auroc_ci_above_0 = ar$ci_above_0)
  }

  ## reference sets (iii) and focal sets: own values with bootstrap CIs
  ref_lab <- c(V0 = "V0 (RAW, conventional)", V9 = "V9 (ICC10 ratio-only)", V3 = "V3 (LOG+ICC10)",
               V9A = "V9A (AUC10 ratio-only)", V9F = "V9F (ALL28 ratio-only)")
  rc9 <- vm[family == "V9R"][order(k), column]
  for (v in names(ref_lab)) {
    summ[[length(summ) + 1L]] <- srow(st, ref_lab[[v]], "auroc", val(v, "auroc"), ci6(A[, v]),
                                      value = val(v, "auroc"), note = "test AUROC; CI = type-6 percentiles over 2,000 common draws")
    summ[[length(summ) + 1L]] <- srow(st, ref_lab[[v]], "sensitivity", val(v, "sensitivity"), ci6(Sd[, v]),
                                      value = val(v, "sensitivity"), note = "test sensitivity at the validation threshold; CI with pair-block weights")
    summ[[length(summ) + 1L]] <- srow(st, ref_lab[[v]], "specificity", val(v, "specificity"),
                                      value = val(v, "specificity"), note = "test specificity at the validation threshold")
    summ[[length(summ) + 1L]] <- srow(st, ref_lab[[v]], "threshold", val(v, "threshold"),
                                      value = val(v, "threshold"), note = "validation-derived threshold (specificity >= 0.99)")
  }
  for (v in c("V9A", "V9F")) {
    for (metric in c("auroc", "sensitivity")) {
      M_ <- if (metric == "auroc") A else Sd
      xr <- vm[match(rc9, column)][[metric]]; x <- val(v, metric)
      summ[[length(summ) + 1L]] <- srow(
        st, paste0(ref_lab[[v]], " vs V9R (random ratio-only)"), metric, x - median(xr),
        ci6(M_[, v] - apply(M_[, rc9, drop = FALSE], 1L, median)), position(x, xr), x, 200L,
        "Reference set (descriptive): set minus median random; CI over draws of set minus per-draw median")
      summ[[length(summ) + 1L]] <- srow(
        st, paste0(ref_lab[[v]], " minus V9 (ICC10 ratio-only)"), metric, x - val("V9", metric),
        ci6(M_[, v] - M_[, "V9"]), value = x, note = "Reference set (descriptive): paired difference with type-6 CI")
    }
  }
  for (v in c("V9", "V3")) {
    for (metric in c("auroc", "sensitivity")) {
      M_ <- if (metric == "auroc") A else Sd
      summ[[length(summ) + 1L]] <- srow(
        st, paste0(ref_lab[[v]], " minus V0 (RAW)"), metric, val(v, metric) - val("V0", metric),
        ci6(M_[, v] - M_[, "V0"]), value = val(v, metric),
        note = "paired difference with type-6 CI (context; V9-V0 AUROC is a contrast specified in advance)")
    }
  }
}
sets_out <- rbindlist(set_rows)
fwrite(sets_out, file.path(RES, "repsel_noraw_rule_sets.csv"))

## ---- exploratory span table (not pre-specified) ----
nn_ref <- nn_auc[nn_auc$seed == NN_SEED & nn_auc$panel == "LFT" & nn_auc$variant %in% c("V1", "V10", "V6", "V7")]
rule_ref <- prior_auroc[prior_auroc$panel == "LFT" & prior_auroc$variant %in% c("V1", "V10", "V6", "V7")]
ref_map <- c(ICC10 = "V1", AUC10 = "V10", ALL28 = "V6", BROAD7 = "V7")
ro_map <- c(ICC10 = "V9", AUC10 = "V9A", ALL28 = "V9F")
span_out <- copy(geo_all)
span_out[, `:=`(nn_auroc = NA_real_, rule_auroc = NA_real_, rule_ratio_only_auroc = NA_real_,
                rule_ratio_only_sensitivity = NA_real_, rule_log_ratio_auroc = NA_real_,
                rule_log_ratio_sensitivity = NA_real_)]
for (st in SITES) {
  vm <- store[[paste(st, "LFT", sep = "_")]]$vmeta
  i <- span_out[, which(site == st & set == "RAND10")]
  kk <- span_out$k[i]
  stopifnot(length(i) == 200L, identical(kk, seq_len(200L)))
  nr <- nn_rand[nn_rand$site == st]
  data.table::set(span_out, i = i, j = "nn_auroc", value = nr$auroc[match(kk, nr$k)])
  ru <- rule_rand[rule_rand$site == st]
  data.table::set(span_out, i = i, j = "rule_auroc", value = ru$auroc[match(kk, ru$k)])
  v9r <- vm[family == "V9R"][match(kk, k)]; v3r <- vm[family == "V3R"][match(kk, k)]
  data.table::set(span_out, i = i, j = "rule_ratio_only_auroc", value = v9r$auroc)
  data.table::set(span_out, i = i, j = "rule_ratio_only_sensitivity", value = v9r$sensitivity)
  data.table::set(span_out, i = i, j = "rule_log_ratio_auroc", value = v3r$auroc)
  data.table::set(span_out, i = i, j = "rule_log_ratio_sensitivity", value = v3r$sensitivity)
  for (s_ in names(ref_map)) {
    j <- span_out[, which(site == st & set == s_)]; stopifnot(length(j) == 1L)
    a_nn <- nn_ref[nn_ref$site == st & nn_ref$variant == ref_map[[s_]], auroc]
    a_ru <- rule_ref[rule_ref$site == st & rule_ref$variant == ref_map[[s_]], auroc]
    stopifnot(length(a_nn) == 1L, length(a_ru) == 1L)
    data.table::set(span_out, i = j, j = "nn_auroc", value = a_nn)
    data.table::set(span_out, i = j, j = "rule_auroc", value = a_ru)
    if (s_ %in% names(ro_map)) {
      data.table::set(span_out, i = j, j = "rule_ratio_only_auroc", value = vm[column == ro_map[[s_]], auroc])
      data.table::set(span_out, i = j, j = "rule_ratio_only_sensitivity",
                      value = vm[column == ro_map[[s_]], sensitivity])
    }
    if (s_ == "ICC10") {
      data.table::set(span_out, i = j, j = "rule_log_ratio_auroc", value = vm[column == "V3", auroc])
      data.table::set(span_out, i = j, j = "rule_log_ratio_sensitivity", value = vm[column == "V3", sensitivity])
    }
  }
}
span_out[, used_for_nn := set != "RAND10" | (!is.na(k) & k <= 20L)]
span_out[, set := factor(set, levels = c("RAND10", "ICC10", "AUC10", "ALL28", "BROAD7"))]
setorder(span_out, site, set, k)
span_out[, set := as.character(set)]
setcolorder(span_out, c("site", "set", "k", "n_analytes", "span", "mean_icc", "nn_auroc", "rule_auroc",
                        "rule_ratio_only_auroc", "rule_ratio_only_sensitivity",
                        "rule_log_ratio_auroc", "rule_log_ratio_sensitivity",
                        "n_ratios", "used_for_nn", "feature_ids"))
stopifnot(span_out[set == "RAND10" & k <= 20L, all(is.finite(nn_auroc))],
          span_out[set == "RAND10" & k > 20L, all(is.na(nn_auroc))],
          span_out[set == "RAND10", all(is.finite(rule_auroc))])
fwrite(span_out, file.path(RES, "repsel_exploratory_span_nn.csv"))

## ---- exploratory Spearman correlations and span groups ----
for (st in SITES) {
  r20 <- span_out[site == st & set == "RAND10" & k <= 20L]
  r200 <- span_out[site == st & set == "RAND10"]
  sp <- function(y, x) cor(y, x, method = "spearman")
  cors <- list(
    list("nn_auroc (RAW+random, 20 sets)", r20$nn_auroc, r20, 20L),
    list("rule_auroc (RAW+random, V8, 200 sets)", r200$rule_auroc, r200, 200L),
    list("rule ratio-only auroc (V9R)", r200$rule_ratio_only_auroc, r200, 200L),
    list("rule ratio-only sensitivity (V9R)", r200$rule_ratio_only_sensitivity, r200, 200L),
    list("rule log+ratio auroc (V3R)", r200$rule_log_ratio_auroc, r200, 200L),
    list("rule log+ratio sensitivity (V3R)", r200$rule_log_ratio_sensitivity, r200, 200L))
  for (cc in cors) {
    for (xv in c("mean_icc", "span")) {
      summ[[length(summ) + 1L]] <- srow(
        st, "Exploratory: Spearman over random sets", paste0(cc[[1]], " vs ", xv),
        sp(cc[[2]], cc[[3]][[xv]]), n_sets = cc[[4]],
        note = "exploratory (not specified in advance for the NN / V8 rows; listed as exploratory in the written specification for V9R / V3R)")
    }
  }
  ## span groups (median by number of independent contrasts spanned)
  grp <- list(list("nn_auroc", r20), list("rule_auroc", r200), list("rule_ratio_only_auroc", r200),
              list("rule_ratio_only_sensitivity", r200), list("rule_log_ratio_auroc", r200),
              list("rule_log_ratio_sensitivity", r200))
  for (g in grp) {
    d <- g[[2]]
    for (s_ in sort(unique(d$span))) {
      y <- d[span == s_][[g[[1]]]]
      summ[[length(summ) + 1L]] <- srow(
        st, "Exploratory: span group", sprintf("%s median | span=%d", g[[1]], s_), median(y),
        value = s_, n_sets = length(y),
        note = sprintf("median over random sets spanning %d independent log contrasts (exploratory)", s_))
    }
  }
}

## ---- pre-stated interpretation (written specification) ----
vt <- rbindlist(verdict_rows)
vt[, `:=`(sens_criterion = sens_above_p90 & sens_ci_above_0,
          auroc_criterion = auroc_above_p90 & auroc_ci_above_0)]
vt[, site_verdict := fifelse(sens_criterion, "ICC selection matters at the operating threshold",
                     fifelse(auroc_criterion, "benefit limited to ranking below the threshold (AUROC criterion met, sensitivity criterion not met)",
                             "neither criterion met"))]
for (cmp in unique(vt$comparison)) {
  x <- vt[comparison == cmp]
  stopifnot(nrow(x) == 2L)
  overall <- if (all(x$sens_criterion)) {
    "ICC-based selection matters for the rule-based check at its operating threshold (sensitivity criterion met at both hospitals)"
  } else if (all(x$auroc_criterion)) {
    "benefit limited to ranking below the threshold (AUROC criterion met at both hospitals, sensitivity criterion not met at both)"
  } else {
    "pre-stated criterion not met at both hospitals"
  }
  vt[comparison == cmp, overall_verdict := overall]
}
for (i in seq_len(nrow(vt))) {
  summ[[length(summ) + 1L]] <- srow(
    vt$site[i], paste0("Criterion: ", vt$comparison[i]), "sensitivity_criterion",
    as.numeric(vt$sens_criterion[i]),
    note = paste0("1 = ICC set above random-set p90 in sensitivity AND ICC-minus-median-random sensitivity CI above 0. Site: ",
                  vt$site_verdict[i], ". Both hospitals: ", vt$overall_verdict[i]))
  summ[[length(summ) + 1L]] <- srow(
    vt$site[i], paste0("Criterion: ", vt$comparison[i]), "auroc_criterion",
    as.numeric(vt$auroc_criterion[i]),
    note = "1 = ICC set above random-set p90 in AUROC AND ICC-minus-median-random AUROC CI above 0")
}
summ_out <- rbindlist(summ)
fwrite(summ_out, file.path(RES, "repsel_noraw_rule_summary.csv"))

## ---- console summary ----
op <- options(width = 220)
say("\nICC set vs random sets (rule-based check without raw differences):")
x <- summ_out[grepl(" vs V9R \\(random| vs V3R ", comparison) & !grepl("^V9A|^V9F", comparison),
              .(site, comparison, metric, value = sprintf("%.4f", value),
                icc_minus_median = sprintf("%+.4f", estimate),
                ci = ifelse(is.na(ci_lower), "", sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper)),
                rank, percentile, p90 = sprintf("%.4f", p90), median = sprintf("%.4f", median_random),
                p05 = sprintf("%.4f", p05), p95 = sprintf("%.4f", p95))]
say(paste(capture.output(print(as.data.frame(x), row.names = FALSE)), collapse = "\n"))
say("\nReference sets:")
y <- summ_out[comparison %in% c("V0 (RAW, conventional)", "V9 (ICC10 ratio-only)", "V3 (LOG+ICC10)",
                                "V9A (AUC10 ratio-only)", "V9F (ALL28 ratio-only)"),
              .(site, comparison, metric, est = sprintf("%.4f", estimate),
                ci = ifelse(is.na(ci_lower), "", sprintf("[%.4f, %.4f]", ci_lower, ci_upper)))]
say(paste(capture.output(print(as.data.frame(y), row.names = FALSE)), collapse = "\n"))
y2 <- summ_out[grepl("^V9A|^V9F", comparison) | grepl("minus V0", comparison),
               .(site, comparison, metric, est = sprintf("%+.4f", estimate),
                 ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper), rank, percentile)]
say(paste(capture.output(print(as.data.frame(y2), row.names = FALSE)), collapse = "\n"))
say("\nExploratory Spearman:")
z <- summ_out[comparison == "Exploratory: Spearman over random sets",
              .(site, metric, rho = sprintf("%+.3f", estimate), n_sets)]
say(paste(capture.output(print(as.data.frame(z), row.names = FALSE)), collapse = "\n"))
say("\nExploratory span groups:")
z2 <- summ_out[comparison == "Exploratory: span group", .(site, metric, median = sprintf("%.4f", estimate), n_sets)]
say(paste(capture.output(print(as.data.frame(z2), row.names = FALSE)), collapse = "\n"))
say("\nReference-set geometry:")
z3 <- span_out[set != "RAND10", .(site, set, n_ratios, n_analytes, span, mean_icc = sprintf("%.4f", mean_icc),
                                  nn_auroc = sprintf("%.4f", nn_auroc), rule_auroc = sprintf("%.4f", rule_auroc),
                                  ro_auroc = sprintf("%.4f", rule_ratio_only_auroc))]
say(paste(capture.output(print(as.data.frame(z3), row.names = FALSE)), collapse = "\n"))
say("\nInterpretation (pre-stated rule):")
say(paste(capture.output(print(as.data.frame(vt), row.names = FALSE)), collapse = "\n"))
options(op)
say("\nRule-based check without raw differences complete in ", elapsed(), ".")
