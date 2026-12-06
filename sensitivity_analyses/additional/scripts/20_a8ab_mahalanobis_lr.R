# Comparators: A8 part (a) Mahalanobis-type distance and part (b)
# logistic regression (Supplemental Table 15). No neural-network training (A8 part (c) is run
# separately).
#
# Additional analysis.
# M2 (Supplemental Table 15 footnote) is fitted on raw + a linearly independent
# subset of the ICC ratios and extended to all ICC ratios through the exact linear map with a
# pseudo-inverse, because the ICC ratio changes are exactly linearly dependent among themselves.
#
# Comparators (LFT, TFT; Samsung, Ilsan; same records, splits and common bootstrap draws):
#   M1 raw differences; M2 raw + ICC ratios; M3 log changes; M4 log + ICC ratios (= M3 by construction)
#     squared Mahalanobis distance; location/scatter = MASS::cov.rob(method = "mcd", nsamp = 5000L) on
#     authentic TRAINING controls after robust standardisation (fit_robust_rule_scales of the rule-based check);
#     set.seed(20261022) immediately before every cov.rob call; fallback = classical on z clipped at +-20.
#   LR1 log changes + squares; LR2 LR1 + squares of the ICC ratio changes
#     glm(binomial, maxit = 100) on ALL training records; score = linear predictor.
#   Threshold: ceil(0.99 n)-th authentic VALIDATION control score; alert when score > threshold.
#
# Gates (every gate must pass before any result file is written; failure stops the script):
#   INT_*        integrity before/after (locked sha256 manifest; no file newer than 2026-10-21 00:00
#                in the locked workspace and band_dose)
#   VERBATIM     rule + AUROC functions identical to band_dose sources
#   A8-0*        features equal locked paired parquets / REPSEL parquets; no log imputation;
#                ICC ratio = ln_i - ln_j
#   ENV_rule_*   locked rule V0/V1 scores, thresholds and metrics reproduced from the features
#   RS_*         test record sets / order identical across score sources
#   A8-1, A8-1b, A8-1c   M4 == M3; M2 extended == M2 basis fit; exact linear map of ratios
#   A8-2         mahalanobis() == explicit quadratic form (100 test records)
#   A8-PD, A8-THR  positive-definite scatter; validation specificity >= 0.99
#   G0, G0_point, ENV_draws  regenerated common draws reproduce the stored locked bootstrap AUROCs
#
# Reads the locked workspace and band_dose READ-ONLY; writes only under additional_analyses.
# Outputs: results/comparators_{auroc,contrasts,fit_log,lr_coefficients,interpretation,
#          gates,integrity}.csv, results/comparators_bootstrap_draws.rds,
#          logs/20_a8ab_mahalanobis_lr.log

t_start <- Sys.time()
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
RES <- file.path(OUT, "results")
PREFIX <- "comparators"
outf <- function(x) file.path(RES, paste0(PREFIX, "_", x))
LOG <- file.path(OUT, "logs", "20_a8ab_mahalanobis_lr.log")
dir.create(dirname(LOG), recursive = TRUE, showWarnings = FALSE)
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
elapsed <- function() sprintf("%.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs")))
say("A8 (a, b) comparators started ", format(t_start), "; R ", R.version.string,
    "; MASS ", as.character(packageVersion("MASS")))

MCD_SEED <- 20261022L
MCD_NSAMP <- 5000L
CLIP <- 20
TOL_REL <- 1e-8      # A8-1 / A8-1b
TOL_QF <- 1e-10      # A8-2
TOL_G0 <- 1e-12      # G0
relmax <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))  # |a - b| / max(1, |b|)

## ---- gate bookkeeping ----
gate_rows <- list()
write_gates <- function() {
  if (length(gate_rows)) fwrite(rbindlist(gate_rows, fill = TRUE), outf("gates.csv"))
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

## ---- integrity ----
integrity_rows <- list()
integrity_check <- function(phase) {
  man <- fread(file.path(LOCKED, "outputs", "validation", "sha256_manifest.csv"))
  paths <- file.path(LOCKED, man$relative_path)
  h <- vapply(paths, function(p) if (file.exists(p))
    digest::digest(p, algo = "sha256", file = TRUE) else NA_character_, character(1))
  n_bad <- sum(is.na(h) | h != man$sha256)
  n_size <- sum(is.na(file.size(paths)) | file.size(paths) != man$bytes)
  cutoff <- as.POSIXct("2026-10-21 00:00:00")
  newer <- character(0)
  for (d in c(LOCKED, BD)) {
    ent <- c(d, list.files(d, recursive = TRUE, all.files = TRUE, include.dirs = TRUE,
                           full.names = TRUE, no.. = TRUE))
    mt <- file.mtime(ent)
    newer <- c(newer, ent[!is.na(mt) & mt > cutoff])
  }
  integrity_rows[[length(integrity_rows) + 1L]] <<- data.table(
    phase = phase, checked_at = format(Sys.time()), manifest_files = nrow(man),
    sha256_mismatches = n_bad, size_mismatches = n_size,
    files_newer_than_20261021 = length(newer),
    newer_examples = paste(head(newer, 20L), collapse = " | "))
  gate(paste0("INT_sha256_", phase), "locked", "-", n_bad + n_size, 0,
       sprintf("%d files of outputs/validation/sha256_manifest.csv re-hashed", nrow(man)))
  gate(paste0("INT_newer_", phase), "locked+band_dose", "-", length(newer), 0,
       paste0("entries modified after 2026-10-21 00:00 (find -newermt equivalent)",
              if (length(newer)) paste0(": ", paste(head(newer, 5L), collapse = " | ")) else ""))
}
integrity_check("before")

## ---- verbatim rule + AUROC functions (sourced) and identity with the band_dose sources ----
source(file.path(OUT, "scripts", "rule_functions.R"))
source(file.path(OUT, "scripts", "auc_functions.R"))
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
n_bad_rule <- sum(!vapply(fn_names[1:3], same_fn, logical(1), env = ref_rule))
n_bad_auc <- sum(!vapply(fn_names[4:6], same_fn, logical(1), env = ref_auc))
gate("VERBATIM", "all", "-", n_bad_rule + n_bad_auc, 0,
     "sourced rule/AUROC functions identical to band_dose/02_rule_dose.R and auc_functions.R")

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
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
DEFAULT_RNG <- c("Mersenne-Twister", "Inversion", "Rejection")
stopifnot(identical(RNGkind(), DEFAULT_RNG))
LOCKED_SCORES <- c("fnn_conventional", "fnn_ratio_augmented", "rule_conventional",
                   "rule_ratio_augmented")
COMPARATORS <- c("M1", "M2", "M3", "M4", "LR1", "LR2")

## ---- robust scatter fit (A8a) ----
fit_scatter <- function(Ztc) {
  t0 <- Sys.time()
  n <- nrow(Ztc); p <- ncol(Ztc)
  set.seed(MCD_SEED)
  res <- tryCatch(MASS::cov.rob(Ztc, method = "mcd", nsamp = MCD_NSAMP), error = function(e) e)
  out <- list(estimator = "MCD (MASS::cov.rob, method = mcd, nsamp = 5000)", clip = FALSE,
              mcd_msg = NA_character_, mcd_error = NA_character_, mcd_crit = NA_real_,
              mcd_best_n = NA_integer_, quantile_used = floor((n + p + 1) / 2))
  ok <- FALSE
  if (!inherits(res, "error")) {
    ev <- eigen(res$cov, symmetric = TRUE, only.values = TRUE)$values
    ok <- all(is.finite(res$cov)) && all(is.finite(res$center)) && min(ev) > 1e-10 * max(ev)
    out$mcd_msg <- res$msg; out$mcd_crit <- res$crit; out$mcd_best_n <- length(res$best)
    if (ok) { out$center <- res$center; out$cov <- res$cov } else
      out$mcd_error <- "non-finite or non-positive-definite MCD scatter"
  } else out$mcd_error <- conditionMessage(res)
  if (!ok) {
    Zc <- pmin(pmax(Ztc, -CLIP), CLIP)
    out$center <- colMeans(Zc); out$cov <- var(Zc); out$clip <- TRUE
    out$estimator <- "classical mean/covariance of z clipped at +-20 (fallback)"
  }
  names(out$center) <- colnames(Ztc)
  dimnames(out$cov) <- list(colnames(Ztc), colnames(Ztc))
  ev <- eigen(out$cov, symmetric = TRUE, only.values = TRUE)$values
  out$eig_min_over_max <- min(ev) / max(ev)
  out$n_fit <- n; out$p <- p
  out$runtime_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}
clipz <- function(Z, fit) if (fit$clip) pmin(pmax(Z, -CLIP), CLIP) else Z
md_score <- function(Z, fit) unname(mahalanobis(clipz(Z, fit), fit$center, fit$cov))
## Extension of a fitted location/scatter from basis columns to full columns through an exact
## linear map in raw-value space: x_full = A %*% x_basis (A: full x basis).
extend_fit <- function(fit, A, cen, scl) {
  bcols <- colnames(A); fcols <- rownames(A)
  Tm <- sweep(sweep(A, 2L, scl[bcols], "*"), 1L, scl[fcols], "/")
  tv <- (drop(A %*% cen[bcols]) - cen[fcols]) / scl[fcols]
  mu <- drop(Tm %*% fit$center[bcols]) + tv
  S <- Tm %*% fit$cov[bcols, bcols] %*% t(Tm)
  S <- (S + t(S)) / 2
  dimnames(S) <- list(fcols, fcols); names(mu) <- fcols
  list(center = mu, cov = S, G = MASS::ginv(S), clip = fit$clip, rank = qr(S)$rank)
}
md_score_ginv <- function(Z, ext) unname(mahalanobis(clipz(Z, ext), ext$center, ext$G, inverted = TRUE))
## explicit quadratic forms for gate A8-2
qf_solve <- function(Z, fit) {
  Zs <- clipz(Z, fit)
  vapply(seq_len(nrow(Zs)), function(i) {
    d <- Zs[i, ] - fit$center
    sum(d * solve(fit$cov, d))
  }, numeric(1))
}
qf_eigen_pinv <- function(Z, ext) {
  es <- eigen(ext$cov, symmetric = TRUE)
  keep <- es$values > max(sqrt(.Machine$double.eps) * es$values[1L], 0)
  U <- es$vectors[, keep, drop = FALSE]; lam <- es$values[keep]
  Zs <- clipz(Z, ext)
  vapply(seq_len(nrow(Zs)), function(i) {
    d <- Zs[i, ] - ext$center
    sum(drop(crossprod(U, d))^2 / lam)
  }, numeric(1))
}

## ---- per site-panel ----
SITES <- c("Samsung", "Ilsan")
PANELS <- c("LFT", "TFT")
store <- list(); fit_rows <- list(); coef_rows <- list()
for (site in SITES) for (panel in PANELS) {
  tag <- paste(site, panel, sep = "_")
  S_ <- site; P_ <- panel
  say("\n==== ", tag, " ==== (", elapsed(), ")")
  ff <- readRDS(file.path(OUT, "features", paste0(tag, "_repsel_features.rds")))
  F <- ff$dt; a <- ff$analytes; e <- ff$ratio_defs; K <- ff$K_icc; icc <- ff$icc_fids
  stopifnot(identical(icc, e$feature_id[seq_len(K)]))
  if (panel == "LFT") stopifnot(K == 10L, length(a) == 8L)
  if (panel == "TFT") stopifnot(K == 3L, length(a) == 3L)
  conv <- paste0("conv__", a); lnc <- paste0("ln__", a); rat <- paste0("ratio__", icc)
  lab_all <- as.integer(F$label)
  tc <- F$split == "train" & lab_all == 0L
  tr <- F$split == "train"

  ## A8-0: features equal the locked paired parquet (conv__, ICC ratio_conv__) and REPSEL parquets (log)
  paired <- npath(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet"))
  lk <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id,", paste(c(conv, paste0("ratio_conv__", icc)), collapse = ","),
    " FROM read_parquet(", sqlq(paired), ")")))
  m <- match(F$record_id, lk$record_id)
  n_join <- as.numeric(nrow(lk) != nrow(F)) + sum(is.na(m))
  lk <- lk[m]
  n_conv <- sum(!vapply(a, function(x) identical(F[[paste0("conv__", x)]], lk[[paste0("conv__", x)]]),
                        logical(1)))
  n_rat <- sum(!vapply(icc, function(f) identical(F[[paste0("ratio__", f)]], lk[[paste0("ratio_conv__", f)]]),
                       logical(1)))
  gate("A8-0_conv_ratio_vs_locked", site, panel, n_join + n_conv + n_rat, 0,
       sprintf("conv__ (%d) and ICC ratio (%d) columns identical to locked paired parquet (%d rows)",
               length(a), K, nrow(F)))
  r2p <- npath(OUT, "roots", paste0("REPSEL_", panel, "_LOG"), "derived", "modeling",
               paste0(tag, "_paired.parquet"))
  r2 <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id,", paste(paste0("conv__ln_", a), collapse = ","),
    " FROM read_parquet(", sqlq(r2p), ")")))
  m2 <- match(F$record_id, r2$record_id)
  n_join2 <- as.numeric(nrow(r2) != nrow(F)) + sum(is.na(m2))
  r2 <- r2[m2]
  n_ln <- sum(!vapply(a, function(x) identical(F[[paste0("ln__", x)]], r2[[paste0("conv__ln_", x)]]),
                      logical(1)))
  gate("A8-0_log_vs_REPSEL_parquet", site, panel, n_join2 + n_ln, 0,
       "ln__ columns identical to roots/REPSEL_<panel>_LOG conv__ln_ columns")
  imp <- ff$imputation
  ld_imp <- imp[startsWith(imp$column, "ld__")]
  gate("A8-0_no_log_imputation", site, panel,
       as.numeric(nrow(ld_imp) != length(a)) + sum(ld_imp$missing_fraction_all > 0), 0,
       "no current/previous level <= 0: missing (imputed) fraction of every log change is 0")
  d0b <- max(vapply(seq_len(K), function(k) max(abs(F[[rat[k]]] -
    (F[[paste0("ln__", e$numerator_id[k])]] - F[[paste0("ln__", e$denominator_id[k])]]))), numeric(1)))
  gate("A8-0b_ratio_equals_log_difference", site, panel, d0b, 1e-9,
       "max |ICC ratio change - (ln change numerator - ln change denominator)|, all records")

  ## ENV: reproduce the locked rule V0 / V1 scores (environment gate)
  X0 <- as.matrix(F[, ..conv]); storage.mode(X0) <- "double"
  X1 <- as.matrix(F[, c(conv, rat), with = FALSE]); storage.mode(X1) <- "double"
  s_env <- list(V0 = rule_score(X0, fit_robust_rule_scales(X0, tc)),
                V1 = rule_score(X1, fit_robust_rule_scales(X1, tc)))
  rp <- function(det, cf) npath(LOCKED, "outputs", "predictions", det,
                                paste0(tag, "_", cf, "_predictions.parquet"))
  for (cf in c("conventional", "ratio_augmented")) {
    v <- if (cf == "conventional") "V0" else "V1"
    lr_ <- as.data.table(dbGetQuery(con, paste0(
      "SELECT record_id, score FROM read_parquet(", sqlq(rp("rule", cf)), ")")))
    mm <- merge(data.table(record_id = F$record_id, my = s_env[[v]]), lr_, by = "record_id")
    if (nrow(mm) != nrow(lr_) || nrow(mm) != sum(F$split != "train")) stop(tag, " ", cf, ": join mismatch")
    gate(paste0("ENV_rule_", v), site, panel, mm[, max(abs(my - score))], 1e-9,
         sprintf("%s rule scores vs locked rule %s predictions per record (%d rows)", v, cf, nrow(mm)))
  }

  ## test order (locked evaluator: ORDER BY pair_id, record_id) and block index
  ord <- as.data.table(dbGetQuery(con, paste0(
    "SELECT pair_id, record_id, \"label\" FROM read_parquet(", sqlq(rp("rule", "conventional")),
    ") WHERE split='test' ORDER BY pair_id, record_id")))
  ord[, label := as.integer(label)]
  pair_index <- cumsum(c(TRUE, ord$pair_id[-1L] != ord$pair_id[-nrow(ord)]))
  bc <- test_blocks[test_blocks$site == S_ & test_blocks$panel == P_, test_pair_blocks]
  lab <- ord$label
  blk_bad <- as.numeric(length(bc) != 1L) + as.numeric(max(pair_index) != bc) +
    sum(tabulate(pair_index, nbins = bc) != 4L) +
    sum(tabulate(pair_index[lab == 1L], nbins = bc) != 2L)
  gate("RS_blocks", site, panel, blk_bad, 0,
       sprintf("%d test pair blocks of 4 records (2 authentic, 2 simulated)", bc))
  ti <- match(ord$record_id, F$record_id)
  rs_bad <- sum(is.na(ti)) + as.numeric(sum(F$split == "test") != nrow(ord))
  if (!anyNA(ti)) rs_bad <- rs_bad + sum(lab_all[ti] != lab) + sum(F$split[ti] != "test")
  gate("RS_features_vs_locked_test", site, panel, rs_bad, 0,
       "feature test records == locked test records (same set, labels, split)")
  S_test <- matrix(NA_real_, nrow(ord), 0L)
  thr <- c()
  for (det in c("fnn", "rule")) for (cf in c("conventional", "ratio_augmented")) {
    nm <- paste(det, cf, sep = "_")
    pr_all <- as.data.table(dbGetQuery(con, paste0(
      "SELECT record_id, split, \"label\", score, threshold FROM read_parquet(", sqlq(rp(det, cf)), ")")))
    pr <- pr_all[pr_all$split == "test"]
    mi <- match(ord$record_id, pr$record_id)
    gate(paste0("RS_", nm), site, panel, sum(is.na(mi)) + as.numeric(nrow(pr) != nrow(ord)), 0,
         paste0("locked ", det, " ", cf, " test records == evaluation order set"))
    S_test <- cbind(S_test, pr$score[mi]); colnames(S_test)[ncol(S_test)] <- nm
    lm_ <- locked_metrics[locked_metrics$site == S_ & locked_metrics$panel == P_ &
                            locked_metrics$detector == det & locked_metrics$configuration == cf]
    stopifnot(nrow(lm_) == 1L)
    ## exact locked threshold: the stored double in the
    ## prediction parquet, checked against the validation order statistic and test_metrics.csv
    thr_pq <- unique(pr_all$threshold)
    cal_l <- select_validation_threshold(pr_all$score, pr_all$split, as.integer(pr_all$label), TARGET_SPEC)
    gate("THR_locked", site, panel,
         if (length(thr_pq) != 1L) Inf else
           max(abs(thr_pq - cal_l$threshold) / (64 * .Machine$double.eps * max(1, abs(cal_l$threshold))),
               abs(thr_pq - lm_$threshold) / (1e-9 * max(1, abs(thr_pq)))), 1,
         sprintf("locked %s %s: parquet threshold == validation order statistic (<= 64 eps) and == test_metrics (<= 1e-9 rel)",
                 det, cf))
    thr[nm] <- thr_pq
  }

  ## ENV metrics: V0/V1 threshold, AUROC, sensitivity, specificity == locked test_metrics
  for (v in c("V0", "V1")) {
    cf <- if (v == "V0") "conventional" else "ratio_augmented"
    cal <- select_validation_threshold(s_env[[v]], F$split, lab_all, TARGET_SPEC)
    st <- s_env[[v]][ti]
    lm_ <- locked_metrics[locked_metrics$site == S_ & locked_metrics$panel == P_ &
                            locked_metrics$detector == "rule" & locked_metrics$configuration == cf]
    gate(paste0("ENV_rule_", v, "_metrics"), site, panel,
         max(abs(lm_$threshold - cal$threshold), abs(lm_$auroc - point_auc(lab, st, pair_index)),
             abs(lm_$sensitivity - mean(st[lab == 1L] > cal$threshold)),
             abs(lm_$specificity - mean(st[lab == 0L] <= cal$threshold))), 1e-9,
         sprintf("%s threshold/AUROC/sensitivity/specificity vs locked test_metrics (rule %s)", v, cf))
    S_test <- cbind(S_test, st); colnames(S_test)[ncol(S_test)] <- v
    thr[v] <- cal$threshold
  }

  ## robust standardisation on authentic training controls (fit_robust_rule_scales of the rule-based check; per column)
  Xall <- as.matrix(F[, c(conv, lnc, rat), with = FALSE]); storage.mode(Xall) <- "double"
  if (any(!is.finite(Xall))) stop(tag, ": non-finite inputs")
  sc <- fit_robust_rule_scales(Xall, tc)
  cen <- setNames(sc$centres, colnames(Xall)); scl <- setNames(sc$scales, colnames(Xall))
  Zall <- sweep(sweep(Xall, 2L, cen, "-"), 2L, scl, "/")
  idx100 <- ti[seq_len(100L)]
  fits <- list(); scores <- list(); extra <- list()

  ## (a) M1 raw differences
  fits$M1 <- fit_scatter(Zall[tc, conv, drop = FALSE])
  scores$M1 <- md_score(Zall[, conv, drop = FALSE], fits$M1)
  say(sprintf("%s M1: %s (%.1f s)", tag, fits$M1$estimator, fits$M1$runtime_s))
  ## (a) M3 log changes
  fits$M3 <- fit_scatter(Zall[tc, lnc, drop = FALSE])
  scores$M3 <- md_score(Zall[, lnc, drop = FALSE], fits$M3)
  say(sprintf("%s M3: %s (%.1f s)", tag, fits$M3$estimator, fits$M3$runtime_s))
  ## (a) M2 raw + ICC ratios (written addendum: basis fit + exact linear extension, pseudo-inverse)
  V <- matrix(0, length(a), K, dimnames = list(a, icc))
  for (k in seq_len(K)) { V[e$numerator_id[k], k] <- 1; V[e$denominator_id[k], k] <- -1 }
  basis <- integer(0)
  for (k in seq_len(K)) if (qr(V[, c(basis, k), drop = FALSE])$rank > length(basis)) basis <- c(basis, k)
  rankV <- qr(V)$rank
  stopifnot(length(basis) == rankV)
  Vb <- V[, basis, drop = FALSE]
  Acoef <- qr.solve(Vb, V)                       # rank x K, exact (+-1 path coefficients)
  coef_err <- max(abs(Vb %*% Acoef - V)) + max(abs(Acoef - round(Acoef)))
  Acoef <- round(Acoef)
  dimnames(Acoef) <- list(rat[basis], rat)
  d1c <- max(vapply(seq_len(K), function(k)
    max(abs(Xall[, rat[k]] - drop(Xall[, rat[basis], drop = FALSE] %*% Acoef[, k]))), numeric(1)))
  gate("A8-1c_ratio_linear_map", site, panel, d1c + coef_err, 1e-9,
       sprintf("each ICC ratio == +-1 combination of the %d basis ratios (all records); rank %d of %d",
               length(basis), rankV, K))
  m2b_cols <- c(conv, rat[basis])
  fits$M2b <- fit_scatter(Zall[tc, m2b_cols, drop = FALSE])
  s_m2b <- md_score(Zall[, m2b_cols, drop = FALSE], fits$M2b)
  A2 <- matrix(0, length(conv) + K, length(m2b_cols), dimnames = list(c(conv, rat), m2b_cols))
  for (cc in conv) A2[cc, cc] <- 1
  A2[rat, rat[basis]] <- t(Acoef)
  ext2 <- extend_fit(fits$M2b, A2, cen, scl)
  scores$M2 <- md_score_ginv(Zall[, c(conv, rat), drop = FALSE], ext2)
  say(sprintf("%s M2: basis %s; %s (%.1f s)", tag, paste(icc[basis], collapse = ","),
              fits$M2b$estimator, fits$M2b$runtime_s))
  gate("A8-1b_M2_extended_eq_basis", site, panel, relmax(scores$M2, s_m2b), TOL_REL,
       "M2 distance on raw + all ICC ratios (pseudo-inverse) == basis-fit distance; |a-b|/max(1,|b|)")
  ## (a) M4 log + ICC ratios = extension of M3 (as specified)
  A4 <- matrix(0, length(lnc) + K, length(lnc), dimnames = list(c(lnc, rat), lnc))
  for (cc in lnc) A4[cc, cc] <- 1
  for (k in seq_len(K)) {
    A4[rat[k], paste0("ln__", e$numerator_id[k])] <- 1
    A4[rat[k], paste0("ln__", e$denominator_id[k])] <- -1
  }
  ext4 <- extend_fit(fits$M3, A4, cen, scl)
  scores$M4 <- md_score_ginv(Zall[, c(lnc, rat), drop = FALSE], ext4)
  gate("A8-1_M4_eq_M3", site, panel, relmax(scores$M4, scores$M3), TOL_REL,
       "M4 (M3 extended to ICC ratios, pseudo-inverse) == M3; |a-b|/max(1,|b|), all records")
  ## A8-2: mahalanobis() vs explicit quadratic forms on the first 100 test records
  a82 <- c(
    M1 = relmax(scores$M1[idx100], qf_solve(Zall[idx100, conv, drop = FALSE], fits$M1)),
    M3 = relmax(scores$M3[idx100], qf_solve(Zall[idx100, lnc, drop = FALSE], fits$M3)),
    M2b = relmax(s_m2b[idx100], qf_solve(Zall[idx100, m2b_cols, drop = FALSE], fits$M2b)),
    M2 = relmax(scores$M2[idx100], qf_eigen_pinv(Zall[idx100, c(conv, rat), drop = FALSE], ext2)),
    M4 = relmax(scores$M4[idx100], qf_eigen_pinv(Zall[idx100, c(lnc, rat), drop = FALSE], ext4)))
  gate("A8-2_quadratic_form", site, panel, max(a82), TOL_QF,
       paste0("mahalanobis() vs explicit d'S^-1 d (solve) / eigen pseudo-inverse, 100 test records: ",
              paste(sprintf("%s=%.2g", names(a82), a82), collapse = " ")))
  for (nm in c("M1", "M3", "M2b")) {
    gate("A8-PD_scatter", site, panel, as.numeric(!(fits[[nm]]$eig_min_over_max > 1e-10)), 0,
         sprintf("%s scatter positive definite (min/max eigenvalue %.3g; %s)", nm,
                 fits[[nm]]$eig_min_over_max, fits[[nm]]$estimator))
  }

  ## (b) logistic regression on all training records
  ZL <- Zall[, lnc, drop = FALSE]; ZR <- Zall[, rat, drop = FALSE]
  D1 <- cbind(ZL, ZL^2); colnames(D1) <- c(lnc, paste0(lnc, "_sq"))
  D2 <- cbind(D1, ZR^2); colnames(D2) <- c(colnames(D1), paste0(rat, "_sq"))
  lr_fits <- list()
  for (nm in c("LR1", "LR2")) {
    D <- if (nm == "LR1") D1 else D2
    df <- as.data.frame(D[tr, , drop = FALSE]); df$y <- lab_all[tr]
    warns <- character(0)
    t0 <- Sys.time()
    fit <- withCallingHandlers(
      glm(y ~ ., family = binomial, data = df, control = glm.control(maxit = 100)),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
    pwarn <- character(0)
    lp <- withCallingHandlers(
      unname(predict(fit, newdata = as.data.frame(D), type = "link")),
      warning = function(w) { pwarn <<- c(pwarn, conditionMessage(w)); invokeRestart("muffleWarning") })
    scores[[nm]] <- lp
    cs <- summary(fit)$coefficients
    cf_all <- coef(fit)
    coef_rows[[paste(tag, nm)]] <- data.table(
      site = site, panel = panel, model = nm, term = names(cf_all), estimate = unname(cf_all),
      std_error = cs[match(names(cf_all), rownames(cs)), 2L],
      z_value = cs[match(names(cf_all), rownames(cs)), 3L],
      p_value = cs[match(names(cf_all), rownames(cs)), 4L])
    lr_fits[[nm]] <- list(fit = fit, warns = unique(c(warns, pwarn)),
                          runtime_s = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                          n_terms = ncol(D))
    say(sprintf("%s %s: converged=%s iter=%d warnings=%s (%.1f s)", tag, nm, fit$converged, fit$iter,
                if (length(lr_fits[[nm]]$warns)) paste(lr_fits[[nm]]$warns, collapse = " | ") else "none",
                lr_fits[[nm]]$runtime_s))
  }

  ## thresholds (authentic validation controls) and test scores
  for (nm in COMPARATORS) {
    s <- scores[[nm]]
    if (any(!is.finite(s))) stop(tag, " ", nm, ": non-finite scores")
    cal <- select_validation_threshold(s, F$split, lab_all, TARGET_SPEC)
    gate("A8-THR", site, panel,
         as.numeric(!is.finite(cal$threshold) || cal$specificity + .Machine$double.eps^0.5 < TARGET_SPEC), 0,
         sprintf("%s validation threshold %.6g, validation specificity %.5f", nm, cal$threshold, cal$specificity))
    S_test <- cbind(S_test, s[ti]); colnames(S_test)[ncol(S_test)] <- nm
    thr[nm] <- cal$threshold
    extra[[nm]] <- list(validation_specificity = cal$specificity)
  }

  ## fit log rows
  for (nm in c("M1", "M2", "M3", "M4")) {
    fb <- switch(nm, M1 = fits$M1, M2 = fits$M2b, M3 = fits$M3, M4 = fits$M3)
    fit_rows[[paste(tag, nm)]] <- data.table(
      site = site, panel = panel, comparator = nm, family = "Mahalanobis-type distance",
      inputs = switch(nm, M1 = paste(conv, collapse = ";"), M2 = paste(c(conv, rat), collapse = ";"),
                      M3 = paste(lnc, collapse = ";"), M4 = paste(c(lnc, rat), collapse = ";")),
      n_inputs = switch(nm, M1 = length(conv), M2 = length(conv) + K, M3 = length(lnc), M4 = length(lnc) + K),
      fitted_columns = switch(nm, M1 = paste(conv, collapse = ";"), M2 = paste(m2b_cols, collapse = ";"),
                              M3 = paste(lnc, collapse = ";"), M4 = paste(lnc, collapse = ";")),
      estimator = fb$estimator, clipped = fb$clip,
      extension = switch(nm, M2 = sprintf("basis ratios (ICC ranks %s) extended to all %d ICC ratios via exact map; pseudo-inverse; scatter rank %d",
                                          paste(basis, collapse = ","), K, ext2$rank),
                         M4 = sprintf("M3 extended to %d ICC ratios via exact map; pseudo-inverse; scatter rank %d", K, ext4$rank),
                         ""),
      ratio_rank = if (nm %in% c("M2", "M4")) rankV else NA_integer_,
      dropped_ratios = if (nm == "M2") paste(icc[setdiff(seq_len(K), basis)], collapse = ";") else "",
      n_fit_records = fb$n_fit, fit_records = "authentic training controls",
      mcd_quantile_used = fb$quantile_used, mcd_nsamp = MCD_NSAMP, mcd_seed = MCD_SEED,
      mcd_message = fb$mcd_msg, mcd_error = fb$mcd_error, mcd_crit = fb$mcd_crit,
      mcd_best_subset_n = fb$mcd_best_n, eig_min_over_max = fb$eig_min_over_max,
      runtime_s = fb$runtime_s,
      identity_check = switch(nm, M2 = sprintf("A8-1b max rel diff vs basis fit %.3g; basis-fit test AUROC %.10f",
                                               relmax(scores$M2, s_m2b), point_auc(lab, s_m2b[ti], pair_index)),
                              M4 = sprintf("A8-1 max rel diff vs M3 %.3g", relmax(scores$M4, scores$M3)), ""),
      glm_converged = NA, glm_iterations = NA_integer_, glm_boundary = NA, glm_warnings = "",
      glm_n_terms = NA_integer_, glm_n_na_coefficients = NA_integer_, glm_deviance = NA_real_,
      glm_null_deviance = NA_real_, glm_aic = NA_real_, glm_max_abs_coefficient = NA_real_,
      threshold = unname(thr[nm]), validation_specificity = extra[[nm]]$validation_specificity)
  }
  for (nm in c("LR1", "LR2")) {
    lf <- lr_fits[[nm]]; fit <- lf$fit
    fit_rows[[paste(tag, nm)]] <- data.table(
      site = site, panel = panel, comparator = nm, family = "Logistic regression",
      inputs = paste(if (nm == "LR1") colnames(D1) else colnames(D2), collapse = ";"),
      n_inputs = lf$n_terms, fitted_columns = "", estimator = "glm(binomial), maxit = 100",
      clipped = FALSE, extension = "", ratio_rank = NA_integer_, dropped_ratios = "",
      n_fit_records = sum(tr), fit_records = "all training records (authentic and simulated)",
      mcd_quantile_used = NA_real_, mcd_nsamp = NA_integer_, mcd_seed = NA_integer_,
      mcd_message = NA_character_, mcd_error = NA_character_, mcd_crit = NA_real_,
      mcd_best_subset_n = NA_integer_, eig_min_over_max = NA_real_, runtime_s = lf$runtime_s,
      identity_check = "",
      glm_converged = fit$converged, glm_iterations = fit$iter, glm_boundary = fit$boundary,
      glm_warnings = if (length(lf$warns)) paste(lf$warns, collapse = " | ") else "none",
      glm_n_terms = length(coef(fit)), glm_n_na_coefficients = sum(is.na(coef(fit))),
      glm_deviance = fit$deviance, glm_null_deviance = fit$null.deviance, glm_aic = fit$aic,
      glm_max_abs_coefficient = max(abs(coef(fit)), na.rm = TRUE),
      threshold = unname(thr[nm]), validation_specificity = extra[[nm]]$validation_specificity)
  }

  store[[tag]] <- list(S = S_test, thr = thr, lab = lab, pair_index = pair_index, bc = bc,
                       record_id = ord$record_id, inputs = list(conv = conv, lnc = lnc, rat = rat))
  rm(F, ff, Xall, Zall, lk, r2); gc(verbose = FALSE)
}

## ---- common bootstrap draws: all six strata consumed in the locked order ----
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
    for (r in seq_len(REPS)) invisible(sample.int(bc, bc, replace = TRUE))
    say(tag, ": RNG consumed (", REPS, " x sample.int(", bc, ")) (", elapsed(), ")")
    next
  }
  so <- store[[tag]]
  stopifnot(so$bc == bc)
  W <- matrix(0L, REPS, bc)
  for (r in seq_len(REPS)) W[r, ] <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
  cols <- colnames(so$S)
  prepared <- lapply(cols, function(cn) prepare_weighted_auc(so$lab, so$S[, cn], so$pair_index))
  auc_mat <- matrix(NA_real_, REPS, length(cols), dimnames = list(NULL, cols))
  for (r in seq_len(REPS)) {
    w <- W[r, ]
    for (k in seq_along(cols)) auc_mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
  }
  if (any(!is.finite(auc_mat))) stop(tag, ": non-finite bootstrap AUROC")
  pos_n <- tabulate(so$pair_index[so$lab == 1L], nbins = bc)
  neg_n <- tabulate(so$pair_index[so$lab == 0L], nbins = bc)
  den_pos <- drop(W %*% pos_n); den_neg <- drop(W %*% neg_n)
  sens_mat <- spec_mat <- matrix(NA_real_, REPS, length(cols), dimnames = list(NULL, cols))
  for (k in seq_along(cols)) {
    fl <- so$S[, cols[k]] > so$thr[[cols[k]]]
    sens_mat[, k] <- drop(W %*% tabulate(so$pair_index[so$lab == 1L & fl], nbins = bc)) / den_pos
    spec_mat[, k] <- drop(W %*% tabulate(so$pair_index[so$lab == 0L & !fl], nbins = bc)) / den_neg
  }
  draws[[tag]] <- list(auc = auc_mat, sens = sens_mat, spec = spec_mat)
  say(tag, ": ", REPS, " draws x ", length(cols), " scores (", elapsed(), ")")
  rm(W, prepared); gc(verbose = FALSE)
}

## G0: regenerated per-draw AUROC of the locked predictions == stored locked bootstrap file;
## G0_point: unit-weight AUROC / sensitivity / specificity of locked predictions == test_metrics;
## ENV_draws: reproduced rule V0 / V1 draws == stored rule draws
for (tag in names(draws)) {
  st <- sub("_.*$", "", tag); pn <- sub("^.*_", "", tag); so <- store[[tag]]
  for (nm in LOCKED_SCORES) {
    det <- sub("_.*$", "", nm); cf <- sub("^[a-z]+_", "", nm)
    ref <- stored[stored$site == st & stored$panel == pn & stored$detector == det &
                    stored$configuration == cf][order(replicate)]
    stopifnot(nrow(ref) == REPS, identical(ref$replicate, seq_len(REPS)))
    gate("G0", st, pn, max(abs(draws[[tag]]$auc[, nm] - ref$auroc)), TOL_G0,
         sprintf("regenerated per-draw AUROC, locked %s %s predictions vs stored (%d draws)", det, cf, REPS))
    lm_ <- locked_metrics[locked_metrics$site == st & locked_metrics$panel == pn &
                            locked_metrics$detector == det & locked_metrics$configuration == cf]
    s <- so$S[, nm]
    gate("G0_point", st, pn,
         max(abs(lm_$auroc - point_auc(so$lab, s, so$pair_index)),
             abs(lm_$sensitivity - mean(s[so$lab == 1L] > so$thr[[nm]])),
             abs(lm_$specificity - mean(s[so$lab == 0L] <= so$thr[[nm]]))), TOL_G0,
         sprintf("unit-weight AUROC/sensitivity/specificity of locked %s %s vs test_metrics", det, cf))
    if (det == "rule") {
      v <- if (cf == "conventional") "V0" else "V1"
      gate("ENV_draws", st, pn, max(abs(draws[[tag]]$auc[, v] - ref$auroc)), 1e-10,
           sprintf("reproduced rule %s per-draw AUROC vs stored rule %s", v, cf))
    }
  }
}

## integrity after the analysis, then all gates are known to have passed
integrity_check("after")
write_gates()
say("\nAll ", length(gate_rows), " gates passed (", elapsed(), "). Producing results.")
fwrite(rbindlist(integrity_rows), outf("integrity.csv"))

## ---- results ----
ci6 <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, type = 6)
desc <- function(nm, pn) {
  icc <- if (pn == "TFT") "ICC ratios (all 3)" else "ICC ratios (top 10)"
  switch(nm,
         M1 = "Mahalanobis-type distance, raw differences",
         M2 = paste0("Mahalanobis-type distance, raw differences + ", icc),
         M3 = "Mahalanobis-type distance, log changes",
         M4 = paste0("Mahalanobis-type distance, log changes + ", icc, " (identical to M3 by construction)"),
         LR1 = "Logistic regression, log changes + squares",
         LR2 = paste0("Logistic regression, log changes + squares + squares of ", icc),
         fnn_conventional = "Neural network, conventional (locked)",
         fnn_ratio_augmented = "Neural network, ratio-augmented (locked)",
         rule_conventional = "Rule-based delta check, conventional (locked)",
         rule_ratio_augmented = "Rule-based delta check, ratio-augmented (locked)")
}
fitlog <- rbindlist(fit_rows, fill = TRUE)
auroc_rows <- list(); contrast_rows <- list()
for (tag in names(store)) {
  so <- store[[tag]]; dr <- draws[[tag]]
  st <- sub("_.*$", "", tag); pn <- sub("^.*_", "", tag)
  pt <- list()
  for (nm in c(COMPARATORS, LOCKED_SCORES)) {
    s <- so$S[, nm]; fl <- s > so$thr[[nm]]
    pt[[nm]] <- c(auroc = point_auc(so$lab, s, so$pair_index),
                  sens = mean(fl[so$lab == 1L]), spec = mean(!fl[so$lab == 0L]))
    qa <- ci6(dr$auc[, nm]); qs <- ci6(dr$sens[, nm]); qp <- ci6(dr$spec[, nm])
    fl_row <- fitlog[site == st & panel == pn & comparator == nm]
    auroc_rows[[paste(tag, nm)]] <- data.table(
      site = st, panel = pn, comparator = nm,
      role = if (nm %in% COMPARATORS) "comparator (A8a/b)" else "locked reference",
      description = desc(nm, pn),
      n_inputs = if (nrow(fl_row)) fl_row$n_inputs else NA_integer_,
      estimator = if (nrow(fl_row)) fl_row$estimator else "locked",
      auroc = pt[[nm]][["auroc"]], auroc_boot_mean = mean(dr$auc[, nm]),
      auroc_ci_lower = qa[1], auroc_ci_upper = qa[2],
      threshold = so$thr[[nm]],
      validation_specificity = if (nrow(fl_row)) fl_row$validation_specificity else NA_real_,
      sensitivity = pt[[nm]][["sens"]], sensitivity_ci_lower = qs[1], sensitivity_ci_upper = qs[2],
      specificity = pt[[nm]][["spec"]], specificity_ci_lower = qp[1], specificity_ci_upper = qp[2],
      test_records = length(so$lab), test_pair_blocks = so$bc, n_draws = REPS)
  }
  cdefs <- list(
    c("M2", "M1", "primary: within-comparator ratio contrast"),
    c("LR2", "LR1", "primary: within-comparator ratio contrast"),
    c("M1", "rule_conventional", "secondary: covariance-aware vs per-input maximum, same inputs"),
    c("M2", "rule_ratio_augmented", "secondary: covariance-aware vs per-input maximum, same inputs"),
    c("M3", "M1", "secondary: representation (log vs raw)"),
    c("M1", "rule_ratio_augmented", "secondary: comparator without ratios vs locked ratio-augmented rule"),
    c("M3", "rule_ratio_augmented", "secondary: comparator without ratios vs locked ratio-augmented rule"),
    c("LR1", "rule_ratio_augmented", "secondary: comparator without ratios vs locked ratio-augmented rule"),
    c("M4", "M3", "identity check (M4 = M3 by construction)"))
  for (cd in cdefs) {
    da <- dr$auc[, cd[1]] - dr$auc[, cd[2]]; qa <- ci6(da)
    ds <- dr$sens[, cd[1]] - dr$sens[, cd[2]]; qs <- ci6(ds)
    dp <- dr$spec[, cd[1]] - dr$spec[, cd[2]]; qp <- ci6(dp)
    contrast_rows[[length(contrast_rows) + 1L]] <- data.table(
      site = st, panel = pn, contrast = paste0(cd[1], " - ", cd[2]), role = cd[3],
      description = paste0(desc(cd[1], pn), " minus ", desc(cd[2], pn)),
      auroc_minuend = pt[[cd[1]]][["auroc"]], auroc_subtrahend = pt[[cd[2]]][["auroc"]],
      delta_auroc = pt[[cd[1]]][["auroc"]] - pt[[cd[2]]][["auroc"]],
      delta_auroc_ci_lower = qa[1], delta_auroc_ci_upper = qa[2], delta_auroc_boot_mean = mean(da),
      ci_position = if (qa[1] > 0) "above 0" else if (qa[2] < 0) "below 0" else "includes 0",
      delta_sensitivity = pt[[cd[1]]][["sens"]] - pt[[cd[2]]][["sens"]],
      delta_sensitivity_ci_lower = qs[1], delta_sensitivity_ci_upper = qs[2],
      delta_specificity = pt[[cd[1]]][["spec"]] - pt[[cd[2]]][["spec"]],
      delta_specificity_ci_lower = qp[1], delta_specificity_ci_upper = qp[2], n_draws = REPS)
  }
}
auroc_out <- rbindlist(auroc_rows)
contr_out <- rbindlist(contrast_rows)

## ---- interpretation rules (decided in the plan before the analysis) ----
interp_rows <- list()
for (pn in PANELS) {
  for (cc in c("M2 - M1", "LR2 - LR1")) {
    x <- contr_out[panel == pn & contrast == cc]
    stopifnot(nrow(x) == 2L)
    pos <- setNames(x$ci_position, x$site)
    verdict <- if (all(pos == "above 0")) "adds beyond modelled interanalyte structure" else
      if (all(pos != "above 0")) "does not add" else "inconsistent between sites"
    interp_rows[[length(interp_rows) + 1L]] <- data.table(
      panel = pn, rule = paste0("Ratio augmentation within comparator (", cc, ")"),
      criterion = "CI of within-comparator ratio contrast above 0 at both sites -> adds; includes 0 or below 0 at both -> does not add; otherwise inconsistent",
      samsung = sprintf("%+.5f (%+.5f to %+.5f) %s", x[site == "Samsung", delta_auroc],
                        x[site == "Samsung", delta_auroc_ci_lower], x[site == "Samsung", delta_auroc_ci_upper],
                        pos[["Samsung"]]),
      ilsan = sprintf("%+.5f (%+.5f to %+.5f) %s", x[site == "Ilsan", delta_auroc],
                      x[site == "Ilsan", delta_auroc_ci_lower], x[site == "Ilsan", delta_auroc_ci_upper],
                      pos[["Ilsan"]]),
      verdict = verdict)
  }
  x <- contr_out[panel == pn & contrast == "M4 - M3"]
  interp_rows[[length(interp_rows) + 1L]] <- data.table(
    panel = pn, rule = "Log-scale Mahalanobis distance with ICC ratios (M4 vs M3)",
    criterion = "M4 = M3 by construction (gate A8-1)",
    samsung = sprintf("dAUROC %.2g; %s", x[site == "Samsung", delta_auroc],
                      fitlog[site == "Samsung" & panel == pn & comparator == "M4", identity_check]),
    ilsan = sprintf("dAUROC %.2g; %s", x[site == "Ilsan", delta_auroc],
                    fitlog[site == "Ilsan" & panel == pn & comparator == "M4", identity_check]),
    verdict = "nothing by construction")
  y <- auroc_out[panel == pn & comparator %in% c("M1", "rule_ratio_augmented")]
  m1 <- setNames(y[comparator == "M1", auroc], y[comparator == "M1", site])
  rr <- setNames(y[comparator == "rule_ratio_augmented", auroc], y[comparator == "rule_ratio_augmented", site])
  ge <- m1[c("Samsung", "Ilsan")] >= rr[c("Samsung", "Ilsan")]
  interp_rows[[length(interp_rows) + 1L]] <- data.table(
    panel = pn, rule = "Covariance modelling substitutes for ratio features in a rule-type check",
    criterion = "M1 AUROC >= locked rule ratio-augmented AUROC (point) at both sites",
    samsung = sprintf("M1 %.4f vs rule ratio-augmented %.4f", m1[["Samsung"]], rr[["Samsung"]]),
    ilsan = sprintf("M1 %.4f vs rule ratio-augmented %.4f", m1[["Ilsan"]], rr[["Ilsan"]]),
    verdict = if (all(ge)) "substitutes (criterion met at both sites)" else
      sprintf("criterion not met (met at %d of 2 sites)", sum(ge)))
}
interp_out <- rbindlist(interp_rows)

fwrite(auroc_out, outf("auroc.csv"))
fwrite(contr_out, outf("contrasts.csv"))
fwrite(fitlog, outf("fit_log.csv"))
fwrite(rbindlist(coef_rows), outf("lr_coefficients.csv"))
fwrite(interp_out, outf("interpretation.csv"))
saveRDS(list(draws = draws, record_id = lapply(store, `[[`, "record_id"),
             thresholds = lapply(store, `[[`, "thr")), outf("bootstrap_draws.rds"))

## ---- console summary ----
op <- options(width = 220)
say("\nAUROC / operating point:")
x <- auroc_out[, .(site, panel, comparator, auroc = sprintf("%.4f", auroc),
                   ci = sprintf("[%.4f, %.4f]", auroc_ci_lower, auroc_ci_upper),
                   sens = sprintf("%.3f [%.3f, %.3f]", sensitivity, sensitivity_ci_lower, sensitivity_ci_upper),
                   spec = sprintf("%.4f", specificity), estimator)]
say(paste(capture.output(print(as.data.frame(x), row.names = FALSE)), collapse = "\n"))
say("\nContrasts:")
y <- contr_out[, .(site, panel, contrast, d = sprintf("%+.5f", delta_auroc),
                   ci = sprintf("[%+.5f, %+.5f]", delta_auroc_ci_lower, delta_auroc_ci_upper), ci_position,
                   dsens = sprintf("%+.4f [%+.4f, %+.4f]", delta_sensitivity, delta_sensitivity_ci_lower,
                                   delta_sensitivity_ci_upper))]
say(paste(capture.output(print(as.data.frame(y), row.names = FALSE)), collapse = "\n"))
say("\nInterpretation:")
say(paste(capture.output(print(as.data.frame(interp_out[, .(panel, rule, verdict)]), row.names = FALSE)),
          collapse = "\n"))
options(op)
say("\nA8 (a, b) complete in ", elapsed(), ".")
