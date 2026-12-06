# Common bootstrap draws, test-stratum loader, G0 gate and gate bookkeeping for the additional
# analyses A1-A8.
#
# Draws are regenerated exactly as in the locked scripts/06_evaluate.R (and band_dose/03_bootstrap_rule.R):
#   set.seed(20260901); strata consumed in the order Ilsan CBC, Ilsan LFT, Ilsan TFT, Samsung CBC,
#   Samsung LFT, Samsung TFT; for each stratum 2,000 replicates of
#   w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc), bc = test_pair_blocks.
#   Strata not needed by an analysis are still consumed (RNG only), never skipped.
# Block index: test records of a stratum ordered by pair_id, record_id (as the locked evaluator);
#   pair_index = running count of pair_id changes.
# Reads the locked workspace READ-ONLY.

LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
DEFAULT_RNG <- c("Mersenne-Twister", "Inversion", "Rejection")
STRATUM_ORDER <- data.table::data.table(
  site = rep(c("Ilsan", "Samsung"), each = 3L),
  panel = rep(c("CBC", "LFT", "TFT"), times = 2L))
STRATUM_ORDER[, tag := paste(site, panel, sep = "_")]
BOOT_SEED <- 20260901L
BOOT_REPS <- 2000L

locked_block_counts <- function() {
  tb <- data.table::fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
  stats::setNames(as.integer(tb$test_pair_blocks), paste(tb$site, tb$panel, sep = "_"))
}

## Returns a named list of integer weight matrices (BOOT_REPS x bc) for the strata in `needed`;
## all six strata are consumed in the locked order.
common_draws <- function(needed, block_counts = locked_block_counts(),
                         reps = BOOT_REPS, seed = BOOT_SEED) {
  if (!identical(RNGkind(), DEFAULT_RNG)) stop("Non-default RNG kind: ", paste(RNGkind(), collapse = "/"))
  stopifnot(all(needed %in% STRATUM_ORDER$tag), all(STRATUM_ORDER$tag %in% names(block_counts)))
  set.seed(seed)
  out <- list()
  for (j in seq_len(nrow(STRATUM_ORDER))) {
    tag <- STRATUM_ORDER$tag[j]
    bc <- block_counts[[tag]]
    if (tag %in% needed) {
      W <- matrix(0L, nrow = reps, ncol = bc)
      for (r in seq_len(reps)) W[r, ] <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
      out[[tag]] <- W
    } else {
      for (r in seq_len(reps)) invisible(sample.int(bc, bc, replace = TRUE))
    }
  }
  out
}

sqlq <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")

## Loads the locked predictions of one site-panel for the requested detector x configuration
## combinations. Returns list(test = data.table ordered by pair_id, record_id with pair_index and one
## score column per alias "detector__configuration"; validation = validation rows with one score column
## per alias; thresholds = named stored thresholds).
load_locked_predictions <- function(con, site, panel,
                                    detectors = c("fnn", "rule"),
                                    configurations = c("conventional", "ratio_augmented")) {
  specs <- data.table::CJ(detector = detectors, configuration = configurations, sorted = FALSE)
  specs[, alias := paste(detector, configuration, sep = "__")]
  base <- NULL
  thresholds <- stats::setNames(numeric(nrow(specs)), specs$alias)
  meta_cols <- c("split", "pair_id", "record_id", "recipient_event_id", "donor_event_id", "label",
                 "patient_key", "collection_date", "coarse_location", "age", "sex", "department")
  for (i in seq_len(nrow(specs))) {
    p <- normalizePath(file.path(LOCKED, "outputs", "predictions", specs$detector[i],
                                 paste0(site, "_", panel, "_", specs$configuration[i], "_predictions.parquet")),
                       winslash = "/", mustWork = TRUE)
    x <- data.table::as.data.table(DBI::dbGetQuery(con, paste0(
      "SELECT split, pair_id, record_id, recipient_event_id, donor_event_id, CAST(label AS INTEGER) AS label, ",
      "patient_key, CAST(collection_date AS VARCHAR) AS collection_date, coarse_location, age, sex, department, ",
      "detector, configuration, site, panel, score, threshold FROM read_parquet(", sqlq(p), ")")))
    if (any(x$detector != specs$detector[i]) || any(x$configuration != specs$configuration[i]) ||
        any(x$site != site) || any(x$panel != panel)) stop("Prediction file labels do not match: ", p)
    if (data.table::uniqueN(x$threshold) != 1L) stop("More than one threshold in ", p)
    if (anyDuplicated(x$record_id)) stop("Duplicate record_id in ", p)
    if (!setequal(unique(x$split), c("validation", "test"))) stop("Unexpected splits in ", p)
    thresholds[[specs$alias[i]]] <- x$threshold[1L]
    x <- x[, c(meta_cols, "score"), with = FALSE]
    data.table::setnames(x, "score", specs$alias[i])
    if (is.null(base)) {
      base <- x
    } else {
      m <- merge(base, x, by = meta_cols, all = FALSE, sort = FALSE)
      if (nrow(m) != nrow(base) || nrow(m) != nrow(x)) stop("Record sets differ across prediction files: ", p)
      base <- m
    }
  }
  test <- base[base[["split"]] == "test"]
  test <- test[order(test[["pair_id"]], test[["record_id"]], method = "radix")]
  test[, pair_index := cumsum(c(TRUE, if (.N > 1L) pair_id[-1L] != pair_id[-.N] else logical()))]
  if (any(tabulate(test$pair_index, nbins = max(test$pair_index)) != 4L)) stop(site, " ", panel, ": blocks are not 4 records")
  validation <- base[base[["split"]] == "validation"]
  list(test = test, validation = validation, thresholds = thresholds, specs = specs)
}

## Gate bookkeeping: every gate must pass; a failure writes the gate file and stops the script.
new_gate_log <- function(path) {
  env <- new.env()
  env$rows <- list()
  env$path <- path
  env$gate <- function(name, site, panel, value, tolerance, detail = "", pass = NULL) {
    passed <- if (is.null(pass)) isTRUE(is.finite(value) && value <= tolerance) else isTRUE(pass)
    env$rows[[length(env$rows) + 1L]] <- data.table::data.table(
      gate = name, site = site, panel = panel, value = value, tolerance = as.character(tolerance),
      pass = passed, detail = detail)
    message(sprintf("[gate %s] %s %s: value=%s tol=%s -> %s %s", name, site, panel,
                    format(value, digits = 6), tolerance, if (passed) "PASS" else "FAIL", detail))
    if (!passed) {
      env$write()
      stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail)
    }
    invisible(TRUE)
  }
  env$write <- function() {
    if (length(env$rows)) data.table::fwrite(data.table::rbindlist(env$rows, fill = TRUE), env$path)
  }
  env
}

## Gate G0: per-draw AUROC recomputed from the locked predictions equals the stored locked bootstrap file
## (max |diff| <= 1e-12) for fnn and rule x {conventional, ratio_augmented}. Returns the per-draw AUROC
## matrix (reps x aliases). Requires prepare_weighted_auc / weighted_auc_prepared (scripts/auc_functions.R).
gate_G0 <- function(gl, site, panel, test, W, stored, tol = 1e-12) {
  aliases <- c("fnn__conventional", "fnn__ratio_augmented", "rule__conventional", "rule__ratio_augmented")
  stopifnot(all(aliases %in% names(test)), ncol(W) == max(test$pair_index))
  A <- matrix(NA_real_, nrow = nrow(W), ncol = length(aliases), dimnames = list(NULL, aliases))
  for (a in aliases) {
    prep <- prepare_weighted_auc(test$label, test[[a]], test$pair_index)
    for (r in seq_len(nrow(W))) A[r, a] <- weighted_auc_prepared(prep, W[r, ])
    det_ <- sub("__.*$", "", a); cf_ <- sub("^.*__", "", a); st_ <- site; pn_ <- panel
    keep <- stored[["site"]] == st_ & stored[["panel"]] == pn_ & stored[["detector"]] == det_ &
      stored[["configuration"]] == cf_
    ref <- stored[keep]
    ref <- ref[order(ref[["replicate"]])]
    if (nrow(ref) != nrow(W) || !identical(as.integer(ref$replicate), seq_len(nrow(W)))) {
      stop("Stored bootstrap rows incomplete for ", site, " ", panel, " ", a)
    }
    gl$gate("G0", site, panel, max(abs(A[, a] - ref$auroc)), tol,
            sprintf("per-draw AUROC %s vs stored locked bootstrap (%d draws)", a, nrow(W)))
  }
  A
}

## type-6 percentile CI (locked percentile_ci)
ci6 <- function(x, na.rm = FALSE) as.numeric(stats::quantile(x, c(0.025, 0.975), names = FALSE, type = 6, na.rm = na.rm))

## Formatting convention of Supplemental Table 10: 4 decimals; values that would round to 0.0000 get 5.
fmt_diff <- function(x) {
  vapply(x, function(v) {
    if (!is.finite(v)) return(NA_character_)
    s <- formatC(v, format = "f", digits = 4)
    if (abs(round(v, 4)) == 0) s <- formatC(v, format = "f", digits = 5)
    sub("^-", "\u2212", s)
  }, character(1))
}
fmt_num <- function(x, d) vapply(x, function(v) if (!is.finite(v)) NA_character_ else
  sub("^-", "\u2212", formatC(v, format = "f", digits = d)), character(1))
fmt_ci <- function(est, lo, hi, f) {
  paste0(f(est), " (", f(lo), ifelse(lo < 0 | hi < 0, " to ", "\u2013"), f(hi), ")")
}
