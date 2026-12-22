# Weighted metric functions for the A7 (cross-site) and A8c (enriched NN) evaluations.
#  * AUROC: locked computation (scripts/auc_functions.R, from 06_evaluate.R
#    prepare_weighted_auc / weighted_auc_prepared); sourced, not re-implemented.
#  * Partial AUROC over specificity >= 0.99: locked partial_auc() logic (06_evaluate.R) applied to
#    ROC points built from weighted cumulative counts. With unit weights the
#    cumulative counts are exact integers, so the points and the area equal the locked values.
#  * Sensitivity / realized specificity at a fixed threshold (alert: score > threshold), each
#    record weighted by its pair block's multiplicity in the draw.
#  * percentile_ci: locked type-6 percentile interval.
source(file.path("<additional-analysis folder>", "scripts", "auc_functions.R"))

percentile_ci <- function(x) {
  as.numeric(quantile(x, c(0.025, 0.975), names = FALSE, type = 6, na.rm = FALSE))
}

block_index_of <- function(pair_id) {
  n <- length(pair_id)
  cumsum(c(TRUE, if (n > 1L) pair_id[-1L] != pair_id[-n] else logical()))
}

## ---- partial AUROC ----
# Locked partial_auc() core (06_evaluate.R), taking an ROC curve (fpr, tpr) whose first
# point is (0, 0) and whose points follow score groups in descending score order.
partial_auc_curve <- function(fpr, tpr, minimum_specificity = 0.99) {
  max_fpr <- 1 - minimum_specificity
  if (!is.finite(max_fpr) || max_fpr <= 0 || max_fpr >= 1) {
    stop("minimum_specificity must be strictly between zero and one")
  }
  if (!length(fpr)) return(c(raw = NA_real_, normalised = NA_real_))
  exact <- which(abs(fpr - max_fpr) < 1e-15)
  below <- which(fpr < max_fpr)
  x <- fpr[below]
  y <- tpr[below]
  if (length(exact)) {
    y_at_limit <- max(tpr[exact])
  } else {
    above <- which(fpr > max_fpr)[1L]
    if (is.na(above) || !length(below)) return(c(raw = NA_real_, normalised = NA_real_))
    lower <- tail(below, 1L)
    x0 <- fpr[lower]; x1 <- fpr[above]; y0 <- tpr[lower]; y1 <- tpr[above]
    if (x1 <= x0) stop("Non-increasing ROC interpolation interval")
    y_at_limit <- y0 + (max_fpr - x0) * (y1 - y0) / (x1 - x0)
  }
  x <- c(x, max_fpr)
  y <- c(y, y_at_limit)
  area <- sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  c(raw = area, normalised = area / max_fpr)
}

# Pre-sort once per score vector: rows in descending score order; group ends of equal scores.
prepare_roc <- function(label, score, block_index) {
  label <- as.integer(label); score <- as.numeric(score)
  if (any(!is.finite(score)) || any(!label %in% c(0L, 1L))) stop("invalid ROC input")
  o <- order(-score, method = "radix")
  s <- score[o]
  n <- length(s)
  group_end <- which(c(if (n > 1L) s[-1L] != s[-n] else logical(), TRUE))
  list(pos = as.numeric(label[o] == 1L), neg = as.numeric(label[o] == 0L),
       block = as.integer(block_index)[o], group_end = group_end)
}

# Weighted ROC points at score-group ends (zero-weight groups give repeated points, which do not
# change the area, the exact-hit check or the interpolation).
weighted_roc <- function(prep, block_weights) {
  w <- as.numeric(block_weights)[prep$block]
  cp <- cumsum(w * prep$pos)[prep$group_end]
  cn <- cumsum(w * prep$neg)[prep$group_end]
  tp <- sum(w * prep$pos); tn <- sum(w * prep$neg)
  if (tp <= 0 || tn <= 0) return(NULL)
  list(fpr = c(0, cn / tn), tpr = c(0, cp / tp))
}

weighted_pauc <- function(prep, block_weights, minimum_specificity = 0.99) {
  curve <- weighted_roc(prep, block_weights)
  if (is.null(curve)) return(c(raw = NA_real_, normalised = NA_real_))
  partial_auc_curve(curve$fpr, curve$tpr, minimum_specificity)
}

## ---- threshold metrics via per-block counts (exact for any integer block weights) ----
# Returns per-block counts: flagged positives, positives, unflagged negatives, negatives.
block_threshold_counts <- function(label, score, threshold, block_index, n_blocks) {
  flag <- score > threshold
  pos <- label == 1L; neg <- label == 0L
  cbind(tp = tabulate(block_index[pos & flag], nbins = n_blocks),
        p = tabulate(block_index[pos], nbins = n_blocks),
        tn = tabulate(block_index[neg & !flag], nbins = n_blocks),
        n = tabulate(block_index[neg], nbins = n_blocks))
}
# Weighted sensitivity / specificity for every draw at once: W (draws x blocks) %*% counts.
draw_sens_spec <- function(W, counts) {
  m <- W %*% counts
  cbind(sensitivity = m[, "tp"] / m[, "p"], specificity = m[, "tn"] / m[, "n"])
}
point_sens_spec <- function(counts) {
  s <- colSums(counts)
  c(sensitivity = unname(s["tp"] / s["p"]), specificity = unname(s["tn"] / s["n"]))
}

## ---- per-score bundle: point and per-draw AUROC, partial AUROC, sens/spec at thresholds ----
# label, score, block: vectors of the test records in the evaluator order (block = pair-block index).
# W: matrix of block weights (draw x block). thresholds: named numeric vector (threshold types) for this score.
score_bundle <- function(label, score, block, W, thresholds = numeric(0)) {
  nb <- ncol(W)
  stopifnot(max(block) == nb)
  pa <- prepare_weighted_auc(label, score, block)
  pr <- prepare_roc(label, score, block)
  unit <- rep(1, nb)
  R <- nrow(W)
  auc_d <- numeric(R); pr_d <- numeric(R); pn_d <- numeric(R)
  for (r in seq_len(R)) {
    w <- W[r, ]
    auc_d[r] <- weighted_auc_prepared(pa, w)
    pp <- weighted_pauc(pr, w)
    pr_d[r] <- pp[["raw"]]; pn_d[r] <- pp[["normalised"]]
  }
  pp0 <- weighted_pauc(pr, unit)
  out <- list(auroc = weighted_auc_prepared(pa, unit), auroc_draws = auc_d,
              pauc_raw = pp0[["raw"]], pauc_raw_draws = pr_d,
              pauc_norm = pp0[["normalised"]], pauc_norm_draws = pn_d,
              thr = list())
  for (tn in names(thresholds)) {
    cnt <- block_threshold_counts(label, score, thresholds[[tn]], block, nb)
    dd <- draw_sens_spec(W, cnt)
    pt <- point_sens_spec(cnt)
    out$thr[[tn]] <- list(threshold = unname(thresholds[[tn]]),
                          sensitivity = pt[["sensitivity"]], specificity = pt[["specificity"]],
                          sens_draws = dd[, "sensitivity"], spec_draws = dd[, "specificity"])
  }
  out
}
