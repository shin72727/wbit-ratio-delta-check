# Weighted operating metrics for the additional analyses.
#
# - ROC points: score groups in descending order starting at (0, 0) (locked roc_points in
#   scripts/06_evaluate.R), with weighted cumulative counts (record weight = its pair block's
#   multiplicity in a bootstrap draw; unit weights reproduce the locked unweighted values).
# - Partial AUROC over specificity >= 0.99: the locked partial_auc() area rule applied to the
#   weighted ROC points (trapezoids over FPR in [0, 0.01], linear interpolation of TPR at FPR = 0.01,
#   exact-hit rule as locked). Normalised = raw / 0.01 (locked "normalised"; not McClish).
# - Sensitivity = flagged simulated / simulated; specificity = unflagged authentic / authentic;
#   alert when score > threshold.
# The AUROC computation itself is scripts/auc_functions.R (sourced separately).

## Locked area rule, verbatim from partial_auc() in scripts/06_evaluate.R (lines 113-145), applied
## to a precomputed curve (fpr, tpr including the (0, 0) start).
partial_auc_from_curve <- function(curve_fpr, curve_tpr, minimum_specificity) {
  max_fpr <- 1 - minimum_specificity
  if (!is.finite(max_fpr) || max_fpr <= 0 || max_fpr >= 1) {
    stop("minimum_specificity must be strictly between zero and one")
  }
  if (!length(curve_fpr)) return(c(raw = NA_real_, normalised = NA_real_))
  exact <- which(abs(curve_fpr - max_fpr) < 1e-15)
  below <- which(curve_fpr < max_fpr)
  x <- curve_fpr[below]
  y <- curve_tpr[below]
  if (length(exact)) {
    y_at_limit <- max(curve_tpr[exact])
  } else {
    above <- which(curve_fpr > max_fpr)[1L]
    if (is.na(above) || !length(below)) {
      return(c(raw = NA_real_, normalised = NA_real_))
    }
    lower <- tail(below, 1L)
    x0 <- curve_fpr[lower]
    x1 <- curve_fpr[above]
    y0 <- curve_tpr[lower]
    y1 <- curve_tpr[above]
    if (x1 <= x0) stop("Non-increasing ROC interpolation interval")
    y_at_limit <- y0 + (max_fpr - x0) * (y1 - y0) / (x1 - x0)
  }
  x <- c(x, max_fpr)
  y <- c(y, y_at_limit)
  area <- sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  c(raw = area, normalised = area / max_fpr)
}

## Precomputation for weighted ROC points: records ordered by descending score; group ends of tied
## scores. block_index maps each record to its pair block (weights are per block).
prepare_weighted_roc <- function(label, score, block_index) {
  label <- as.integer(label); score <- as.numeric(score); block_index <- as.integer(block_index)
  if (any(!is.finite(score)) || any(!label %in% c(0L, 1L))) stop("invalid ROC input")
  o <- order(score, decreasing = TRUE, method = "radix")
  s <- score[o]
  n <- length(s)
  group_end <- which(c(if (n > 1L) s[-1L] != s[-n] else logical(), TRUE))
  list(pos = as.numeric(label[o] == 1L), neg = as.numeric(label[o] == 0L),
       block = block_index[o], group_end = group_end)
}

weighted_roc_points <- function(prep, block_weights) {
  w <- as.numeric(block_weights)[prep$block]
  cp <- cumsum(w * prep$pos)
  cn <- cumsum(w * prep$neg)
  tp <- cp[length(cp)]; tn <- cn[length(cn)]
  if (tp <= 0 || tn <= 0) return(list(fpr = numeric(), tpr = numeric()))
  list(fpr = c(0, cn[prep$group_end] / tn), tpr = c(0, cp[prep$group_end] / tp))
}

weighted_partial_auc <- function(prep, block_weights, minimum_specificity = 0.99) {
  cv <- weighted_roc_points(prep, block_weights)
  partial_auc_from_curve(cv$fpr, cv$tpr, minimum_specificity)
}

## Per-block counts for threshold metrics: returns a (blocks x 4) matrix of
## [simulated flagged, simulated, authentic unflagged, authentic] counts.
block_threshold_counts <- function(label, score, threshold, block_index, blocks = max(block_index)) {
  flagged <- score > threshold
  cbind(sim_flagged = tabulate(block_index[label == 1L & flagged], nbins = blocks),
        sim = tabulate(block_index[label == 1L], nbins = blocks),
        auth_unflagged = tabulate(block_index[label == 0L & !flagged], nbins = blocks),
        auth = tabulate(block_index[label == 0L], nbins = blocks))
}

## Sensitivity and specificity for every row of a weight matrix W (draws x blocks) at once.
weighted_sens_spec <- function(W, counts) {
  S <- W %*% counts  # draws x 4 (exact integer arithmetic in double)
  cbind(sensitivity = S[, "sim_flagged"] / S[, "sim"],
        specificity = S[, "auth_unflagged"] / S[, "auth"])
}

## Expected-value operating quantities at an assumed WBIT prevalence p.
operating_at_prevalence <- function(sens, spec, p) {
  true_rate <- sens * p
  false_rate <- (1 - spec) * (1 - p)
  det_prev <- true_rate + false_rate
  ppv <- true_rate / det_prev
  data.frame(ppv = ppv, detection_prevalence = det_prev,
             alerts_per_10000 = 10000 * det_prev,
             true_alerts_per_10000 = 10000 * true_rate,
             false_alerts_per_10000 = 10000 * false_rate,
             alerts_per_detected_wbit = 1 / ppv)
}
