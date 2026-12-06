# Copy of the rule functions in band_dose/02_rule_dose.R (lines 16-43); the scripts check that the
# deparsed functions are identical. They reproduce the robust scaling, rule score and validation
# threshold of the locked scripts/04_rule_score.R, without its input and specificity checks. Do not edit.
## ---- rule scaling, scoring and threshold of scripts/04_rule_score.R (same computation) ----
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
