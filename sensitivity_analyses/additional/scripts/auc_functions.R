# AUROC computation of the locked scripts/06_evaluate.R (pipeline/06_evaluate.R), reformatted and without
# its input checks; point_auc() applies equal pair-block weights.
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

