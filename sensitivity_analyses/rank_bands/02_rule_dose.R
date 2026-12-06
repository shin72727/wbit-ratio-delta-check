# ICC-band dose-response, stage 2: score the training-free simple rule for each
# ICC band, validate the re-implementation against the locked rule predictions
# (conventional configuration must match per record), and persist per-record
# scores for the common-draw bootstrap stage.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table)
})
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")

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
## ---- AUROC computation of scripts/06_evaluate.R (input checks omitted) ----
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

results <- list(); score_store <- list()
for (site in c("Samsung", "Ilsan")) for (panel in c("CBC", "LFT")) {
  tag <- paste(site, panel, sep = "_")
  obj <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; d <- obj$defs; analytes <- obj$analytes
  dt[, label := as.integer(label)]
  train_controls <- dt$split == "train" & dt$label == 0L
  conv_cols <- paste0("conv__", analytes)

  bands <- unique(d$band)
  band_features <- lapply(bands, function(b) {
    if (b == "top01_10") NULL else paste0("bdi__", d[band == b][order(rank_eligible), feature_id])
  })
  names(band_features) <- bands

  ## conventional + per-band ratio-augmented scores
  scores <- list()
  X_conv <- as.matrix(dt[, ..conv_cols]); storage.mode(X_conv) <- "double"
  sc <- fit_robust_rule_scales(X_conv, train_controls)
  scores[["conventional"]] <- rule_score(X_conv, sc)
  for (b in setdiff(bands, "top01_10")) {
    cols <- c(conv_cols, band_features[[b]])
    X <- as.matrix(dt[, ..cols]); storage.mode(X) <- "double"
    sc_b <- fit_robust_rule_scales(X, train_controls)
    scores[[b]] <- rule_score(X, sc_b)
  }

  ## gate C: conventional scores must match the locked rule predictions
  pred_path <- normalizePath(file.path(
    LOCKED, "outputs", "predictions", "rule",
    paste0(tag, "_conventional_predictions.parquet")), winslash = "/")
  locked <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, score FROM read_parquet(", sqlq(pred_path), ")")))
  nt_idx <- dt$split != "train"
  m <- merge(data.table(record_id = dt$record_id[nt_idx],
                        my = scores[["conventional"]][nt_idx]),
             locked, by = "record_id")
  if (nrow(m) != nrow(locked)) stop(tag, ": prediction join mismatch")
  gateC <- m[, max(abs(my - score))]
  cat(sprintf("%s gate C (conventional rule vs locked): max|diff|=%.3g on %d rows\n",
              tag, gateC, nrow(m)))
  if (gateC > 1e-9) stop(tag, ": rule re-implementation does not match locked scores")

  ## also reproduce the locked ratio_augmented (top01_10) scores from the
  ## LOCKED parquet's stored ratio columns for the dose-response top band
  paired <- normalizePath(file.path(LOCKED, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")), winslash = "/")
  rc <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, COLUMNS('^ratio_conv__.*') FROM read_parquet(",
    sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]
  stopifnot(identical(rc$record_id, dt$record_id))
  top_cols <- setdiff(names(rc), "record_id")
  X_top <- cbind(as.matrix(dt[, ..conv_cols]), as.matrix(rc[, ..top_cols]))
  storage.mode(X_top) <- "double"
  sc_t <- fit_robust_rule_scales(X_top, train_controls)
  scores[["top01_10"]] <- rule_score(X_top, sc_t)
  pred_path2 <- normalizePath(file.path(
    LOCKED, "outputs", "predictions", "rule",
    paste0(tag, "_ratio_augmented_predictions.parquet")), winslash = "/")
  locked2 <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, score FROM read_parquet(", sqlq(pred_path2), ")")))
  m2 <- merge(data.table(record_id = dt$record_id[nt_idx],
                         my = scores[["top01_10"]][nt_idx]),
              locked2, by = "record_id")
  gateC2 <- m2[, max(abs(my - score))]
  cat(sprintf("%s gate C2 (top-10 rule vs locked): max|diff|=%.3g\n", tag, gateC2))
  if (gateC2 > 1e-9) stop(tag, ": top-10 rule reconstruction mismatch")

  ## metrics per band
  test_idx <- dt$split == "test"
  pair_ids <- dt$pair_id[test_idx]
  pair_index <- cumsum(c(TRUE, pair_ids[-1L] != pair_ids[-length(pair_ids)]))
  target_spec <- as.numeric(0.99)
  for (b in c("conventional", "top01_10", setdiff(bands, "top01_10"))) {
    s <- scores[[b]]
    cal <- select_validation_threshold(s, dt$split, dt$label, target_spec)
    lab_t <- dt$label[test_idx]; s_t <- s[test_idx]
    results[[paste(tag, b)]] <- data.table(
      site = site, panel = panel, band = b, detector = "rule",
      icc_mean = if (b %in% c("conventional")) NA_real_ else
        mean(d[band == (if (b == "top01_10") "top01_10" else b), icc]),
      auroc = point_auc(lab_t, s_t, pair_index),
      threshold = cal$threshold,
      sensitivity = mean(s_t[lab_t == 1L] > cal$threshold),
      specificity = mean(s_t[lab_t == 0L] <= cal$threshold))
  }
  ## persist validation+test scores for bootstrap
  keep <- dt$split != "train"
  score_store[[tag]] <- data.table(
    record_id = dt$record_id[keep], pair_id = dt$pair_id[keep],
    split = dt$split[keep], label = dt$label[keep],
    as.data.table(lapply(scores, function(s) s[keep])))
  saveRDS(score_store[[tag]], file.path(OUT, "rule", paste0(tag, "_band_scores.rds")),
          compress = FALSE)
  cat(tag, "rule scoring done\n")
}
res <- rbindlist(results)
setorder(res, panel, site, band)
fwrite(res, file.path(OUT, "rule_dose_results.csv"))
print(as.data.frame(res[, .(site, panel, band, icc_mean = round(icc_mean, 3),
                            auroc = round(auroc, 4),
                            sens = round(sensitivity, 3))]), row.names = FALSE)
cat("\nStage 2 rule dose-response complete.\n")
