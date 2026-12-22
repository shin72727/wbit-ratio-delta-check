# Compare the retrained Samsung LFT ratio_augmented network with the locked network.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table) })
source(file.path(OUT, "auc_functions.R"))
con <- dbConnect(duckdb())
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
rd <- function(p) as.data.table(dbGetQuery(con, paste0(
  "SELECT record_id, pair_id, split, CAST(\"label\" AS INTEGER) AS \"label\", score ",
  "FROM read_parquet(", sqlq(normalizePath(p, winslash = "/")), ") ",
  "WHERE split='test' ORDER BY pair_id, record_id")))
retrained <- rd(file.path(OUT, "roots", "VALIDATE_top10", "outputs", "predictions",
                     "fnn", "Samsung_LFT_ratio_augmented_predictions.parquet"))
lock <- rd(file.path(LOCKED, "outputs", "predictions", "fnn",
                     "Samsung_LFT_ratio_augmented_predictions.parquet"))
stopifnot(identical(retrained$record_id, lock$record_id))
pair_index <- cumsum(c(TRUE, retrained$pair_id[-1L] != retrained$pair_id[-nrow(retrained)]))
auc_retrained <- weighted_auc_prepared(
  prepare_weighted_auc(retrained$label, retrained$score, pair_index),
  rep(1, max(pair_index)))
auc_lock <- weighted_auc_prepared(
  prepare_weighted_auc(lock$label, lock$score, pair_index),
  rep(1, max(pair_index)))
cat(sprintf("test AUROC: retrained=%.6f locked=%.6f diff=%+.6f\n",
            auc_retrained, auc_lock, auc_retrained - auc_lock))
cat(sprintf("per-record score: max|diff|=%.3g corr=%.8f\n",
            max(abs(retrained$score - lock$score)), cor(retrained$score, lock$score)))
dbDisconnect(con, shutdown = TRUE)
