# Compare the re-trained Samsung LFT ratio_augmented FNN against the locked run.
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
mine <- rd(file.path(OUT, "roots", "VALIDATE_top10", "outputs", "predictions",
                     "fnn", "Samsung_LFT_ratio_augmented_predictions.parquet"))
lock <- rd(file.path(LOCKED, "outputs", "predictions", "fnn",
                     "Samsung_LFT_ratio_augmented_predictions.parquet"))
stopifnot(identical(mine$record_id, lock$record_id))
pair_index <- cumsum(c(TRUE, mine$pair_id[-1L] != mine$pair_id[-nrow(mine)]))
auc_mine <- weighted_auc_prepared(
  prepare_weighted_auc(mine$label, mine$score, pair_index),
  rep(1, max(pair_index)))
auc_lock <- weighted_auc_prepared(
  prepare_weighted_auc(lock$label, lock$score, pair_index),
  rep(1, max(pair_index)))
cat(sprintf("test AUROC: mine=%.6f locked=%.6f diff=%+.6f\n",
            auc_mine, auc_lock, auc_mine - auc_lock))
cat(sprintf("per-record score: max|diff|=%.3g corr=%.8f\n",
            max(abs(mine$score - lock$score)), cor(mine$score, lock$score)))
dbDisconnect(con, shutdown = TRUE)
