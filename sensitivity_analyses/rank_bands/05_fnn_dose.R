# ICC-band dose-response, stage 5: evaluate the environment-consistent FNN
# retrainings (conventional + top-10 + bands, all trained in this environment
# with the locked seed/architecture) with point AUROC and the regenerated
# locked common-draw bootstrap.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
source(file.path(OUT, "auc_functions.R"))
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                simplifyVector = FALSE)
replicates <- as.integer(cfg$bootstrap_replicates)

read_scores <- function(path) {
  as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, pair_id, CAST(\"label\" AS INTEGER) AS \"label\", score ",
    "FROM read_parquet(", sqlq(normalizePath(path, winslash = "/")), ") ",
    "WHERE split='test' ORDER BY pair_id, record_id")))
}

band_map <- list(
  CBC = c(top01_10 = "VALIDATE_top10", b21_30 = "CBC_b21_30",
          b41_50 = "CBC_b41_50", bottom10 = "CBC_bottom10"),
  LFT = c(top01_10 = "VALIDATE_top10", b11_20 = "LFT_b11_20",
          bottom10 = "LFT_bottom10"))

## assemble per-stratum score tables (records aligned by pair_id, record_id)
stratum_scores <- list()
for (site in c("Samsung", "Ilsan")) for (panel in c("CBC", "LFT")) {
  tag <- paste(site, panel, sep = "_")
  base <- read_scores(file.path(OUT, "roots", "VALIDATE_top10", "outputs",
                                "predictions", "fnn",
                                paste0(tag, "_conventional_predictions.parquet")))
  setnames(base, "score", "conventional")
  for (b in names(band_map[[panel]])) {
    root <- band_map[[panel]][[b]]
    p <- file.path(OUT, "roots", root, "outputs", "predictions", "fnn",
                   paste0(tag, "_ratio_augmented_predictions.parquet"))
    s <- read_scores(p)
    stopifnot(identical(s$record_id, base$record_id))
    base[[b]] <- s$score
  }
  stratum_scores[[tag]] <- base
  cat(tag, "FNN scores assembled:", nrow(base), "test records\n")
}

## regenerated locked bootstrap draws (same seed, order, consumption)
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting",
                               "cohort_and_test_pair_counts.csv"))
set.seed(as.integer(cfg$seeds$bootstrap))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"),
           unique = TRUE)
setorder(jobs, site, panel)
draw_rows <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  if (pn == "TFT") {
    for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE))
    next
  }
  s <- stratum_scores[[paste(st, pn, sep = "_")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  stopifnot(max(pair_index) == bc)
  score_cols <- setdiff(names(s), c("record_id", "pair_id", "label"))
  prepared <- lapply(score_cols, function(cn)
    prepare_weighted_auc(s$label, s[[cn]], pair_index))
  names(prepared) <- score_cols
  mat <- matrix(NA_real_, nrow = replicates, ncol = length(score_cols),
                dimnames = list(NULL, score_cols))
  for (r in seq_len(replicates)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) {
      mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
    }
  }
  draw_rows[[paste(st, pn)]] <- data.table(site = st, panel = pn,
                                           replicate = seq_len(replicates),
                                           as.data.table(mat))
  cat(st, pn, "FNN bootstrap done\n")
}
draws <- rbindlist(draw_rows, fill = TRUE)
saveRDS(draws, file.path(OUT, "rule", "bootstrap_fnn_draws.rds"), compress = FALSE)

## point AUROCs + delta CIs vs (this-environment) conventional
defs <- fread(file.path(OUT, "bands_definition.csv"))
rows <- list()
for (site in c("Samsung", "Ilsan")) for (panel in c("CBC", "LFT")) {
  tag <- paste(site, panel, sep = "_")
  s <- stratum_scores[[tag]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  ub <- rep(1, max(pair_index))
  s_ <- site; p_ <- panel
  dd <- draws[site == s_ & panel == p_]
  auc_conv <- weighted_auc_prepared(
    prepare_weighted_auc(s$label, s$conventional, pair_index), ub)
  for (b in names(band_map[[panel]])) {
    auc_b <- weighted_auc_prepared(
      prepare_weighted_auc(s$label, s[[b]], pair_index), ub)
    delta <- dd[[b]] - dd$conventional
    q <- quantile(delta, c(0.025, 0.975), names = FALSE, type = 6)
    rows[[paste(tag, b)]] <- data.table(
      site = site, panel = panel, band = b, detector = "fnn",
      icc_mean = mean(defs[site == s_ & panel == p_ & band == b, icc]),
      auroc = auc_b, auroc_conventional = auc_conv,
      delta_auroc = auc_b - auc_conv, ci_lower = q[1], ci_upper = q[2])
  }
}
fnn_ci <- rbindlist(rows)
setorder(fnn_ci, panel, site, -icc_mean)
fwrite(fnn_ci, file.path(OUT, "fnn_dose_ci.csv"))
print(as.data.frame(fnn_ci[, .(site, panel, band, icc_mean = round(icc_mean, 3),
                               auroc = round(auroc, 4),
                               delta = sprintf("%+.4f", delta_auroc),
                               ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]),
      row.names = FALSE)
cat("\nStage 5 FNN dose-response complete.\n")
