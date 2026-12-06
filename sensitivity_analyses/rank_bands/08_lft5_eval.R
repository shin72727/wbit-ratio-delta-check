# LFT 5-ratio bands (sensitivity analysis, Supplemental Figure 1): point AUROC + locked common-draw
# bootstrap deltas vs conventional, for rule and FNN.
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

rule_store <- readRDS(file.path(OUT, "rule", "lft5_rule_scores.rds"))
fnn_read <- function(root, tag) {
  p <- normalizePath(file.path(OUT, "roots", root, "outputs", "predictions", "fnn",
                               paste0(tag, "_ratio_augmented_predictions.parquet")),
                     winslash = "/")
  as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, pair_id, CAST(\"label\" AS INTEGER) AS \"label\", score ",
    "FROM read_parquet(", sqlq(p), ") WHERE split='test' ",
    "ORDER BY pair_id, record_id")))
}

bands <- c("top01_05", "r11_15", "low5")
stratum_scores <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  rs <- rule_store[[tag]][split == "test"]
  setorder(rs, pair_id, record_id)
  base <- rs[, .(record_id, pair_id, label)]
  for (b in bands) base[[paste0("rule_", b)]] <- rs[[b]]
  for (b in bands) {
    f <- fnn_read(paste0("LFT5_", b), tag)
    stopifnot(identical(f$record_id, base$record_id))
    base[[paste0("fnn_", b)]] <- f$score
  }
  stratum_scores[[tag]] <- base
  cat(tag, "5-band scores assembled\n")
}

## regenerate the locked draws; compute AUROC for the six new score columns
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting",
                               "cohort_and_test_pair_counts.csv"))
set.seed(as.integer(cfg$seeds$bootstrap))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"), unique = TRUE)
setorder(jobs, site, panel)
draw_rows <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  if (pn != "LFT") {
    for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE))
    next
  }
  s <- stratum_scores[[paste0(st, "_LFT")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  stopifnot(max(pair_index) == bc)
  score_cols <- setdiff(names(s), c("record_id", "pair_id", "label"))
  prepared <- lapply(score_cols, function(cn)
    prepare_weighted_auc(s$label, s[[cn]], pair_index))
  names(prepared) <- score_cols
  mat <- matrix(NA_real_, replicates, length(score_cols),
                dimnames = list(NULL, score_cols))
  for (r in seq_len(replicates)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
  }
  draw_rows[[st]] <- data.table(site = st, replicate = seq_len(replicates),
                                as.data.table(mat))
  cat(st, "LFT 5-band bootstrap done\n")
}
draws5 <- rbindlist(draw_rows)

## conventional per-draw AUROCs from the validated stage-3/5 runs
conv_rule <- readRDS(file.path(OUT, "rule", "bootstrap_band_draws.rds"))[
  panel == "LFT", .(site, replicate, conv_rule = conventional)]
conv_fnn <- readRDS(file.path(OUT, "rule", "bootstrap_fnn_draws.rds"))[
  panel == "LFT", .(site, replicate, conv_fnn = conventional)]
draws5 <- merge(merge(draws5, conv_rule, by = c("site", "replicate")),
                conv_fnn, by = c("site", "replicate"))

defs5 <- fread(file.path(OUT, "lft5_bands_definition.csv"))
rows <- list()
for (st in c("Samsung", "Ilsan")) {
  s <- stratum_scores[[paste0(st, "_LFT")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  ub <- rep(1, max(pair_index))
  dd <- draws5[site == st]
  for (det in c("rule", "fnn")) {
    conv_col <- paste0("conv_", det)
    auc_conv_point <- if (det == "rule") {
      rs <- rule_store[[paste0(st, "_LFT")]]
      NA_real_  # rule conventional point AUROC comes from stage-2 results
    } else NA_real_
    for (b in bands) {
      cn <- paste0(det, "_", b)
      auc_b <- weighted_auc_prepared(prepare_weighted_auc(s$label, s[[cn]], pair_index), ub)
      delta_draws <- dd[[cn]] - dd[[conv_col]]
      q <- quantile(delta_draws, c(0.025, 0.975), names = FALSE, type = 6)
      rows[[paste(st, det, b)]] <- data.table(
        site = st, detector = det, band = b,
        icc_mean = mean(defs5[site == st & band == b, icc]),
        auroc = auc_b, delta_auroc = mean(NA_real_),
        delta_point = auc_b - NA_real_, ci_lower = q[1], ci_upper = q[2],
        delta_draw_mean = mean(delta_draws))
    }
  }
}
res5 <- rbindlist(rows)

## point deltas need the conventional point AUROCs (this-environment)
conv_points <- fread(file.path(OUT, "rule_dose_results.csv"))[
  panel == "LFT" & band == "conventional", .(site, conv_rule_pt = auroc)]
fnnci <- fread(file.path(OUT, "fnn_dose_ci.csv"))[
  panel == "LFT" & band == "top01_10", .(site, conv_fnn_pt = auroc_conventional)]
res5 <- merge(merge(res5, conv_points, by = "site"), fnnci, by = "site")
res5[, delta_point := auroc - fifelse(detector == "rule", conv_rule_pt, conv_fnn_pt)]
res5[, c("delta_auroc", "delta_draw_mean", "conv_rule_pt", "conv_fnn_pt") := NULL]
setorder(res5, detector, site, -icc_mean)
fwrite(res5, file.path(OUT, "lft5_dose_ci.csv"))
print(as.data.frame(res5[, .(site, detector, band, icc_mean = round(icc_mean, 3),
                             auroc = round(auroc, 4),
                             delta = sprintf("%+.4f", delta_point),
                             ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]),
      row.names = FALSE)
