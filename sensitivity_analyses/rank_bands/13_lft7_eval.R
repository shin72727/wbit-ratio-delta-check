# LFT 7-ratio bands (1-7, 8-14, 15-21, 22-28; sensitivity analysis summarized in the Supplemental
# Figure 1 legend): point AUROC and locked common-draw bootstrap deltas vs conventional, rule and FNN.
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
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
replicates <- as.integer(cfg$bootstrap_replicates)

rule_store <- readRDS(file.path(OUT, "rule", "lft7_rule_scores.rds"))
fnn_read <- function(root, tag) {
  p <- normalizePath(file.path(OUT, "roots", root, "outputs", "predictions", "fnn",
                               paste0(tag, "_ratio_augmented_predictions.parquet")), winslash = "/")
  as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, pair_id, CAST(\"label\" AS INTEGER) AS \"label\", score ",
    "FROM read_parquet(", sqlq(p), ") WHERE split='test' ORDER BY pair_id, record_id")))
}

bands <- c("top01_07", "r08_14", "r15_21", "low7")
stratum_scores <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  rs <- rule_store[[tag]][split == "test"]
  setorder(rs, pair_id, record_id)
  base <- rs[, .(record_id, pair_id, label)]
  for (b in bands) base[[paste0("rule_", b)]] <- rs[[b]]
  for (b in bands) {
    f <- fnn_read(paste0("LFT7_", b), tag)
    stopifnot(identical(f$record_id, base$record_id))
    base[[paste0("fnn_", b)]] <- f$score
  }
  stratum_scores[[tag]] <- base
  cat(tag, "7-ratio-band scores assembled\n")
}

## regenerate the locked common draws (same consumption order as 06_evaluate)
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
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
  prepared <- lapply(score_cols, function(cn) prepare_weighted_auc(s$label, s[[cn]], pair_index))
  names(prepared) <- score_cols
  mat <- matrix(NA_real_, replicates, length(score_cols), dimnames = list(NULL, score_cols))
  for (r in seq_len(replicates)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
  }
  draw_rows[[st]] <- data.table(site = st, replicate = seq_len(replicates), as.data.table(mat))
  cat(st, "LFT 7-ratio-band bootstrap done\n")
}
draws7 <- rbindlist(draw_rows)
conv_rule <- readRDS(file.path(OUT, "rule", "bootstrap_band_draws.rds"))[
  panel == "LFT", .(site, replicate, conv_rule = conventional)]
conv_fnn <- readRDS(file.path(OUT, "rule", "bootstrap_fnn_draws.rds"))[
  panel == "LFT", .(site, replicate, conv_fnn = conventional)]
draws7 <- merge(merge(draws7, conv_rule, by = c("site", "replicate")), conv_fnn, by = c("site", "replicate"))

defs7 <- fread(file.path(OUT, "lft7_bands_definition.csv"))
conv_rule_pt <- fread(file.path(OUT, "rule_dose_results.csv"))[
  panel == "LFT" & band == "conventional", .(site, rule = auroc)]
conv_fnn_pt <- unique(fread(file.path(OUT, "fnn_dose_ci.csv"))[
  panel == "LFT", .(site, fnn = auroc_conventional)])
rows <- list()
for (st in c("Samsung", "Ilsan")) {
  s <- stratum_scores[[paste0(st, "_LFT")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  ub <- rep(1, max(pair_index))
  dd <- draws7[site == st]
  for (det in c("rule", "fnn")) {
    conv_pt <- if (det == "rule") conv_rule_pt[site == st, rule] else conv_fnn_pt[site == st, fnn]
    for (b in bands) {
      cn <- paste0(det, "_", b)
      auc_b <- weighted_auc_prepared(prepare_weighted_auc(s$label, s[[cn]], pair_index), ub)
      delta_draws <- dd[[cn]] - dd[[paste0("conv_", det)]]
      q <- quantile(delta_draws, c(0.025, 0.975), names = FALSE, type = 6)
      rows[[paste(st, det, b)]] <- data.table(
        site = st, panel = "LFT", detector = det, band = b,
        icc_mean = mean(defs7[site == st & band == b, icc]),
        auroc = auc_b, delta_point = auc_b - conv_pt, ci_lower = q[1], ci_upper = q[2])
    }
  }
}
res7 <- rbindlist(rows)
setorder(res7, detector, site, -icc_mean)
fwrite(res7, file.path(OUT, "lft7_dose_ci.csv"))
print(as.data.frame(res7[, .(site, detector, band, icc = round(icc_mean, 3),
                             auroc = round(auroc, 4), delta = sprintf("%+.4f", delta_point),
                             ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]), row.names = FALSE)
