# ICC-matched redundancy contrast: rule and FNN deltas vs conventional for broad7 (8 analytes,
# 7 directions) and narrow7 (5 analytes, <=4 directions), closely matched on mean ICC; plus the paired
# broad - narrow difference with locked common-draw bootstrap CIs (Supplemental Table 9B;
# Supplemental Figure 2B).
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(OUT, "auc_functions.R"))
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
replicates <- as.integer(cfg$bootstrap_replicates)
sets <- c("broad7", "narrow7")
rule_store <- readRDS(file.path(OUT, "rule", "lftm_rule_scores.rds"))
fnn_read <- function(root, tag) {
  p <- normalizePath(file.path(OUT, "roots", root, "outputs", "predictions", "fnn", paste0(tag, "_ratio_augmented_predictions.parquet")), winslash = "/")
  as.data.table(dbGetQuery(con, paste0("SELECT record_id, pair_id, CAST(\"label\" AS INTEGER) AS \"label\", score FROM read_parquet(",
                                       sqlq(p), ") WHERE split='test' ORDER BY pair_id, record_id")))
}
stratum_scores <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  rs <- rule_store[[tag]][split == "test"]; setorder(rs, pair_id, record_id)
  base <- rs[, .(record_id, pair_id, label)]
  for (b in sets) base[[paste0("rule_", b)]] <- rs[[b]]
  for (b in sets) { f <- fnn_read(paste0("LFTM_", b), tag); stopifnot(identical(f$record_id, base$record_id)); base[[paste0("fnn_", b)]] <- f$score }
  stratum_scores[[tag]] <- base
}
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
set.seed(as.integer(cfg$seeds$bootstrap))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"), unique = TRUE); setorder(jobs, site, panel)
draw_rows <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]; bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  if (pn != "LFT") { for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE)); next }
  s <- stratum_scores[[paste0(st, "_LFT")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)])); stopifnot(max(pair_index) == bc)
  score_cols <- setdiff(names(s), c("record_id", "pair_id", "label"))
  prepared <- lapply(score_cols, function(cn) prepare_weighted_auc(s$label, s[[cn]], pair_index)); names(prepared) <- score_cols
  mat <- matrix(NA_real_, replicates, length(score_cols), dimnames = list(NULL, score_cols))
  for (r in seq_len(replicates)) { w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w) }
  draw_rows[[st]] <- data.table(site = st, replicate = seq_len(replicates), as.data.table(mat))
}
draws <- rbindlist(draw_rows)
conv_rule <- readRDS(file.path(OUT, "rule", "bootstrap_band_draws.rds"))[panel == "LFT", .(site, replicate, conv_rule = conventional)]
conv_fnn <- readRDS(file.path(OUT, "rule", "bootstrap_fnn_draws.rds"))[panel == "LFT", .(site, replicate, conv_fnn = conventional)]
draws <- merge(merge(draws, conv_rule, by = c("site", "replicate")), conv_fnn, by = c("site", "replicate"))
defs <- fread(file.path(OUT, "lftm_sets_definition.csv"))
conv_rule_pt <- fread(file.path(OUT, "rule_dose_results.csv"))[panel == "LFT" & band == "conventional", .(site, rule = auroc)]
conv_fnn_pt <- unique(fread(file.path(OUT, "fnn_dose_ci.csv"))[panel == "LFT", .(site, fnn = auroc_conventional)])
rows <- list(); diffs <- list()
for (st in c("Samsung", "Ilsan")) {
  s <- stratum_scores[[paste0(st, "_LFT")]]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)])); ub <- rep(1, max(pair_index))
  dd <- draws[site == st]
  for (det in c("rule", "fnn")) {
    conv_pt <- if (det == "rule") conv_rule_pt[site == st, rule] else conv_fnn_pt[site == st, fnn]
    pts <- list()
    for (b in sets) {
      cn <- paste0(det, "_", b)
      auc_b <- weighted_auc_prepared(prepare_weighted_auc(s$label, s[[cn]], pair_index), ub); pts[[b]] <- auc_b
      delta_draws <- dd[[cn]] - dd[[paste0("conv_", det)]]
      q <- quantile(delta_draws, c(0.025, 0.975), names = FALSE, type = 6)
      rows[[paste(st, det, b)]] <- data.table(site = st, detector = det, set = b,
        mean_icc = mean(defs[site == st & set == b, icc]),
        n_analytes = length(unique(unlist(strsplit(defs[site == st & set == b, ratio], "/", fixed = TRUE)))),
        auroc = auc_b, delta_point = auc_b - conv_pt, ci_lower = q[1], ci_upper = q[2])
    }
    dif <- dd[[paste0(det, "_broad7")]] - dd[[paste0(det, "_narrow7")]]
    q <- quantile(dif, c(0.025, 0.975), names = FALSE, type = 6)
    diffs[[paste(st, det)]] <- data.table(site = st, detector = det, broad_minus_narrow = pts$broad7 - pts$narrow7, ci_lower = q[1], ci_upper = q[2])
  }
}
res <- rbindlist(rows); dif <- rbindlist(diffs)
fwrite(res, file.path(OUT, "lftm_dose_ci.csv")); fwrite(dif, file.path(OUT, "lftm_broad_minus_narrow_ci.csv"))
print(as.data.frame(res[, .(site, detector, set, mean_icc = round(mean_icc, 4), n_analytes, auroc = round(auroc, 4),
                            delta = sprintf("%+.4f", delta_point), ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]), row.names = FALSE)
cat("\n--- paired difference broad7 - narrow7 (closely matched mean ICC; common bootstrap draws) ---\n")
print(as.data.frame(dif[, .(site, detector, diff = sprintf("%+.4f", broad_minus_narrow), ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]), row.names = FALSE)
cat("\n--- set definitions ---\n")
print(as.data.frame(defs[order(site, set, rk), .(site, set, rk, ratio, icc = round(icc, 3))]), row.names = FALSE)
