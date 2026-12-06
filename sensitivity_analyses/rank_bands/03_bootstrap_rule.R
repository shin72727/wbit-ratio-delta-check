# ICC-band dose-response, stage 3: paired bootstrap CIs for the rule bands
# using the LOCKED common draws, regenerated exactly (same seed, same stratum
# order, same per-replicate RNG consumption as scripts/06_evaluate.R).
# Validation gate D: regenerated per-draw AUROCs for the locked rule
# conventional and ratio_augmented configurations must match the stored
# bootstrap_auroc_site_panel.csv rows.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
source(file.path(OUT, "auc_functions.R"))  # AUROC computation of scripts/06_evaluate.R

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                simplifyVector = FALSE)
replicates <- as.integer(cfg$bootstrap_replicates)
stopifnot(replicates == 2000L)

stored <- fread(file.path(LOCKED, "outputs", "evaluation",
                          "bootstrap_auroc_site_panel.csv"))
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting",
                               "cohort_and_test_pair_counts.csv"))

set.seed(as.integer(cfg$seeds$bootstrap))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = c("CBC", "LFT", "TFT"),
           unique = TRUE)
setorder(jobs, site, panel)

draw_rows <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]
  tag <- paste(st, pn, sep = "_")
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]
  stopifnot(length(bc) == 1L)
  if (pn == "TFT") {
    # consume the RNG exactly as the locked evaluator did, compute nothing
    for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE))
    next
  }
  s <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_scores.rds")))
  s <- s[split == "test"]
  pair_index <- cumsum(c(TRUE, s$pair_id[-1L] != s$pair_id[-nrow(s)]))
  stopifnot(max(pair_index) == bc,
            all(tabulate(pair_index, nbins = bc) == 4L))
  score_cols <- setdiff(names(s), c("record_id", "pair_id", "split", "label"))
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
  draw_rows[[tag]] <- data.table(site = st, panel = pn,
                                 replicate = seq_len(replicates),
                                 as.data.table(mat))
  cat(tag, "bootstrap draws done\n")
}
draws <- rbindlist(draw_rows, fill = TRUE)
saveRDS(draws, file.path(OUT, "rule", "bootstrap_band_draws.rds"), compress = FALSE)

## gate D: match locked per-draw rule AUROCs
gate <- merge(
  melt(draws, id.vars = c("site", "panel", "replicate"),
       measure.vars = c("conventional", "top01_10"),
       variable.name = "band", value.name = "my"),
  stored[detector == "rule" &
           configuration %in% c("conventional", "ratio_augmented"),
         .(site, panel, replicate,
           band = fifelse(configuration == "conventional",
                          "conventional", "top01_10"),
           auroc)],
  by = c("site", "panel", "replicate", "band"))
stopifnot(nrow(gate) == 4 * 2 * replicates)
gd <- gate[, .(max_abs_diff = max(abs(my - auroc))), by = .(site, panel, band)]
print(gd)
if (gd[, max(max_abs_diff)] > 1e-12) stop("Gate D FAILED: draws do not match locked bootstrap")
cat("Gate D passed: regenerated draws are identical to the locked bootstrap.\n")

## Delta CIs vs conventional (percentile type 6, as locked percentile_ci)
res <- fread(file.path(OUT, "rule_dose_results.csv"))
ci_rows <- list()
for (tag in unique(paste(draws$site, draws$panel))) {
  dd <- draws[paste(site, panel) == tag]
  bands <- setdiff(names(dd), c("site", "panel", "replicate", "conventional"))
  for (b in bands) {
    if (all(is.na(dd[[b]]))) next
    delta <- dd[[b]] - dd$conventional
    q <- quantile(delta, c(0.025, 0.975), names = FALSE, type = 6)
    ci_rows[[paste(tag, b)]] <- data.table(
      site = dd$site[1], panel = dd$panel[1], band = b, detector = "rule",
      delta_auroc = res[site == dd$site[1] & panel == dd$panel[1] & band == b, auroc] -
        res[site == dd$site[1] & panel == dd$panel[1] & band == "conventional", auroc],
      ci_lower = q[1], ci_upper = q[2])
  }
}
ci <- rbindlist(ci_rows)
ci <- merge(ci, res[band != "conventional",
                    .(site, panel, band, icc_mean, auroc)],
            by = c("site", "panel", "band"))
setorder(ci, panel, site, -icc_mean)
fwrite(ci, file.path(OUT, "rule_dose_ci.csv"))
print(as.data.frame(ci[, .(site, panel, band, icc_mean = round(icc_mean, 3),
                           delta = sprintf("%+.4f", delta_auroc),
                           ci = sprintf("[%+.4f, %+.4f]", ci_lower, ci_upper))]),
      row.names = FALSE)
cat("\nStage 3 rule bootstrap complete.\n")
