# Recompute the main ratio-augmented minus conventional test AUROC differences and paired
# bootstrap 95% CIs from the locked evaluation outputs (no refitting): Table 2 and Supplemental
# Figure 3.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
O <- file.path(LOCKED, "outputs", "evaluation")
tm <- fread(file.path(O, "test_metrics.csv"))
b <- fread(file.path(O, "bootstrap_auroc_site_panel.csv"))
w <- dcast(b[configuration %in% c("conventional", "ratio_augmented")],
           replicate + site + panel + detector ~ configuration, value.var = "auroc")
w[, d := ratio_augmented - conventional]
# 95% percentile CIs: lo6/hi6 with quantile type 6 (the reported CIs); lo7/hi7 with R's default type 7
# (comparison only)
ci <- w[, .(n_rep = .N,
            lo6 = quantile(d, .025, type = 6, names = FALSE), hi6 = quantile(d, .975, type = 6, names = FALSE),
            lo7 = quantile(d, .025, type = 7, names = FALSE), hi7 = quantile(d, .975, type = 7, names = FALSE)),
        by = .(site, panel, detector)]
pt <- dcast(tm[configuration %in% c("conventional", "ratio_augmented"), .(site, panel, detector, configuration, auroc)],
            site + panel + detector ~ configuration, value.var = "auroc")
pt[, delta := ratio_augmented - conventional]
res <- merge(pt, ci, by = c("site", "panel", "detector"))
setorder(res, detector, panel, site)
options(digits = 7, width = 200)
print(as.data.frame(res))
fwrite(res, file.path(OUT, "main_ratio_vs_conventional_recomputed.csv"))
cat("main_ratio_vs_conventional_recomputed.csv written\n")
