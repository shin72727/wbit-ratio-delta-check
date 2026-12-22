# Diagnostics for the non-monotone NN band response in LFT (Supplemental Figure 2; univariate AUROC
# of each LFT ratio delta, Results). For each band (10-ratio bands of Figure 3 and the 7-ratio
# bands), compute:
#   mean_icc, n_analytes covered, mean |corr| among the band's ratio deltas (training controls),
#   effective dimensionality (participation ratio of correlation eigenvalues),
#   mean R^2 of each ratio delta regressed on the 8 raw conventional deltas (training controls),
#   mean and max univariate AUROC of |standardised ratio delta| for swap vs control (test set).
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table) })
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
fast_auc <- function(y, s) { r <- rank(s); n1 <- sum(y == 1L); n0 <- sum(y == 0L); (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

bands <- list(top01_10 = 1:10, b11_20 = 11:20, bottom10 = 19:28,
              top01_07 = 1:7, r08_14 = 8:14, r15_21 = 15:21, low7 = 22:28)
rows <- list(); uni <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(tag, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]; e[, rk := seq_len(.N)]
  obj <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; analytes <- obj$analytes; dt[, label := as.integer(label)]
  paired <- normalizePath(file.path(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet")), winslash = "/")
  fid_top10 <- e[1:10, feature_id]
  rc <- as.data.table(dbGetQuery(con, paste0("SELECT record_id,", paste0("ratio_conv__", fid_top10, collapse = ","),
                                             " FROM read_parquet(", sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]
  getcol <- function(fid, rk) if (rk <= 10) rc[[paste0("ratio_conv__", fid)]] else dt[[paste0("bdi__", fid)]]
  tc <- dt$split == "train" & dt$label == 0L
  te <- dt$split == "test"
  conv <- as.matrix(dt[, paste0("conv__", analytes), with = FALSE])
  ## univariate discriminability of every ratio (test set), standardised on training controls
  for (i in seq_len(nrow(e))) {
    x <- getcol(e$feature_id[i], e$rk[i])
    m <- median(x[tc]); s <- 1.4826 * median(abs(x[tc] - m)); if (!is.finite(s) || s <= 0) s <- IQR(x[tc]) / 1.349
    z <- abs((x - m) / s)
    uni[[paste(tag, i)]] <- data.table(site = site, rk = e$rk[i], feature_id = e$feature_id[i],
      ratio = paste0(e$numerator[i], "/", e$denominator[i]), icc = e$icc[i],
      auroc_uni = fast_auc(dt$label[te], z[te]))
  }
  for (b in names(bands)) {
    rks <- bands[[b]]; sub <- e[rks]
    X <- do.call(cbind, lapply(seq_len(nrow(sub)), function(i) getcol(sub$feature_id[i], sub$rk[i])))
    Xc <- X[tc, , drop = FALSE]
    C <- cor(Xc); ac <- mean(abs(C[upper.tri(C)]))
    ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values; pr <- sum(ev)^2 / sum(ev^2)
    r2 <- vapply(seq_len(ncol(Xc)), function(j) summary(lm(Xc[, j] ~ conv[tc, ]))$r.squared, numeric(1))
    an <- unique(c(sub$numerator, sub$denominator))
    st <- site; U <- rbindlist(uni); ua <- U[site == st & rk %in% rks, auroc_uni]
    rows[[paste(tag, b)]] <- data.table(site = site, band = b, ranks = paste0(min(rks), "-", max(rks)),
      mean_icc = mean(sub$icc), n_analytes = length(an), analytes = paste(sort(an), collapse = ", "),
      mean_abs_corr = ac, effective_dims = pr, mean_r2_vs_conv = mean(r2), min_r2_vs_conv = min(r2),
      uni_auroc_mean = mean(ua), uni_auroc_max = max(ua))
  }
}
res <- rbindlist(rows); setorder(res, site, -mean_icc)
fwrite(res, file.path(OUT, "lft_band_diagnostics.csv"))
fwrite(rbindlist(uni)[order(site, rk)], file.path(OUT, "lft_ratio_univariate_auroc.csv"))
print(as.data.frame(res[, .(site, band, ranks, mean_icc = round(mean_icc, 3), n_analytes,
                            mean_abs_corr = round(mean_abs_corr, 2), eff_dims = round(effective_dims, 2),
                            r2_vs_conv = round(mean_r2_vs_conv, 2), r2_min = round(min_r2_vs_conv, 2),
                            uni_mean = round(uni_auroc_mean, 3), uni_max = round(uni_auroc_max, 3))]), row.names = FALSE)
cat("\n--- per-ratio univariate AUROC (test) vs ICC ---\n")
print(as.data.frame(rbindlist(uni)[order(site, rk), .(site, rk, ratio, icc = round(icc, 3), auroc_uni = round(auroc_uni, 3))]), row.names = FALSE)
