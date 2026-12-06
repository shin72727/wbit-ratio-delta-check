# Supplemental Figure 2 (LFT): individual discriminability and within-set redundancy of the log ratios by
# ICC rank band, i.e. why the neural-network band response is non-monotonic. No refitting; all inputs are
# existing outputs (rank_bands/01, 14 and 18; locked paired parquets and ICC rankings).
#   A: univariate test-set AUROC of each ratio delta (|standardised delta|) vs eligible ICC rank, per site
#      (object pA)
#   B: ICC-matched 7-ratio sets (Supplemental Table 9): dAUROC vs conventional for broad vs narrow, per
#      detector and site (object pC)
#   C: correlation heatmaps of the 10 ratio deltas within each 10-ratio band of Figure 3 (non-swapped
#      training records), per site (object pB); the panel headers are also written to
#      lft_band_correlation_summary.csv
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<local figure folder>"  # local folder outside this repository; set before running
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(ggplot2); library(patchwork) })
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
SITE <- c(Samsung = "Samsung Medical Center", Ilsan = "Ilsan Paik Hospital")
shp <- c("Samsung Medical Center" = 21, "Ilsan Paik Hospital" = 24)
pal <- c("Neural network" = "#2a78d6", "Rule-based delta check" = "#df8f44")
neg <- function(s) gsub("-", "\u2212", s, fixed = TRUE)
bands <- list(top01_10 = 1:10, b11_20 = 11:20, bottom10 = 19:28)
band_lab <- c(top01_10 = "Ranks 1\u201310", b11_20 = "Ranks 11\u201320", bottom10 = "Ranks 19\u201328")
short <- function(x) { x <- gsub("AST (GOT)", "AST", x, fixed = TRUE); x <- gsub("ALT (GPT)", "ALT", x, fixed = TRUE)
  x <- gsub("Bilirubin, Total", "Bilirubin", x, fixed = TRUE); gsub("Cholesterol", "Chol", x, fixed = TRUE) }

# ---------------- correlation matrices per band (non-swapped training records) ----------------
cor_rows <- list(); summ <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(tag, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]; e[, rk := seq_len(.N)]
  obj <- readRDS(file.path(BD, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; dt[, label := as.integer(label)]
  paired <- normalizePath(file.path(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet")), winslash = "/")
  fid_top10 <- e[1:10, feature_id]
  rc <- as.data.table(dbGetQuery(con, paste0("SELECT record_id,", paste0("ratio_conv__", fid_top10, collapse = ","),
                                             " FROM read_parquet(", sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]; stopifnot(identical(rc$record_id, dt$record_id))
  getcol <- function(fid, rk) if (rk <= 10) rc[[paste0("ratio_conv__", fid)]] else dt[[paste0("bdi__", fid)]]
  tc <- dt$split == "train" & dt$label == 0L
  for (b in names(bands)) {
    rks <- bands[[b]]; sub <- e[rks]
    X <- do.call(cbind, lapply(seq_len(nrow(sub)), function(i) getcol(sub$feature_id[i], sub$rk[i])))[tc, , drop = FALSE]
    C <- cor(X); nm <- short(paste0(sub$numerator, "/", sub$denominator))
    ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
    summ[[paste(site, b)]] <- data.table(site = site, band = b, mean_abs_r = mean(abs(C[upper.tri(C)])), eff_dims = sum(ev)^2 / sum(ev^2),
                                         n_analytes = length(unique(c(sub$numerator, sub$denominator))))
    cor_rows[[paste(site, b)]] <- data.table(site = site, band = b, expand.grid(i = seq_len(10), j = seq_len(10)),
                                             r = as.vector(C), xi = rep(nm, each = 10), yj = rep(nm, times = 10))
  }
}
cm <- rbindlist(cor_rows); sm <- rbindlist(summ)
fwrite(sm, file.path(BD, "lft_band_correlation_summary.csv"))
print(as.data.frame(sm))

# ---------------- Panel A: univariate AUROC vs rank ----------------
u <- fread(file.path(BD, "lft_ratio_univariate_auroc.csv"))
u[, site_label := factor(SITE[site], levels = SITE)]
u[, band := fifelse(rk <= 10, "Ranks 1\u201310", fifelse(rk <= 18, "Ranks 11\u201320", fifelse(rk <= 20, "Ranks 11\u201320 and 19\u201328", "Ranks 19\u201328")))]
pA <- ggplot(u, aes(rk, auroc_uni, shape = site_label)) +
  annotate("rect", xmin = 0.5, xmax = 10.5, ymin = -Inf, ymax = Inf, fill = "#2a78d6", alpha = 0.07) +
  annotate("rect", xmin = 10.5, xmax = 20.5, ymin = -Inf, ymax = Inf, fill = "#df8f44", alpha = 0.07) +
  annotate("rect", xmin = 18.5, xmax = 28.5, ymin = -Inf, ymax = Inf, fill = "#6c6c6c", alpha = 0.07) +
  annotate("text", x = c(5.5, 15.5, 24.5), y = 0.835, label = c("Ranks 1\u201310", "Ranks 11\u201320", "Ranks 19\u201328"), size = 2.7, colour = "#0b0b0b") +
  geom_line(aes(group = site_label), colour = "#9a9a9a", linewidth = 0.3) +
  geom_point(size = 1.9, stroke = 0.7, fill = "white", colour = "#0b0b0b") +
  scale_shape_manual(values = shp, name = NULL) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, 28)) +
  scale_y_continuous(limits = c(0.60, 0.845), breaks = seq(0.60, 0.80, 0.05), labels = function(x) sprintf("%.2f", x)) +
  labs(x = "ICC rank among the 28 eligible LFT log ratios (site specific)", y = "Univariate AUROC of each ratio delta (test set)") +
  theme_minimal(base_size = 9.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        axis.title = element_text(size = 8.6, colour = "#0b0b0b"), axis.text = element_text(colour = "#52514e"))

# ---------------- Panel C: correlation heatmaps ----------------
cm[, site_label := factor(SITE[site], levels = SITE)]
cm[, band_label := factor(band_lab[band], levels = unname(band_lab))]
sm[, site_label := factor(SITE[site], levels = SITE)]
sm[, band_label := factor(band_lab[band], levels = unname(band_lab))]
sm[, strip := sprintf("%s, %s
mean |r| %.2f, eff dim %.1f, %d analytes", gsub("Samsung Medical Center", "Samsung", gsub("Ilsan Paik Hospital", "Ilsan", site_label)), tolower(band_label), mean_abs_r, eff_dims, n_analytes)]
cm <- merge(cm, sm[, .(site, band, strip)], by = c("site", "band"))
cm[, strip := factor(strip, levels = sm[order(site_label, band_label), strip])]
cm[, xi := factor(xi, levels = unique(xi)), by = .(site, band)]
cm[, yj := factor(yj, levels = rev(unique(yj))), by = .(site, band)]
pB <- ggplot(cm, aes(xi, yj, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  facet_wrap(~strip, ncol = 3, scales = "free") +
  scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", limits = c(-1, 1), name = "Pearson r
(non-swapped
training records)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9.5, base_family = "sans") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.4, colour = "#0b0b0b"), axis.text.y = element_text(size = 6.4, colour = "#0b0b0b"),
        panel.grid = element_blank(), strip.text = element_text(size = 6.3, colour = "#0b0b0b", lineheight = 0.95),
        legend.position = "right", legend.title = element_text(size = 8), legend.text = element_text(size = 7.5),
        legend.key.height = unit(0.9, "lines"), panel.spacing = unit(0.6, "lines"))

# ---------------- Panel B: ICC-matched sets ----------------
m <- fread(file.path(BD, "lftm_dose_ci.csv"))
m[, detector_label := factor(fifelse(detector == "fnn", "Neural network", "Rule-based delta check"), levels = names(pal))]
m[, site_label := factor(SITE[site], levels = SITE)]
m[, set_label := factor(fifelse(set == "broad7", "Broad\n(8 analytes)", "Narrow\n(5 analytes)"), levels = c("Broad\n(8 analytes)", "Narrow\n(5 analytes)"))]
pdg <- position_dodge(width = 0.4)
pC <- ggplot(m, aes(set_label, delta_point, colour = detector_label, shape = site_label, group = interaction(detector_label, site_label))) +
  geom_hline(yintercept = 0, colour = "#8f8e88", linewidth = 0.4) +
  geom_line(position = pdg, linewidth = 0.3, alpha = 0.35) +
  geom_point(position = pdg, size = 1.9, stroke = 0.7, fill = "white") +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), position = pdg, width = 0.15, linewidth = 0.5) +
  facet_wrap(~detector_label, nrow = 1) +
  scale_colour_manual(values = pal, guide = "none") +
  scale_shape_manual(values = shp, name = NULL) +
  scale_y_continuous(limits = c(0, 0.05), breaks = seq(0, 0.05, 0.01), labels = function(x) sprintf("%.2f", x)) +
  labs(x = "7-ratio LFT set matched on mean ICC", y = "\u0394AUROC (set-augmented minus conventional)") +
  theme_minimal(base_size = 9.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold", size = 9.5, colour = "#0b0b0b"),
        axis.title = element_text(size = 8.6, colour = "#0b0b0b"), axis.text = element_text(colour = "#0b0b0b"))

pA <- pA + theme(legend.position = "none")
pC <- pC + theme(strip.text = element_text(face = "bold", size = 8.2, colour = "#0b0b0b"))
fig <- ((pA | pC) + plot_layout(widths = c(1, 1))) / pB + plot_layout(heights = c(1, 1.7)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12), plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(OUT, "Supplemental Figure 2.png"), fig, width = 8.5, height = 9.6, dpi = 300)
ggsave(file.path(OUT, "Supplemental Figure 2.pdf"), fig, width = 8.5, height = 9.6, device = cairo_pdf)
cat("Supplemental Figure 2 written\n")
