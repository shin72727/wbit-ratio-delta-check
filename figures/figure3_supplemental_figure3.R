# Figure 3 (delta AUROC when 10-ratio ICC rank bands are added to conventional inputs; detector/site legend)
# and Supplemental Figure 3 (forest plot of the primary delta AUROC by detector, site, and panel).
# Forest-plot value labels use 3 decimals, or 5 when a value would round to 0.000, so Samsung rule-based
# CBC prints "-0.00003"; the labels get a borderless white backing (geom_label) so the zero line does not
# run through them.
# Before writing, the plotted values can be verified against Table 2 (4-decimal format) and Supplemental
# Table 8, read from plain-text (Markdown) versions of the article (MS) and its Supplemental Data (SP); the
# script stops on any mismatch. If MS or SP is left as a placeholder, that check is skipped. The check
# that the top-band rows of the two input files agree always runs.
# Data (read-only): band_dose/main_ratio_vs_conventional_recomputed.csv (rank_bands/19_main_delta_recompute.R;
#                   type-6 percentile CIs) and band_dose/band_dose_response_combined.csv
#                   (rank_bands/06_combine_band_results.R). No refitting.
# The 600-dpi TIFF of Figure 3 is rendered from the vector PDF by pdf_to_tiff600.py.
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
OUT <- "<local figure folder>"  # local folder outside this repository; set before running
MS <- "<manuscript text (.md)>"            # optional: article text with Table 2 (local file)
SP <- "<supplemental data text (.md)>"     # optional: Supplemental Data text with Supplemental Table 8 (local file)
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
cat("R", as.character(getRversion()), "| ggplot2", as.character(packageVersion("ggplot2")), "\n")

SITE <- c(Samsung = "Samsung Medical Center", Ilsan = "Ilsan Paik Hospital")
DET <- c(fnn = "Neural network", rule = "Rule-based delta check")
pal <- c("Neural network" = "#2a78d6", "Rule-based delta check" = "#df8f44")
shp <- c("Samsung Medical Center" = 21, "Ilsan Paik Hospital" = 24)
neg <- function(s) gsub("-", "\u2212", s, fixed = TRUE)
# figure labels: 3 decimals, or 5 when the value would otherwise print as 0.000 / -0.000 (display only)
lab3 <- function(x) {
  s <- sprintf("%.3f", x); z <- s %in% c("0.000", "-0.000"); s[z] <- sprintf("%.5f", x[z])
  stopifnot(!any(sprintf("%.5f", x[z]) %in% c("0.00000", "-0.00000")))
  neg(s)
}
# MS and SP use [TTITLE] and [/TABLE] lines around each table, with cells separated by "|".
# table style of Table 2 / Supplemental Table 8: 4 decimals (5 when it would round to 0.0000);
# CI "lo–hi", or "(lo to hi)" when a bound is negative
f4 <- function(x) { s <- sprintf("%.4f", x); if (s %in% c("0.0000", "-0.0000")) s <- sprintf("%.5f", x); neg(s) }
tab_ci <- function(d, lo, hi) {
  ci <- if (lo < 0 || hi < 0) sprintf("(%s to %s)", f4(lo), f4(hi)) else sprintf("(%s\u2013%s)", f4(lo), f4(hi))
  paste(f4(d), ci)
}
clean <- function(s) trimws(gsub("\uFEFF", "", s, fixed = TRUE))   # drops zero-width no-break spaces of the text copy
table_rows <- function(lines, title_regex) {
  i <- grep(title_regex, lines)[1]; stopifnot(!is.na(i))
  j <- which(lines == "[/TABLE]"); j <- j[j > i][1]
  lines[(i + 1):(j - 1)]
}
cells <- function(ln) { f <- clean(strsplit(ln, "|", fixed = TRUE)[[1]]); f[nzchar(f)] }

# ---------------- Forest data (locked evaluation outputs) ----------------
a <- fread(file.path(BD, "main_ratio_vs_conventional_recomputed.csv"))
a[, detector_label := factor(DET[detector], levels = DET)]
a[, site_label := factor(SITE[site], levels = SITE)]
a[, stratum := paste(site, panel)]
ord_top_to_bottom <- c("Samsung LFT", "Ilsan LFT", "Samsung TFT", "Ilsan TFT", "Samsung CBC", "Ilsan CBC")
a[, stratum := factor(stratum, levels = rev(ord_top_to_bottom))]
a[, lab := lab3(delta)]

# ---- verification: forest values against Table 2 (skipped when MS is not a file) ----
chkA <- file.exists(MS); okA <- TRUE
if (chkA) {
  ms <- readLines(MS, encoding = "UTF-8")
  t2 <- table_rows(ms, "^\\[TTITLE\\] Table 2\\.")
  cat("\n=== Supplemental Figure 3 (forest) vs Table 2 ===\n")
  cur_det <- NA; n_rows <- 0
  for (ln in t2) {
    f <- cells(ln)
    if (length(f) == 1 && grepl("^\\*\\*.*\\*\\*$", f[1])) { cur_det <- names(DET)[DET == gsub("\\*", "", f[1])]; next }
    if (!(length(f) >= 4 && f[1] %in% SITE)) next
    st <- names(SITE)[SITE == f[1]]; pn <- f[2]
    r <- a[detector == cur_det & site == st & panel == pn]; stopifnot(nrow(r) == 1)
    au <- strsplit(f[3], " / ", fixed = TRUE)[[1]]
    want <- gsub("\\^a\\^", "", f[4]); got <- tab_ci(r$delta, r$lo6, r$hi6)
    auc_ok <- sprintf("%.3f", r$conventional) == au[1] && sprintf("%.3f", r$ratio_augmented) == au[2]
    # the 3-decimal label must be the 3-decimal rounding of the same number; a 5-decimal label must equal Table 2 exactly
    lab_ok <- if (grepl("0\\.0000", sprintf("%.4f", r$delta)) || nchar(gsub("\u2212", "", r$lab)) > 5)
      identical(r$lab, strsplit(want, " ", fixed = TRUE)[[1]][1]) else identical(r$lab, neg(sprintf("%.3f", r$delta)))
    ok <- identical(got, want) && auc_ok && lab_ok; okA <- okA && ok; n_rows <- n_rows + 1
    cat(sprintf("%-4s %-22s %-22s %-3s table=%-30s csv=%-30s label=%s\n", ifelse(ok, "OK", "DIFF"), DET[cur_det], f[1], pn, want, got, r$lab))
  }
  okA <- okA && n_rows == 12
} else cat("\nMS is not set: check against Table 2 skipped.\n")
cat("Samsung CBC rule delta (precise):", sprintf("%.7f", a[detector == "rule" & site == "Samsung" & panel == "CBC", delta]),
    "-> label", a[detector == "rule" & site == "Samsung" & panel == "CBC", lab], "\n")
stopifnot(!any(a$lab %in% c("0.000", "\u22120.000")))

# ---------------- Rank-band data ----------------
b <- fread(file.path(BD, "band_dose_response_combined.csv"))
b[detector != "Neural network", detector := "Rule-based delta check"]
b[, detector := factor(detector, levels = DET)]
b[, site_label := factor(SITE[site], levels = SITE)]
b[, panel_label := factor(fifelse(panel == "CBC", "CBC (10-ratio rank bands)", "LFT (10-ratio rank bands)"),
                          levels = c("CBC (10-ratio rank bands)", "LFT (10-ratio rank bands)"))]
lab_cbc <- c(top01_10 = "Ranks\n1\u201310", b21_30 = "Ranks\n21\u201330", b41_50 = "Ranks\n41\u201350", bottom10 = "Lowest 10\neligible")
lab_lft <- c(top01_10 = "Ranks\n1\u201310", b11_20 = "Ranks\n11\u201320", bottom10 = "Ranks\n19\u201328")
b[, band_label := fifelse(panel == "CBC", lab_cbc[band], lab_lft[band])]
b[, band_label := factor(band_label, levels = unique(c(unname(lab_cbc), unname(lab_lft))))]

# ---- verification: rank-band values against Supplemental Table 8 (skipped when SP is not a file) ----
chkB <- file.exists(SP); okB <- TRUE
if (chkB) {
  sp <- readLines(SP, encoding = "UTF-8")
  e8 <- table_rows(sp, "^\\[TTITLE\\] Supplemental Table 8\\.")
  e8 <- e8[grepl("^\\| (CBC|LFT) \\|", e8)]
  band_key <- c("Ranks 1\u201310" = "top01_10", "Ranks 11\u201320" = "b11_20", "Ranks 21\u201330" = "b21_30",
                "Ranks 41\u201350" = "b41_50", "Lowest 10 eligible" = "bottom10", "Ranks 19\u201328" = "bottom10")
  cat("\n=== Figure 3 (rank bands) vs Supplemental Table 8 ===\n")
  okB <- length(e8) == 14
  for (ln in e8) {
    f <- cells(ln)
    pn <- f[1]; st <- names(SITE)[SITE == f[2]]; bd <- band_key[[f[3]]]
    rn <- b[panel == pn & site == st & band == bd & detector == "Neural network"]
    rr <- b[panel == pn & site == st & band == bd & detector == "Rule-based delta check"]
    stopifnot(nrow(rn) == 1, nrow(rr) == 1)
    got_icc <- sprintf("%.2f", rn$icc_mean)
    got_nn <- tab_ci(rn$delta_auroc, rn$ci_lower, rn$ci_upper); got_r <- tab_ci(rr$delta_auroc, rr$ci_lower, rr$ci_upper)
    ok <- identical(got_icc, f[4]) && identical(got_nn, f[5]) && identical(got_r, f[6]); okB <- okB && ok
    cat(sprintf("%-4s %s %-22s %-18s ICC %s|%s NN %s|%s Rule %s|%s\n", ifelse(ok, "OK", "DIFF"), pn, f[2], f[3], f[4], got_icc, f[5], got_nn, f[6], got_r))
  }
} else cat("\nSP is not set: check against Supplemental Table 8 skipped.\n")
okC <- TRUE
cat("\nTop-band rows, forest csv vs band csv (must be identical):\n")
for (st in c("Samsung", "Ilsan")) for (pn in c("CBC", "LFT")) for (dt in names(DET)) {
  ra <- a[detector == dt & site == st & panel == pn]; rb <- b[panel == pn & site == st & band == "top01_10" & detector == DET[[dt]]]
  same <- isTRUE(all.equal(c(ra$delta, ra$lo6, ra$hi6), c(rb$delta_auroc, rb$ci_lower, rb$ci_upper), tolerance = 1e-9))
  okC <- okC && same
  cat(sprintf("  %-4s %-7s %s %-4s forest %.6f [%.6f, %.6f]  band %.6f [%.6f, %.6f]\n", ifelse(same, "OK", "DIFF"), st, pn, dt,
              ra$delta, ra$lo6, ra$hi6, rb$delta_auroc, rb$ci_lower, rb$ci_upper))
}
if (!(okA && okB && okC)) stop("Verification failed: figures not written.")

# ---------------- shared style ----------------
PT_SIZE <- 1.9; PT_STROKE <- 0.7
legend_guides <- guides(colour = guide_legend(order = 1, override.aes = list(shape = 15, size = 3.2, stroke = 0)),
                        shape = guide_legend(order = 2, override.aes = list(colour = "#3a3a3a", fill = "white", size = 2.2, stroke = 0.8)))
legend_theme <- theme(legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 8.6, colour = "#0b0b0b"),
                      legend.key.width = unit(0.9, "lines"), legend.spacing.x = unit(0.9, "lines"),
                      plot.background = element_rect(fill = "white", colour = NA))

# ---------------- Supplemental Figure 3: forest plot ----------------
pA <- ggplot(a, aes(x = delta, y = stratum, colour = detector_label, shape = site_label)) +
  geom_vline(xintercept = 0, colour = "#8f8e88", linewidth = 0.4) +
  geom_point(size = PT_SIZE, fill = "white", stroke = PT_STROKE) +
  geom_errorbar(aes(xmin = lo6, xmax = hi6), orientation = "y", width = 0.22, linewidth = 0.5) +
  # value labels with a borderless white backing so the zero line/gridlines do not cross the digits
  # (the 5-decimal "-0.00003" label sits on the zero line); vjust -0.45 places the text just above the point
  geom_label(aes(label = lab), vjust = -0.45, size = 2.5, colour = "#0b0b0b", family = "sans", show.legend = FALSE,
             fill = "white", border.colour = NA, linewidth = 0, label.r = unit(0, "lines"), label.padding = unit(0.04, "lines")) +
  facet_wrap(~detector_label, nrow = 1) +
  scale_colour_manual(values = pal, name = NULL, drop = FALSE) +
  scale_shape_manual(values = shp, name = NULL) +
  scale_x_continuous(limits = c(-0.006, 0.048), breaks = seq(0, 0.04, 0.01), labels = function(x) neg(sprintf("%.2f", x))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  labs(x = "\u0394AUROC (ratio-augmented minus conventional)", y = NULL) +
  theme_minimal(base_size = 9.5, base_family = "sans") +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#e1e0d9", linewidth = 0.3),
        axis.text = element_text(colour = "#52514e"), axis.text.y = element_text(size = 8.6, colour = "#0b0b0b"),
        axis.title.x = element_text(size = 8.6, colour = "#0b0b0b", margin = margin(t = 6)),
        strip.text = element_text(face = "bold", size = 10, colour = "#0b0b0b"),
        panel.spacing.x = unit(1.4, "lines"), plot.margin = margin(6, 10, 4, 6)) +
  legend_guides + legend_theme

# ---------------- Figure 3: rank-band plot ----------------
pd <- position_dodge(width = 0.45)
pB <- ggplot(b, aes(band_label, delta_auroc, colour = detector, shape = site_label, group = interaction(detector, site_label))) +
  geom_hline(yintercept = 0, colour = "#8f8e88", linewidth = 0.4) +
  geom_line(position = pd, linewidth = 0.3, alpha = 0.35) +
  geom_point(position = pd, size = PT_SIZE, fill = "white", stroke = PT_STROKE) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), position = pd, width = 0.18, linewidth = 0.5) +
  facet_wrap(~panel_label, scales = "free_x") +
  scale_colour_manual(values = pal, name = NULL) +
  scale_shape_manual(values = shp, name = NULL) +
  scale_y_continuous(limits = c(-0.01, 0.05), breaks = seq(-0.01, 0.05, 0.01), labels = function(x) neg(sprintf("%.2f", x))) +
  labs(x = "ICC rank band among eligible ratios", y = "\u0394AUROC (band-augmented minus conventional)") +
  theme_minimal(base_size = 9.5, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#e1e0d9", linewidth = 0.3),
        strip.text = element_text(face = "bold", size = 10, colour = "#0b0b0b"),
        axis.text.x = element_text(size = 8.2, colour = "#0b0b0b", lineheight = 0.95),
        axis.text.y = element_text(colour = "#52514e"),
        axis.title.y = element_text(size = 8.6, colour = "#0b0b0b", margin = margin(r = 8)),
        axis.title.x = element_text(size = 8.6, colour = "#0b0b0b", margin = margin(t = 6)),
        panel.spacing.x = unit(1.4, "lines"), plot.margin = margin(6, 10, 4, 6)) +
  legend_guides + legend_theme

# ---------------- write ----------------
W <- 7.5; H3 <- 4.9; HS3 <- 3.7   # inches
dir.create(OUT, showWarnings = FALSE)
ggsave(file.path(OUT, "Figure 3.pdf"), pB, width = W, height = H3, device = cairo_pdf)
ggsave(file.path(OUT, "Figure 3.png"), pB, width = W, height = H3, dpi = 300)
ggsave(file.path(OUT, "Supplemental Figure 3.pdf"), pA, width = W, height = HS3, device = cairo_pdf)
ggsave(file.path(OUT, "Supplemental Figure 3.png"), pA, width = W, height = HS3, dpi = 300)
status <- function(chk, ok) if (!chk) "not run" else if (ok) "ALL OK" else "DIFF"
cat("\nWritten to", OUT, ": Figure 3.pdf/.png, Supplemental Figure 3.pdf/.png. Verification: Table 2",
    status(chkA, okA), "| Supplemental Table 8", status(chkB, okB), "| top-band rows", status(TRUE, okC), "\n")
cat("Next: python pdf_to_tiff600.py (Figure 3.tif, 600 dpi, LZW).\n")
