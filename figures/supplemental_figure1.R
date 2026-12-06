# Supplemental Figure 1: delta AUROC across finer bands of 5 ratios (CBC and LFT panels), drawn from
# the stored band results lft5_dose_ci.csv (rank_bands/08_lft5_eval.R) and cbc5_dose_ci.csv
# (rank_bands/10_cbc5_eval.R) in the band-analysis folder. PDF and 300-dpi PNG.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
FIG <- "<local figure folder>"  # local folder outside this repository; set before running
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

lft5 <- fread(file.path(OUT, "lft5_dose_ci.csv")); lft5[, panel := "LFT"]
cbc5 <- fread(file.path(OUT, "cbc5_dose_ci.csv")); cbc5[, panel := "CBC"]
keep_cols <- c("site", "panel", "detector", "band", "icc_mean",
               "delta_point", "ci_lower", "ci_upper")
d <- rbind(cbc5[, ..keep_cols], lft5[, ..keep_cols])
band_lab <- c(top01_05 = "Top 1\u20135", r11_15 = "Ranks 11\u201315",
              r21_25 = "Ranks 21\u201325", r41_45 = "Ranks 41\u201345",
              low5 = "Lowest 5")
d[, band_label := factor(band_lab[band], levels = unname(band_lab))]
d[, detector_label := factor(fifelse(detector == "fnn", "Neural network",
                                     "Rule-based delta check"),
                             levels = c("Neural network",
                                        "Rule-based delta check"))]
d[, site_label := fifelse(site == "Samsung", "Samsung Medical Center",
                          "Ilsan Paik Hospital")]
d[, panel_label := factor(fifelse(panel == "CBC",
                                  "CBC (91 ratios; bands of 5)",
                                  "LFT (28 ratios; bands of 5)"))]
pal <- c("Neural network" = "#2a78d6",
         "Rule-based delta check" = "#df8f44")
pd <- position_dodge(width = 0.45)
p <- ggplot(d, aes(band_label, delta_point, colour = detector_label,
                   shape = site_label,
                   group = interaction(detector_label, site_label))) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_line(position = pd, linewidth = 0.5, alpha = 0.5) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), position = pd,
                width = 0.18, linewidth = 0.5, alpha = 0.95) +
  geom_point(position = pd, size = 2.4, fill = "white", stroke = 1.15) +
  facet_wrap(~panel_label, scales = "free_x") +
  scale_colour_manual(values = pal, name = NULL) +
  scale_shape_manual(values = c("Samsung Medical Center" = 21,
                                "Ilsan Paik Hospital" = 24), name = NULL) +
  scale_y_continuous(labels = function(x) sprintf("%.2f", x),
                     breaks = seq(-0.01, 0.04, 0.01)) +
  labs(x = "ICC rank band of the five added ratios (training-only ranking, per site)",
       y = "\u0394AUROC, band-augmented \u2212 conventional\n(paired bootstrap 95% CI)") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.box = "horizontal",
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_text(size = 8.7, colour = "grey15"),
        plot.background = element_rect(fill = "white", colour = NA),
        axis.title.y = element_text(margin = margin(r = 8)),
        axis.title.x = element_text(margin = margin(t = 6)))
ggsave(file.path(FIG, "Supplemental Figure 1.pdf"), p,
       width = 8.2, height = 4.4, dpi = 300, device = cairo_pdf)
ggsave(file.path(FIG, "Supplemental Figure 1.png"), p,
       width = 8.2, height = 4.4, dpi = 300)
cat("Supplemental Figure 1 written (pdf + png).\n")
