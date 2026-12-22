# Figure 2: cross-institution concordance of within-person stability rankings, slope charts of
# core analytes and log-ratios together (A, CBC; B, LFT), on the LOCKED analysis data.
# Output: Figure 2.pdf (vector) and .svg. The PNG (300 dpi) and TIFF (600 dpi) are rendered from the
# PDF by pdf_to_tiff600.py (python pdf_to_tiff600.py --png "Figure 2"; python pdf_to_tiff600.py
# "Figure 2"). geom_text_repel() places the panel labels without a fixed seed, so a rerun can move
# the CBC labels slightly; data, lines and ranks are unaffected.
#
# Single-analyte ICCs are computed here under the exact conditions of
# scripts/02_split_and_rank.R: training visits (daily_visits dedup,
# patient-level salted-hash split), log scale (positive values only), and the
# verbatim icc_from_vector() one-way ICC(1,1) estimator. Everything is read
# READ-ONLY from derived parquet files; no locked artefact is touched.

source("<analysis root>/scripts/common.R")
root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb)
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel); library(patchwork)
})

cfg <- load_config()
out_dir <- "<local output folder>"  # local folder outside this repository; set before running
fr <- file.path(root, "outputs", "feature_rankings")

## ---- icc_from_vector: copied VERBATIM from scripts/02_split_and_rank.R ----
icc_from_vector <- function(x, group_id) {
  ok <- is.finite(x)
  if (!any(ok)) return(list(icc = NA_real_, observations = 0L, repeated_patients = 0L,
                            total_patients = 0L))
  dt <- data.table(g = group_id[ok], x = x[ok])
  agg <- dt[, .(n = .N, s = sum(x), ss = sum(x * x)), by = g]
  total_patients <- nrow(agg)
  agg <- agg[n >= 2]
  m <- nrow(agg)
  if (m < 2L) return(list(icc = NA_real_, observations = sum(agg$n),
                          repeated_patients = m, total_patients = total_patients))
  N <- sum(agg$n)
  grand <- sum(agg$s) / N
  group_mean <- agg$s / agg$n
  ss_between <- sum(agg$n * (group_mean - grand)^2)
  ss_within <- sum(pmax(agg$ss - (agg$s^2 / agg$n), 0))
  ms_between <- ss_between / (m - 1)
  ms_within <- ss_within / (N - m)
  k0 <- (N - sum(agg$n^2) / N) / (m - 1)
  denominator <- ms_between + (k0 - 1) * ms_within
  icc <- if (is.finite(denominator) && denominator != 0) {
    (ms_between - ms_within) / denominator
  } else NA_real_
  list(icc = icc, observations = N, repeated_patients = m,
       total_patients = total_patients)
}

## ---- read-only duckdb over the derived parquet files ----
con <- dbConnect(duckdb())  # fresh in-memory DB; parquet inputs opened read-only
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

visit_parquet <- function(site, panel) {
  normalizePath(file.path(root, "derived", "visits",
                          paste0(site, "_", panel, "_visits.parquet")),
                winslash = "/", mustWork = TRUE)
}
splits_parquet <- normalizePath(file.path(root, "derived", "patient_splits.parquet"),
                                winslash = "/", mustWork = TRUE)

analyte_icc <- function(site, panel) {
  dict <- panel_dictionary(cfg, panel)
  analyte_cols <- dict$analyte_id
  # daily_visits dedup + training-split join, mirroring 02_split_and_rank.R
  q <- paste0(
    "WITH daily AS (",
    "  SELECT * EXCLUDE(daily_row) FROM (",
    "    SELECT *, row_number() OVER (PARTITION BY site,panel,patient_key,collection_date ",
    "      ORDER BY collection_ts,barcode_key) AS daily_row ",
    "    FROM read_parquet(", sql_string(visit_parquet(site, panel)), ")",
    "  ) WHERE daily_row=1",
    ") ",
    "SELECT d.patient_key,d.collection_ts,", paste(analyte_cols, collapse = ","),
    " FROM daily d JOIN read_parquet(", sql_string(splits_parquet), ") s ",
    " ON d.site=s.site AND d.patient_key=s.patient_key ",
    " WHERE s.split='train' ORDER BY d.patient_key,d.collection_ts,d.barcode_key"
  )
  d <- as.data.table(dbGetQuery(con, q))
  stopifnot(nrow(d) > 0)
  group_id <- rleid(d$patient_key)
  X <- as.matrix(d[, ..analyte_cols]); storage.mode(X) <- "double"
  out <- lapply(seq_along(analyte_cols), function(i) {
    positive <- is.finite(X[, i]) & X[, i] > 0
    x <- rep(NA_real_, nrow(X))
    x[positive] <- log(X[positive, i])
    z <- icc_from_vector(x, group_id)
    data.table(site = site, panel = panel,
               feature_id = paste0("an__", analyte_cols[i]),
               label = en_label(dict$analyte[i]), kind = "analyte",
               positive_fraction = mean(positive), icc = z$icc,
               observations = z$observations,
               repeated_patients = z$repeated_patients)
  })
  rbindlist(out)
}

## ---- assemble joint (analyte + log-ratio) rankings per site & panel ----
en_label <- function(x) gsub("Neutrophil(절대치)", "Neutrophil (absolute)", x, fixed = TRUE)

load_ratios <- function(site, panel) {
  r <- fread(file.path(fr, paste0(site, "_", panel, "_icc.csv")))
  # some CBC ratios are ineligible for selection (completeness below threshold);
  # they stay in the display ranking (pure ICC order) but must not be selected
  sel <- fread(file.path(fr, paste0(site, "_", panel, "_selected.csv")))$feature_id
  stopifnot(all(sel %in% r[eligible == TRUE, feature_id]))
  r[, .(site = site, panel = panel, feature_id,
        label = en_label(paste0(numerator, "/", denominator)),
        kind = "ratio", icc)]
}

joint <- list(); analyte_tables <- list()
for (site in c("Samsung", "Ilsan")) {
  for (panel in c("CBC", "LFT")) {
    a <- analyte_icc(site, panel)
    analyte_tables[[paste(site, panel)]] <- a
    j <- rbind(a[, .(site, panel, feature_id, label, kind, icc)],
               load_ratios(site, panel))
    setorder(j, -icc)
    j[, rank := seq_len(.N)]
    joint[[paste(site, panel)]] <- j
    cat(sprintf("%s %s: %d analytes + %d ratios = %d features\n",
                site, panel, sum(j$kind == "analyte"), sum(j$kind == "ratio"), nrow(j)))
  }
}

fwrite(rbindlist(analyte_tables), file.path(out_dir, "analyte_icc_training_only.csv"))

## ---- concordance of the JOINT rankings (for the figure caption) ----
cat("\n=== Cross-site concordance, joint analyte+ratio rankings ===\n")
conc_rows <- list()
for (panel in c("CBC", "LFT")) {
  m <- merge(joint[[paste("Samsung", panel)]][, .(feature_id, rank_s = rank)],
             joint[[paste("Ilsan", panel)]][, .(feature_id, rank_i = rank)],
             by = "feature_id")
  st <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "spearman", exact = FALSE))
  kt <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "kendall", exact = FALSE))
  cat(sprintf("%s: n=%d features | Spearman rho=%.3f (p=%.2e) | Kendall tau=%.3f (p=%.2e)\n",
              panel, nrow(m), st$estimate, st$p.value, kt$estimate, kt$p.value))
  conc_rows[[panel]] <- data.table(panel = panel, n_features = nrow(m),
                                   spearman_rho = round(st$estimate, 3),
                                   kendall_tau = round(kt$estimate, 3))
}
fwrite(rbindlist(conc_rows), file.path(out_dir, "joint_concordance.csv"))

## ---- slope charts ----
make_slope <- function(panel, core_label, title) {
  sel <- fread(file.path(fr, paste0("Samsung_", panel, "_selected.csv")))$feature_id
  m <- merge(joint[[paste("Samsung", panel)]][, .(feature_id, label, kind, Samsung_Rank = rank)],
             joint[[paste("Ilsan", panel)]][, .(feature_id, Ilsan_Rank = rank)],
             by = "feature_id")
  y_max <- nrow(m)

  highlight_data <- m %>%
    mutate(
      highlight_category = case_when(
        kind == "analyte" ~ core_label,
        feature_id %in% sel ~ "Top-10 selected log-ratios",
        TRUE ~ "Other"
      ),
      feature_label = ifelse(highlight_category != "Other", label, "")
    )

  slope_data <- highlight_data %>%
    pivot_longer(cols = c(Samsung_Rank, Ilsan_Rank), names_to = "Dataset", values_to = "Rank") %>%
    mutate(
      Dataset = factor(Dataset, levels = c("Samsung_Rank", "Ilsan_Rank"),
                       labels = c("Samsung Medical Center", "Ilsan Paik Hospital")),
      line_thickness = case_when(
        highlight_category == core_label ~ 2.5,
        highlight_category == "Top-10 selected log-ratios" ~ 2.0,
        TRUE ~ 0.3
      ),
      line_alpha = ifelse(highlight_category == "Other", 0.3, 0.9)
    )

  color_palette <- setNames(c("#df8f44", "#374e55", "grey75"),
                            c("Top-10 selected log-ratios", core_label, "Other"))
  brk <- if (y_max > 70) 10 else 5

  ggplot(slope_data, aes(x = Dataset, y = Rank, group = feature_id)) +
    geom_hline(yintercept = seq(brk, y_max - 1, brk), color = "grey95", linewidth = 0.3) +
    geom_line(data = ~ filter(.x, highlight_category == "Other"),
              aes(alpha = line_alpha), color = "grey80", linewidth = 0.3) +
    geom_line(data = ~ filter(.x, highlight_category != "Other"),
              aes(color = highlight_category, linewidth = line_thickness, alpha = line_alpha)) +
    geom_point(data = ~ filter(.x, highlight_category != "Other"),
               aes(color = highlight_category, size = line_thickness),
               alpha = 0.9, stroke = 1, fill = "white", shape = 21) +
    geom_text(data = ~ filter(.x, highlight_category != "Other", Dataset == "Samsung Medical Center"),
              aes(label = Rank, color = highlight_category),
              hjust = 2, size = 2.5, fontface = "bold", show.legend = FALSE) +
    geom_text(data = ~ filter(.x, highlight_category != "Other", Dataset == "Ilsan Paik Hospital"),
              aes(label = Rank, color = highlight_category),
              hjust = -1, size = 2.5, fontface = "bold", show.legend = FALSE) +
    geom_text_repel(data = ~ filter(.x, Dataset == "Samsung Medical Center", feature_label != ""),
                    aes(label = feature_label, color = highlight_category),
                    hjust = 1.1, size = 3, fontface = "bold",
                    direction = "y", nudge_x = -0.3, show.legend = FALSE,
                    segment.color = "grey60", segment.size = 0.3,
                    min.segment.length = 0.1, max.overlaps = 30) +
    scale_color_manual(values = color_palette, name = "Feature category") +
    scale_linewidth_identity() +
    scale_size_identity() +
    scale_alpha_identity() +
    scale_y_reverse(breaks = seq(0, y_max, brk), limits = c(y_max + 1, 0), expand = c(0.02, 0)) +
    scale_x_discrete(expand = c(0.1, 0.1)) +
    labs(title = title, x = "",
         y = "Stability rank (training-only ICC of log-scale feature; lower is better)",
         color = "Feature category") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 15, face = "bold", margin = margin(b = 10)),
      axis.title.y = element_text(size = 11, margin = margin(r = 10)),
      axis.text.x = element_text(size = 12, face = "bold", color = "grey20"),
      axis.text.y = element_text(size = 10),
      legend.position = "bottom",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      legend.box.margin = margin(t = 15),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    ) +
    coord_cartesian(xlim = c(0.6, 2.4)) +
    guides(color = guide_legend(
      override.aes = list(linewidth = 3, alpha = 1, stroke = 0),
      nrow = 1, title.position = "top", label.position = "bottom",
      keywidth = unit(1.5, "cm"), keyheight = unit(0.5, "cm")
    ))
}

slope_cbc <- make_slope("CBC", "Core CBC analytes",
                        "Cross-institution stability of CBC feature rankings")
slope_lft <- make_slope("LFT", "Core LFT analytes",
                        "Cross-institution stability of LFT feature rankings")
combined <- (slope_cbc + slope_lft) + plot_annotation(tag_levels = "A")

ggsave(file.path(out_dir, "Figure 2.pdf"), combined,
       width = 16, height = 9, dpi = 300, device = cairo_pdf)
ggsave(file.path(out_dir, "Figure 2.svg"), combined,
       width = 16, height = 9, device = svglite::svglite)

## ---- console output: ranks of the core analytes and the selected ratios ----
for (panel in c("CBC", "LFT")) {
  cat(sprintf("\n=== %s joint ranking (analytes + Samsung-selected ratios) ===\n", panel))
  m <- merge(joint[[paste("Samsung", panel)]][, .(feature_id, label, kind, rank_s = rank, icc_s = icc)],
             joint[[paste("Ilsan", panel)]][, .(feature_id, rank_i = rank, icc_i = icc)],
             by = "feature_id")
  sel <- fread(file.path(fr, paste0("Samsung_", panel, "_selected.csv")))$feature_id
  show <- m[kind == "analyte" | feature_id %in% sel]
  setorder(show, rank_s)
  print(as.data.frame(show[, .(label, kind, rank_s, icc_s = round(icc_s, 3),
                               rank_i, icc_i = round(icc_i, 3))]), row.names = FALSE)
}
cat("\nFigure 2 written.\n")
