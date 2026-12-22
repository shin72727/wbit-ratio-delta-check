# Supplemental Table 6: between-site concordance of the training-set ICC rankings of the log ratios
# (Spearman rho, Kendall tau, overlap of the top 10), from the locked training-only ICC rankings
# (canonical unordered log-ratios; outputs/feature_rankings/*_icc.csv, also in this repository).
# Output: icc_ranking_concordance.csv (copy in tables/results/).
suppressPackageStartupMessages(library(dplyr))
fr <- "<analysis root>/outputs/feature_rankings"
out_dir <- "<local output folder>"  # local folder outside this repository; set before running

load_panel <- function(panel) {
  s <- read.csv(file.path(fr, paste0("Samsung_", panel, "_icc.csv")))
  i <- read.csv(file.path(fr, paste0("Ilsan_", panel, "_icc.csv")))
  lab <- function(d) paste0(d$numerator, "/", d$denominator)
  s <- s %>% mutate(label = lab(s)) %>% arrange(desc(icc)) %>% mutate(rank_s = row_number()) %>%
    select(feature_id, label, icc_s = icc, rank_s)
  i <- i %>% mutate(label = lab(i)) %>% arrange(desc(icc)) %>% mutate(rank_i = row_number()) %>%
    select(feature_id, icc_i = icc, rank_i)
  inner_join(s, i, by = "feature_id")
}

cat("=== Cross-site concordance of training-only log-ratio ICC rankings ===\n")
panels <- list()
for (p in c("CBC", "LFT", "TFT")) {
  m <- load_panel(p)
  panels[[p]] <- m
  st <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "spearman", exact = FALSE))
  kt <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "kendall", exact = FALSE))
  top_s <- m %>% filter(rank_s <= 10) %>% pull(feature_id)
  top_i <- m %>% filter(rank_i <= 10) %>% pull(feature_id)
  cat(sprintf("%s: n=%d ratios | Spearman rho=%.3f (p=%.2e) | Kendall tau=%.3f (p=%.2e) | top-10 overlap=%d/10\n",
              p, nrow(m), st$estimate, st$p.value, kt$estimate, kt$p.value,
              length(intersect(top_s, top_i))))
}

# concordance CSV (Supplemental Table 6)
conc <- do.call(rbind, lapply(names(panels), function(p) {
  m <- panels[[p]]
  st <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "spearman", exact = FALSE))
  kt <- suppressWarnings(cor.test(m$rank_s, m$rank_i, method = "kendall", exact = FALSE))
  data.frame(panel = p, n_ratios = nrow(m), spearman_rho = round(st$estimate, 3),
             spearman_p = signif(st$p.value, 3), kendall_tau = round(kt$estimate, 3),
             kendall_p = signif(kt$p.value, 3),
             top10_overlap = length(intersect(m$feature_id[m$rank_s <= 10], m$feature_id[m$rank_i <= 10])))
}))
write.csv(conc, file.path(out_dir, "icc_ranking_concordance.csv"), row.names = FALSE)
cat("\nConcordance CSV written.\n")
