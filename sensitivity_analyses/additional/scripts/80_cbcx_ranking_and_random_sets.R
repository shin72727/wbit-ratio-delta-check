# CBC without the red-cell indices (specification: ../README.md, analysis A10,
# set before the analysis was run). Stage 1: ratio ranking among the 11 non-index analytes and the
# random ratio sets. Uses only the locked training-set ICC ranking files (no outcome data).
# Outputs: results/cbcx_ratio_ranking.csv, results/cbcx_random_sets.csv.
# Reads the locked workspace READ-ONLY; writes only under additional_analyses.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
INDEX <- c("a11", "a12", "a13")            # MCV, MCH, MCHC
IDX3 <- c("lr__a02__a14", "lr__a01__a14", "lr__a01__a02")  # HCT/RBC, HB/RBC, HB/HCT
RAND_SEED <- 20261129L; N_RAND <- 200L; N_RAND_NN <- 20L; K <- 10L
out_rank <- file.path(AW, "results", "cbcx_ratio_ranking.csv")
out_rand <- file.path(AW, "results", "cbcx_random_sets.csv")
stopifnot(!file.exists(out_rank), !file.exists(out_rand))

rank_rows <- list(); rankings <- list()
for (site in c("Samsung", "Ilsan")) {
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(site, "_CBC_icc.csv")), encoding = "UTF-8")
  stopifnot(nrow(r) == 91L)
  e_all <- r[eligible == TRUE][order(-icc, feature_id)]
  stopifnot(all(e_all$rank_eligible == seq_len(nrow(e_all))))   # same ordering rule as the locked ranking
  sub <- r[!(numerator_id %in% INDEX) & !(denominator_id %in% INDEX)]
  stopifnot(nrow(sub) == 55L)
  e <- sub[eligible == TRUE][order(-icc, feature_id)]
  e[, rank11 := seq_len(.N)]
  stopifnot(all(IDX3 %in% e$feature_id), !anyDuplicated(e$icc))
  rankings[[site]] <- e
  rank_rows[[site]] <- e[, .(site, rank11, feature_id, numerator_id, denominator_id, numerator, denominator,
                             icc, positive_fraction, locked_rank_eligible = rank_eligible,
                             in_icc10 = rank11 <= K, in_idx3 = feature_id %in% IDX3)]
  cat(sprintf("%s: %d eligible ratios among the 11 non-index analytes; index-equivalent ratios at ranks %s\n",
              site, nrow(e), paste(e[feature_id %in% IDX3, rank11], collapse = ", ")))
}
fwrite(rbindlist(rank_rows), out_rank)

stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
set.seed(RAND_SEED)
rand_rows <- list()
for (site in c("Samsung", "Ilsan")) for (k in seq_len(N_RAND)) {
  e <- rankings[[site]]
  r <- sample(nrow(e), K)
  rs <- sort(r)
  rand_rows[[length(rand_rows) + 1L]] <- data.table(
    site = site, k = k, ranks = paste(rs, collapse = ";"), ranks_draw_order = paste(r, collapse = ";"),
    feature_ids = paste(e$feature_id[rs], collapse = ";"),
    identical_to_icc10 = setequal(rs, seq_len(K)), n_overlap_icc10 = sum(rs <= K),
    n_idx3 = sum(e$feature_id[rs] %in% IDX3), mean_icc = mean(e$icc[rs]), used_for_nn = k <= N_RAND_NN)
}
rand <- rbindlist(rand_rows)
fwrite(rand, out_rand)
cat(sprintf("random sets: %d rows; identical to ICC10: %d; duplicated within site: %d\n", nrow(rand),
            sum(rand$identical_to_icc10), sum(duplicated(rand[, .(site, ranks)]))))
