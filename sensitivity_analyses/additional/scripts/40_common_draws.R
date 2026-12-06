# Common bootstrap draws for the A7 (cross-site) and A8c (enriched NN) evaluations.
# Regenerated exactly as in the locked
# scripts/06_evaluate.R (bootstrap_stratum_weighted) and band_dose/03_bootstrap_rule.R:
#   set.seed(20260901); strata consumed in the order Ilsan CBC, Ilsan LFT, Ilsan TFT,
#   Samsung CBC, Samsung LFT, Samsung TFT; per stratum 2,000 replicates of
#   w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc), bc = test_pair_blocks.
# Strata not needed are still consumed (RNG only), never skipped.
# Returns a named list of integer matrices (2000 x bc; row = draw, column = pair block in the
# locked evaluator order: test records ordered by pair_id, record_id; block index = running
# count of pair_id changes).
DRAW_ORDER <- c("Ilsan_CBC", "Ilsan_LFT", "Ilsan_TFT", "Samsung_CBC", "Samsung_LFT", "Samsung_TFT")

make_common_draws <- function(needed, test_blocks, seed = 20260901L, replicates = 2000L) {
  stopifnot(all(needed %in% DRAW_ORDER))
  if (!identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection"))) {
    stop("RNGkind differs from the locked evaluator")
  }
  set.seed(seed)
  out <- list()
  for (tag in DRAW_ORDER) {
    st <- sub("_.*$", "", tag); pn <- sub("^.*_", "", tag)
    bc <- test_blocks$test_pair_blocks[test_blocks$site == st & test_blocks$panel == pn]
    stopifnot(length(bc) == 1L, bc > 0L)
    if (tag %in% needed) {
      W <- matrix(0L, nrow = replicates, ncol = bc)
      for (r in seq_len(replicates)) {
        W[r, ] <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
      }
      out[[tag]] <- W
    } else {
      for (r in seq_len(replicates)) invisible(sample.int(bc, bc, replace = TRUE))
    }
  }
  out
}
