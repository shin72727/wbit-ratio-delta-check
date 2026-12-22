# Seed roots: retrain conventional + ratio-augmented FNN for the LFT top-10 band (main
# configuration) and the ranks 11-20 band under 5 alternative seeds. The top-10 seed roots
# SEED_top10_{1001..5005} are the LFT networks of Supplemental Table 11A, reused in Supplemental
# Table 14; the ranks 11-20 seed roots are not used for a reported result.
# Shadow roots copy the validated parquets and change only seeds$fnn in the config.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages(library(jsonlite))
seeds <- c(1001L, 2002L, 3003L, 4004L, 5005L)
src <- list(top10 = "VALIDATE_top10", b11_20 = "LFT_b11_20")
for (band in names(src)) for (s in seeds) {
  root <- file.path(OUT, "roots", sprintf("SEED_%s_%d", band, s))
  dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
  for (tag in c("Samsung_LFT", "Ilsan_LFT")) {
    ok <- file.copy(file.path(OUT, "roots", src[[band]], "derived", "modeling", paste0(tag, "_paired.parquet")),
                    file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet")), overwrite = TRUE)
    stopifnot(ok)
  }
  cfg <- fromJSON(file.path(OUT, "roots", src[[band]], "config", "analysis_config.json"), simplifyVector = FALSE)
  cfg$seeds$fnn <- s
  write_json(cfg, file.path(root, "config", "analysis_config.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
  cat("root ready:", basename(root), "\n")
}
