# Common bootstrap weights for the input-importance analysis (A9) and CBC without the red-cell indices (A10).
# Exports the 2,000 common bootstrap weight matrices of all six site-panels so that the Python scripts
# 71 and 84 use exactly the draws of the locked evaluator (gate G0 in both scripts checks this).
# Output: results/imp_draws/<site>_<panel>_W.bin (int32, row-major: replicate x pair block) and dims.csv.
# Reads the locked workspace READ-ONLY; writes only under additional_analyses.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
source(file.path(AW, "scripts", "common_draws.R"))
OUT <- file.path(AW, "results", "imp_draws")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
bc <- locked_block_counts()
W <- common_draws(needed = STRATUM_ORDER$tag, block_counts = bc)
dims <- list()
for (tag in STRATUM_ORDER$tag) {
  m <- W[[tag]]
  stopifnot(nrow(m) == BOOT_REPS, ncol(m) == bc[[tag]], all(rowSums(m) == bc[[tag]]))
  con <- file(file.path(OUT, paste0(tag, "_W.bin")), "wb")
  writeBin(as.integer(t(m)), con, size = 4L, endian = "little")
  close(con)
  dims[[tag]] <- data.table(tag = tag, replicates = nrow(m), blocks = ncol(m),
                            first_row_checksum = sum(m[1L, ] * seq_len(ncol(m))),
                            last_row_checksum = sum(m[nrow(m), ] * seq_len(ncol(m))))
  cat(sprintf("%s: %d x %d written\n", tag, nrow(m), ncol(m)))
}
fwrite(rbindlist(dims), file.path(OUT, "dims.csv"))
