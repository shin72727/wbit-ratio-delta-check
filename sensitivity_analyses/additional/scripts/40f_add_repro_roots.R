# Reproducibility roots (quality control, decided before any NODEPT or enriched model was trained;
# not an analysis of the plan). Every NODEPT analysis root (A7) and every enriched root (A8c) is
# trained a second time in a separate process from the same data and the same byte-identical
# locked config; the second-run roots and run groups carry the suffix _R2. Run 1 is the analysis
# result; run 2 only quantifies run-to-run reproducibility.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
cfg_path <- file.path(LOCKED, "config", "analysis_config.json")
cfg <- fromJSON(cfg_path, simplifyVector = FALSE)
add_r2 <- function(root_dir, base_group, new_group, glob_fun) {
  mf <- file.path(AW, root_dir, "manifest.csv"); ef <- file.path(AW, root_dir, "expected_predictors.csv")
  man <- fread(mf, colClasses = "character"); ex <- fread(ef, colClasses = "character")
  man <- man[!run_group %in% new_group]; ex <- ex[!grepl("_R2$", root_name)]
  base <- man[run_group == base_group]
  stopifnot(nrow(base) > 0L)
  new <- copy(base)
  new[, `:=`(root_name = paste0(root_name, "_R2"), run_group = new_group)]
  new[, paired_glob := mapply(glob_fun, base$paired_glob, base$root_path, base$panel)]
  new[, root_path := normalizePath(file.path(AW, root_dir, root_name), winslash = "/", mustWork = FALSE)]
  for (i in seq_len(nrow(new))) {
    dir.create(file.path(new$root_path[i], "config"), recursive = TRUE, showWarnings = FALSE)
    dst <- file.path(new$root_path[i], "config", "analysis_config.json")
    stopifnot(file.copy(cfg_path, dst, overwrite = TRUE))
    if (unname(tools::md5sum(dst)) != unname(tools::md5sum(cfg_path)) ||
        !identical(fromJSON(dst, simplifyVector = FALSE), cfg)) stop("config copy differs: ", dst)
  }
  ex2 <- ex[root_name %in% base$root_name]
  ex2[, root_name := paste0(root_name, "_R2")]
  fwrite(rbind(man, new), mf); fwrite(rbind(ex, ex2), ef)
  cat(root_dir, ": added", nrow(new), "run-2 roots:", paste(new$root_name, collapse = ", "), "\n")
}
add_r2("roots_transport", "NODEPT", "NODEPT_R2", function(g, rp, pn) g)
add_r2("roots_enriched", "ENR", "ENR_R2",
       function(g, rp, pn) paste0(rp, "/derived/modeling/*_", pn, "_paired.parquet"))
