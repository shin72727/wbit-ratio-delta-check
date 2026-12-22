source("<analysis root>/scripts/common.R")
suppressPackageStartupMessages({
  library(fst)
  library(digest)
})

cfg <- load_config()
root <- analysis_root()
ensure_dirs(file.path(root, "outputs", "manifests"), file.path(root, "logs"))
log_file <- file.path(root, "logs", "00_inventory.log")
if (file.exists(log_file)) stop("Inventory log already exists; refusing to overwrite")

rows <- list()
for (panel in names(cfg$panels)) {
  dict <- panel_dictionary(cfg, panel)
  fwrite(dict, file.path(root, "config", paste0("analyte_dictionary_", panel, ".csv")))
  for (site in names(cfg$sites)) {
    rel <- cfg$panels[[panel]]$source_files[[site]]
    path <- normalizePath(file.path(input_root(), rel), winslash = "/", mustWork = TRUE)
    log_line("Hashing ", site, " ", panel, ": ", path, log_file = log_file)
    meta <- metadata_fst(path)
    info <- file.info(path)
    rows[[paste(site, panel)]] <- data.table(
      site = site,
      panel = panel,
      source_path = path,
      bytes = as.numeric(info$size),
      modified_utc = format(info$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      fst_rows = as.numeric(meta[["nrOfRows"]]),
      fst_columns = length(meta[["columnNames"]]),
      sha256 = digest(path, algo = "sha256", file = TRUE, serialize = FALSE)
    )
  }
}

manifest <- rbindlist(rows)
fwrite(manifest, file.path(root, "outputs", "manifests", "source_files.csv"))
write_json(manifest, file.path(root, "outputs", "manifests", "source_files.json"),
           dataframe = "rows", pretty = TRUE, auto_unbox = TRUE)

pkg_names <- c("R", "fst", "data.table", "DBI", "duckdb", "jsonlite",
               "digest", "pROC", "psych", "caret")
pkg_versions <- data.table(
  package = pkg_names,
  version = vapply(pkg_names, function(p) {
    if (p == "R") return(as.character(getRversion()))
    if (!requireNamespace(p, quietly = TRUE)) return(NA_character_)
    as.character(packageVersion(p))
  }, character(1))
)
fwrite(pkg_versions, file.path(root, "outputs", "manifests", "r_packages.csv"))
writeLines(capture.output(sessionInfo()),
           file.path(root, "outputs", "manifests", "r_session_info.txt"))
log_line("Inventory complete: ", nrow(manifest), " immutable source files", log_file = log_file)

