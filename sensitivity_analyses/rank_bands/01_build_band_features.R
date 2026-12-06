# ICC-band dose-response, stage 1: rebuild ratio delta features for arbitrary
# ICC-rank bands on the LOCKED index pairs, validate the reconstruction against
# the stored top-10 features, write shadow modeling parquets (for FNN reuse of
# the locked 05 trainer), and score the training-free simple rule per band.
#
# Everything reads the locked workspace READ-ONLY; all outputs land under
# <rank-band folder>/.
#
# Reconstruction identity: for control records (donor == recipient),
#   conv__a = current(recipient) - previous(recipient)
# so previous(recipient) = current(recipient) - conv__a, recoverable exactly.
# Any band log-ratio delta is then
#   [ln cur_num(source) - ln cur_den(source)] - [ln prev_num - ln prev_den].
# Validation gates: (A) reconstructed conv deltas match stored conv__ on
# simulated rows; (B) reconstructed top-10 ratio deltas match stored
# ratio_conv__ columns; (C) rule score of reconstructed top-10 matches the
# locked rule ratio_augmented prediction scores.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                simplifyVector = FALSE)
analysis_id <- as.character(cfg$analysis_id)
dir.create(file.path(OUT, "roots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "rule"), showWarnings = FALSE)

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")

panel_analytes <- function(panel) {
  n <- length(cfg$panels[[panel]]$analytes)
  sprintf("a%02d", seq_len(n))
}

## ---- band definitions from the locked eligible ICC rankings ----
band_def <- function(site, panel) {
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings",
                       paste0(site, "_", panel, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]
  e[, rank_eligible2 := seq_len(.N)]
  if ("rank_eligible" %in% names(e) &&
      !all(e$rank_eligible == e$rank_eligible2)) {
    stop(site, "-", panel, ": recomputed eligible ranking disagrees with locked")
  }
  nE <- nrow(e)
  bands <- if (panel == "CBC") {
    list(top01_10 = 1:10, b21_30 = 21:30, b41_50 = 41:50,
         bottom10 = (nE - 9):nE)
  } else {
    list(top01_10 = 1:10, b11_20 = 11:20, bottom10 = (nE - 9):nE)
  }
  rbindlist(lapply(names(bands), function(b) {
    e[bands[[b]], .(site = site, panel = panel, band = b,
                    rank_eligible = rank_eligible2, feature_id,
                    numerator_id, denominator_id, icc)]
  }))
}

defs <- rbindlist(lapply(c("Samsung", "Ilsan"), function(s)
  rbindlist(lapply(c("CBC", "LFT"), function(p) band_def(s, p)))))
fwrite(defs, file.path(OUT, "bands_definition.csv"))
cat("Band definitions written; eligible counts:\n")
print(defs[, .(n_ratios = uniqueN(feature_id)), by = .(site, panel)])

validation_rows <- list(); impute_rows <- list()

for (site in c("Samsung", "Ilsan")) for (panel in c("CBC", "LFT")) {
  tag <- paste(site, panel, sep = "_")
  analytes <- panel_analytes(panel)
  visits <- normalizePath(file.path(LOCKED, "derived", "visits",
                                    paste0(tag, "_visits.parquet")), winslash = "/")
  paired <- normalizePath(file.path(LOCKED, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")), winslash = "/")
  s_ <- site; p_ <- panel
  d <- defs[site == s_ & panel == p_]
  stopifnot(nrow(d) > 0, all(d$site == s_), all(d$panel == p_))

  ## events: daily-dedup visits with recomputed index_event_id + raw analytes
  dbExecute(con, "DROP TABLE IF EXISTS events")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE events AS SELECT ",
    "sha256(", sqlq(paste0(analysis_id, "|analysis-event|")),
    "||site||'|'||panel||'|'||patient_key||'|'||barcode_key||'|'||",
    "CAST(collection_date AS VARCHAR)) event_id,",
    paste0("CAST(", analytes, " AS DOUBLE) AS cur__", analytes, collapse = ","),
    " FROM (SELECT * EXCLUDE(daily_row) FROM (",
    "SELECT *,row_number() OVER (PARTITION BY site,panel,patient_key,collection_date ",
    "ORDER BY collection_ts,barcode_key) daily_row FROM read_parquet(", sqlq(visits),
    ") WHERE site=", sqlq(site), " AND panel=", sqlq(panel), ") WHERE daily_row=1)"
  ))

  ## paired records + donor current + recovered recipient previous
  dbExecute(con, "DROP TABLE IF EXISTS prevs")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE prevs AS SELECT p.recipient_event_id,",
    paste0("e.cur__", analytes, "-p.conv__", analytes, " AS prev__", analytes,
           collapse = ","),
    " FROM read_parquet(", sqlq(paired), ") p JOIN events e ",
    "ON p.recipient_event_id=e.event_id WHERE p.\"label\"=0"
  ))
  dbExecute(con, "DROP TABLE IF EXISTS recs")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE recs AS SELECT p.*,",
    paste0("e.cur__", analytes, collapse = ","), ",",
    paste0("v.prev__", analytes, collapse = ","),
    " FROM read_parquet(", sqlq(paired), ") p ",
    "JOIN events e ON p.donor_event_id=e.event_id ",
    "JOIN prevs v ON p.recipient_event_id=v.recipient_event_id"
  ))
  n_paired <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(",
                                     sqlq(paired), ")"))$n
  n_recs <- dbGetQuery(con, "SELECT count(*) n FROM recs")$n
  if (n_recs != n_paired) stop(tag, ": record join lost rows")

  ## validation A: conv reconstruction on simulated rows
  vA <- dbGetQuery(con, paste0(
    "SELECT max(greatest(",
    paste0("abs(cur__", analytes, "-prev__", analytes, "-conv__", analytes, ")",
           collapse = ","),
    ")) mx FROM recs WHERE \"label\"=1"))$mx
  ## validation B: stored top-10 ratio deltas
  sel <- fread(file.path(LOCKED, "outputs", "feature_rankings",
                         paste0(tag, "_selected.csv")))
  vB <- max(vapply(seq_len(nrow(sel)), function(k) {
    fid <- sel$feature_id[k]; nu <- sel$numerator_id[k]; de <- sel$denominator_id[k]
    dbGetQuery(con, paste0(
      "SELECT max(abs((ln(cur__", nu, ")-ln(cur__", de, "))-(ln(prev__", nu,
      ")-ln(prev__", de, "))-ratio_conv__", fid, ")) mx FROM recs"))$mx
  }, numeric(1)))
  validation_rows[[tag]] <- data.table(site = site, panel = panel,
                                       max_abs_conv_diff = vA,
                                       max_abs_top10_ratio_diff = vB)
  cat(sprintf("%s: reconstruction max|diff| conv=%.3g top10-ratio=%.3g (n=%d records)\n",
              tag, vA, vB, n_recs))
  if (vA > 1e-6 || vB > 1e-6) stop(tag, ": reconstruction validation FAILED")

  ## band delta columns (NULL when any component is not positive), then
  ## training-control median imputation
  band_ids <- unique(d[band != "top01_10", .(feature_id, numerator_id, denominator_id)])
  delta_sql <- vapply(seq_len(nrow(band_ids)), function(k) {
    fid <- band_ids$feature_id[k]
    nu <- band_ids$numerator_id[k]; de <- band_ids$denominator_id[k]
    paste0("CASE WHEN cur__", nu, ">0 AND cur__", de, ">0 AND prev__", nu,
           ">0 AND prev__", de, ">0 THEN (ln(cur__", nu, ")-ln(cur__", de,
           "))-(ln(prev__", nu, ")-ln(prev__", de, ")) ELSE NULL END AS bd__", fid)
  }, character(1))
  dbExecute(con, "DROP TABLE IF EXISTS banded")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE banded AS SELECT *,", paste(delta_sql, collapse = ","),
    " FROM recs"))
  med <- dbGetQuery(con, paste0(
    "SELECT ", paste0("median(bd__", band_ids$feature_id, ") m__",
                      band_ids$feature_id, collapse = ","),
    ", ", paste0("avg(CASE WHEN bd__", band_ids$feature_id,
                 " IS NULL THEN 1.0 ELSE 0.0 END) miss__", band_ids$feature_id,
                 collapse = ","),
    " FROM banded WHERE split='train' AND \"label\"=0"))
  miss_all <- dbGetQuery(con, paste0(
    "SELECT ", paste0("avg(CASE WHEN bd__", band_ids$feature_id,
                      " IS NULL THEN 1.0 ELSE 0.0 END) miss__",
                      band_ids$feature_id, collapse = ","),
    " FROM banded"))
  impute_rows[[tag]] <- data.table(
    site = site, panel = panel, feature_id = band_ids$feature_id,
    train_control_median = as.numeric(unlist(med[paste0("m__", band_ids$feature_id)])),
    missing_fraction_train_controls =
      as.numeric(unlist(med[paste0("miss__", band_ids$feature_id)])),
    missing_fraction_all =
      as.numeric(unlist(miss_all[paste0("miss__", band_ids$feature_id)])))
  if (anyNA(impute_rows[[tag]]$train_control_median)) {
    stop(tag, ": a band feature has no finite training-control values")
  }
  coalesce_sql <- paste0("coalesce(bd__", band_ids$feature_id, ",",
                         sprintf("%.17g", impute_rows[[tag]]$train_control_median),
                         ") AS bdi__", band_ids$feature_id)
  dbExecute(con, "DROP TABLE IF EXISTS banded_imp")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE banded_imp AS SELECT *,",
    paste(coalesce_sql, collapse = ","), " FROM banded"))

  ## shadow modeling parquets per band (schema mirrors the locked layout;
  ## bands are run as configuration ratio_augmented only)
  core_cols <- c("site", "panel", "split", "pair_id", "record_id",
                 "recipient_event_id", "donor_event_id", "\"label\"", "patient_key",
                 "collection_date", "coarse_location", "age", "sex", "department")
  conv_cols <- paste0("conv__", analytes)
  for (b in setdiff(unique(d$band), "top01_10")) {
    fids <- d[band == b][order(rank_eligible), feature_id]
    root <- file.path(OUT, "roots", paste0(panel, "_", b))
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE,
               showWarnings = FALSE)
    dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(LOCKED, "config", "analysis_config.json"),
              file.path(root, "config", "analysis_config.json"), overwrite = TRUE)
    ratio_cols <- paste0("bdi__", fids, " AS ratio_conv__", fids)
    outp <- normalizePath(file.path(root, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")),
                          winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0(
      "COPY (SELECT ", paste(c(core_cols, conv_cols), collapse = ","), ",",
      paste(ratio_cols, collapse = ","),
      " FROM banded_imp ORDER BY split,pair_id,recipient_event_id,\"label\") TO ",
      sqlq(outp), " (FORMAT PARQUET, COMPRESSION ZSTD)"))
    cat(sprintf("  wrote shadow parquet: %s_%s / %s (%d ratios)\n",
                panel, b, tag, length(fids)))
  }

  ## persist per-record band scores input for rule scoring in R
  pull_cols <- c("record_id", "pair_id", "split", "\"label\"",
                 paste0("conv__", analytes),
                 paste0("bdi__", band_ids$feature_id))
  dt <- as.data.table(dbGetQuery(con, paste0(
    "SELECT ", paste(pull_cols, collapse = ","),
    " FROM banded_imp ORDER BY split,pair_id,record_id")))
  saveRDS(list(dt = dt, defs = d, analytes = analytes),
          file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")), compress = FALSE)
  dbExecute(con, "DROP TABLE IF EXISTS banded_imp")
  dbExecute(con, "DROP TABLE IF EXISTS banded")
  dbExecute(con, "DROP TABLE IF EXISTS recs")
  dbExecute(con, "DROP TABLE IF EXISTS prevs")
  dbExecute(con, "DROP TABLE IF EXISTS events")
}

fwrite(rbindlist(validation_rows), file.path(OUT, "reconstruction_validation.csv"))
fwrite(rbindlist(impute_rows), file.path(OUT, "imputation_stats.csv"))
cat("\nStage 1 feature build complete.\n")
