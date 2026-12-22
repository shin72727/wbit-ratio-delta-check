source("<analysis root>/scripts/common.R")

root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(fst)
  library(DBI)
  library(duckdb)
})

cfg <- load_config()
jobs <- parse_site_panel_args(cfg)
ensure_dirs(file.path(root, "derived", "staging"),
            file.path(root, "derived", "visits"),
            file.path(root, "outputs", "cohort_audit"),
            file.path(root, "logs"))
chunk_size <- 500000L

build_one <- function(site, panel) {
  tag <- paste(site, panel, sep = "_")
  log_file <- file.path(root, "logs", paste0("01_build_visits_", tag, ".log"))
  stage_db <- file.path(root, "derived", "staging", paste0(tag, ".duckdb"))
  out_parquet <- file.path(root, "derived", "visits", paste0(tag, "_visits.parquet"))
  audit_csv <- file.path(root, "outputs", "cohort_audit", paste0(tag, "_visit_audit.csv"))
  if (any(file.exists(c(log_file, stage_db, out_parquet, audit_csv)))) {
    stop("Output already exists for ", tag, "; refusing to overwrite")
  }

  site_cfg <- cfg$sites[[site]]
  dict <- panel_dictionary(cfg, panel)
  src <- normalizePath(file.path(input_root(), cfg$panels[[panel]]$source_files[[site]]),
                       winslash = "/", mustWork = TRUE)
  meta <- metadata_fst(src)
  n_rows <- as.numeric(meta[["nrOfRows"]])
  source_cols <- unique(c(
    site_cfg$patient_col, site_cfg$barcode_col, site_cfg$analyte_col,
    site_cfg$result_col, site_cfg$sex_col, site_cfg$age_col,
    site_cfg$department_col, site_cfg$location_col,
    site_cfg$collection_col, site_cfg$result_time_col
  ))
  missing_cols <- setdiff(source_cols, meta[["columnNames"]])
  if (length(missing_cols)) stop("Missing source columns: ", paste(missing_cols, collapse = ", "))
  study_start <- as.POSIXct(paste0(site_cfg$study_start, " 00:00:00"), tz = "UTC")
  study_end <- as.POSIXct(paste0(site_cfg$study_end, " 23:59:59"), tz = "UTC")

  con <- dbConnect(duckdb(), dbdir = stage_db, read_only = FALSE)
  on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  log_line("Starting ", tag, " from ", src, " (", n_rows, " long rows)", log_file = log_file)
  rows_read <- 0
  rows_valid <- 0
  first_write <- TRUE
  starts <- seq.int(1, n_rows, by = chunk_size)
  for (k in seq_along(starts)) {
    from <- starts[k]
    to <- min(n_rows, from + chunk_size - 1)
    x <- read_fst(src, from = from, to = to, columns = source_cols,
                  as.data.table = TRUE)
    setnames(x,
             c(site_cfg$patient_col, site_cfg$barcode_col, site_cfg$analyte_col,
               site_cfg$result_col, site_cfg$sex_col, site_cfg$age_col,
               site_cfg$department_col, site_cfg$location_col,
               site_cfg$collection_col, site_cfg$result_time_col),
             c("patient_id", "barcode", "analyte", "result", "sex", "age",
               "department", "location_raw", "collection_ts", "result_ts"))
    x[, patient_id := trimws(as.character(patient_id))]
    x[, barcode := trimws(as.character(barcode))]
    x[, analyte := trimws(as.character(analyte))]
    x[, result := as.numeric(result)]
    x[, sex := trimws(as.character(sex))]
    x[is.na(sex) | sex == "", sex := "Unknown"]
    x[, age := as.integer(age)]
    x[, department := trimws(as.character(department))]
    x[is.na(department) | department == "", department := "Unknown"]
    x[, coarse_location := normalise_location(location_raw, site)]
    x[, collection_ts := as_utc_posix(collection_ts)]
    x[, result_ts := as_utc_posix(result_ts)]
    x <- x[analyte %chin% dict$analyte & !is.na(patient_id) & patient_id != "" &
             !is.na(barcode) & barcode != "" & is.finite(result) &
             !is.na(collection_ts) & collection_ts >= study_start & collection_ts <= study_end,
           .(patient_id, barcode, analyte, result, sex, age, department,
             coarse_location, collection_ts, result_ts)]
    rows_read <- rows_read + (to - from + 1)
    rows_valid <- rows_valid + nrow(x)
    dbWriteTable(con, "long_raw", as.data.frame(x), overwrite = first_write,
                 append = !first_write, temporary = FALSE)
    first_write <- FALSE
    rm(x)
    gc(verbose = FALSE)
    log_line(tag, " chunk ", k, "/", length(starts), ": source rows ",
             from, "-", to, "; cumulative in-window valid=", rows_valid,
             log_file = log_file)
  }
  if (first_write) stop("No valid rows imported for ", tag)

  analyte_values <- paste(sql_string(dict$analyte), collapse = ",")
  dbExecute(con, paste0(
    "CREATE TABLE conflicting_events AS ",
    "SELECT DISTINCT patient_id,barcode,collection_ts FROM (",
    "SELECT patient_id,barcode,collection_ts,analyte,count(DISTINCT result) n_results ",
    "FROM long_raw GROUP BY patient_id,barcode,collection_ts,analyte",
    ") WHERE n_results>1"
  ))
  dbExecute(con, paste0(
    "CREATE TABLE dedup AS SELECT r.patient_id,r.barcode,r.collection_ts,r.analyte,",
    "arg_max(r.result,coalesce(r.result_ts,r.collection_ts)) result,",
    "arg_max(r.sex,coalesce(r.result_ts,r.collection_ts)) sex,",
    "arg_max(r.age,coalesce(r.result_ts,r.collection_ts)) age,",
    "arg_max(r.department,coalesce(r.result_ts,r.collection_ts)) department,",
    "arg_max(r.coarse_location,coalesce(r.result_ts,r.collection_ts)) coarse_location,",
    "max(r.result_ts) final_result_ts ",
    "FROM long_raw r LEFT JOIN conflicting_events c USING(patient_id,barcode,collection_ts) ",
    "WHERE c.patient_id IS NULL AND r.analyte IN (", analyte_values, ") ",
    "GROUP BY r.patient_id,r.barcode,r.collection_ts,r.analyte"
  ))

  pivot_expr <- vapply(seq_len(nrow(dict)), function(i) {
    paste0("max(CASE WHEN analyte=", sql_string(dict$analyte[i]),
           " THEN result END) AS ", dict$analyte_id[i])
  }, character(1))
  n_analytes <- nrow(dict)
  dbExecute(con, paste0(
    "CREATE TABLE complete_visits AS SELECT patient_id,barcode,collection_ts,",
    "CAST(collection_ts AS DATE) collection_date,",
    "arg_max(sex,final_result_ts) sex,arg_max(age,final_result_ts) age,",
    "arg_max(department,final_result_ts) department,",
    "arg_max(coarse_location,final_result_ts) coarse_location,",
    paste(pivot_expr, collapse = ","), " FROM dedup ",
    "GROUP BY patient_id,barcode,collection_ts HAVING count(*)=", n_analytes,
    " AND count(DISTINCT analyte)=", n_analytes
  ))

  out_sql_path <- paste0(normalizePath(dirname(out_parquet), winslash = "/", mustWork = TRUE),
                         "/", basename(out_parquet))
  dbExecute(con, paste0(
    "COPY (SELECT ", sql_string(site), " site,", sql_string(panel), " panel,",
    "sha256(", sql_string(paste0(site, "|patient|")), "||patient_id) patient_key,",
    "sha256(", sql_string(paste0(site, "|event|")),
    "||patient_id||'|'||barcode||'|'||CAST(collection_ts AS VARCHAR)) barcode_key,",
    "collection_ts,collection_date,sex,age,department,coarse_location,",
    paste(dict$analyte_id, collapse = ","),
    " FROM complete_visits ORDER BY patient_key,collection_ts,barcode_key) TO ",
    sql_string(out_sql_path), " (FORMAT PARQUET,COMPRESSION ZSTD,ROW_GROUP_SIZE 100000)"
  ))

  counts <- as.data.table(dbGetQuery(con, paste0(
    "SELECT ", rows_read, "::BIGINT source_rows_read,", rows_valid,
    "::BIGINT valid_in_window_long_rows,",
    "(SELECT count(*) FROM long_raw)::BIGINT staged_long_rows,",
    "(SELECT count(*) FROM dedup)::BIGINT deduplicated_analyte_rows,",
    "(SELECT count(*) FROM conflicting_events)::BIGINT excluded_conflicting_events,",
    "(SELECT count(*) FROM complete_visits)::BIGINT complete_visits,",
    "(SELECT count(DISTINCT patient_id) FROM complete_visits)::BIGINT patients,",
    "(SELECT min(collection_ts) FROM complete_visits) first_collection,",
    "(SELECT max(collection_ts) FROM complete_visits) last_collection"
  )))
  counts[, `:=`(site = site, panel = panel, source_file = src,
                 study_start = site_cfg$study_start, study_end = site_cfg$study_end,
                 time_semantics = site_cfg$time_semantics, created_utc = timestamp_utc())]
  setcolorder(counts, c("site", "panel", "source_file",
                       setdiff(names(counts), c("site", "panel", "source_file"))))
  fwrite(counts, audit_csv)
  dbExecute(con, "CHECKPOINT")
  log_line("Completed ", tag, ": ", counts$complete_visits,
           " complete visits; excluded conflicts=", counts$excluded_conflicting_events,
           log_file = log_file)
  invisible(counts)
}

for (i in seq_len(nrow(jobs))) build_one(jobs$site[i], jobs$panel[i])

