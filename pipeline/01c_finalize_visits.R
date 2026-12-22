source("<analysis root>/scripts/common.R")
root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({library(DBI); library(duckdb)})
cfg <- load_config()
ensure_dirs(file.path(root, "derived", "visits"),
            file.path(root, "outputs", "cohort_audit"), file.path(root, "logs"))
log_file <- file.path(root, "logs", "01c_finalize_visits.log")
if (file.exists(log_file)) stop("Final-visit log already exists")

for (site in names(cfg$sites)) {
  for (panel in names(cfg$panels)) {
    tag <- paste(site, panel, sep = "_")
    dict <- panel_dictionary(cfg, panel)
    db_path <- file.path(root, "derived", "staging", paste0(tag, ".duckdb"))
    out <- file.path(root, "derived", "visits", paste0(tag, "_visits_v3.parquet"))
    audit_path <- file.path(root, "outputs", "cohort_audit", paste0(tag, "_visit_audit_v3.csv"))
    if (any(file.exists(c(out, audit_path)))) stop("v3 output exists for ", tag)
    con <- dbConnect(duckdb(), dbdir = db_path, read_only = FALSE)
    on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
    dbExecute(con, "DROP TABLE IF EXISTS conflicting_events_v3")
    dbExecute(con, "DROP TABLE IF EXISTS dedup_v3")
    dbExecute(con, "DROP TABLE IF EXISTS complete_visits_v3")
    dbExecute(con, paste0(
      "CREATE TABLE conflicting_events_v3 AS ",
      "SELECT DISTINCT patient_id,barcode,collection_date FROM (",
      "SELECT patient_id,barcode,CAST(collection_ts AS DATE) collection_date,analyte,",
      "count(DISTINCT result) n_results FROM long_raw ",
      "GROUP BY patient_id,barcode,CAST(collection_ts AS DATE),analyte",
      ") WHERE n_results>1"
    ))
    dbExecute(con, paste0(
      "CREATE TABLE dedup_v3 AS SELECT r.patient_id,r.barcode,",
      "CAST(r.collection_ts AS DATE) collection_date,r.analyte,",
      "min(r.collection_ts) collection_ts,",
      "arg_max(r.result,coalesce(r.result_ts,r.collection_ts)) result,",
      "arg_max(r.sex,coalesce(r.result_ts,r.collection_ts)) sex,",
      "arg_max(r.age,coalesce(r.result_ts,r.collection_ts)) age,",
      "arg_max(r.department,coalesce(r.result_ts,r.collection_ts)) department,",
      "arg_max(r.coarse_location,coalesce(r.result_ts,r.collection_ts)) coarse_location,",
      "max(r.result_ts) final_result_ts FROM long_raw r ",
      "LEFT JOIN conflicting_events_v3 c ON r.patient_id=c.patient_id AND r.barcode=c.barcode ",
      "AND CAST(r.collection_ts AS DATE)=c.collection_date WHERE c.patient_id IS NULL ",
      "GROUP BY r.patient_id,r.barcode,CAST(r.collection_ts AS DATE),r.analyte"
    ))
    pivot <- vapply(seq_len(nrow(dict)), function(i) paste0(
      "max(CASE WHEN analyte=", sql_string(dict$analyte[i]),
      " THEN result END) AS ", dict$analyte_id[i]), character(1))
    dbExecute(con, paste0(
      "CREATE TABLE complete_visits_v3 AS SELECT patient_id,barcode,collection_date,",
      "min(collection_ts) collection_ts,arg_max(sex,final_result_ts) sex,",
      "arg_max(age,final_result_ts) age,arg_max(department,final_result_ts) department,",
      "arg_max(coarse_location,final_result_ts) coarse_location,",
      paste(pivot, collapse = ","), " FROM dedup_v3 ",
      "GROUP BY patient_id,barcode,collection_date HAVING count(*)=", nrow(dict),
      " AND count(DISTINCT analyte)=", nrow(dict)
    ))
    out_sql <- paste0(normalizePath(dirname(out), winslash = "/", mustWork = TRUE),
                      "/", basename(out))
    dbExecute(con, paste0(
      "COPY (SELECT ", sql_string(site), " site,", sql_string(panel), " panel,",
      "sha256(", sql_string(paste0(site, "|patient|")), "||patient_id) patient_key,",
      "sha256(", sql_string(paste0(site, "|event|")),
      "||patient_id||'|'||barcode||'|'||CAST(collection_date AS VARCHAR)) barcode_key,",
      "collection_ts,collection_date,sex,age,department,coarse_location,",
      paste(dict$analyte_id, collapse = ","),
      " FROM complete_visits_v3 ORDER BY patient_key,collection_ts,barcode_key) TO ",
      sql_string(out_sql), " (FORMAT PARQUET,COMPRESSION ZSTD,ROW_GROUP_SIZE 100000)"
    ))
    z <- as.data.table(dbGetQuery(con, paste0(
      "SELECT ", sql_string(site), " site,", sql_string(panel), " panel,",
      "(SELECT count(*) FROM conflicting_events_v3) excluded_conflicting_events,",
      "(SELECT count(*) FROM complete_visits_v3) complete_visits,",
      "(SELECT count(DISTINCT patient_id) FROM complete_visits_v3) patients,",
      "(SELECT min(collection_ts) FROM complete_visits_v3) first_collection,",
      "(SELECT max(collection_ts) FROM complete_visits_v3) last_collection"
    )))
    fwrite(z, audit_path)
    dbExecute(con, "CHECKPOINT")
    dbDisconnect(con, shutdown = TRUE)
    log_line(tag, " v3 complete visits=", z$complete_visits,
             "; conflicting events excluded=", z$excluded_conflicting_events,
             log_file = log_file)
  }
}
log_line("Final visit construction complete", log_file = log_file)

