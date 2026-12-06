source("<analysis root>/scripts/common.R")

root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({library(DBI); library(duckdb)})
cfg <- load_config()
ensure_dirs(file.path(root, "derived", "visits"),
            file.path(root, "outputs", "cohort_audit"), file.path(root, "logs"))

identity_db <- file.path(root, "derived", "staging", "patient_identity.duckdb")
if (!file.exists(identity_db)) stop("Missing patient identity database: ", identity_db)
log_file <- file.path(root, "logs", "01e_finalize_identity_visits.log")
if (file.exists(log_file)) stop("Identity-finalisation log already exists")

for (site in names(cfg$sites)) {
  for (panel in names(cfg$panels)) {
    tag <- paste(site, panel, sep = "_")
    dict <- panel_dictionary(cfg, panel)
    db_path <- file.path(root, "derived", "staging", paste0(tag, ".duckdb"))
    out <- file.path(root, "derived", "visits", paste0(tag, "_visits_identity.parquet"))
    audit_path <- file.path(root, "outputs", "cohort_audit",
                            paste0(tag, "_visit_audit_identity.csv"))
    if (any(file.exists(c(out, audit_path)))) stop("Identity output exists for ", tag)

    con <- dbConnect(duckdb(), dbdir = db_path, read_only = FALSE)
    on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
    identity_path <- normalizePath(identity_db, winslash = "/", mustWork = TRUE)
    dbExecute(con, paste0("ATTACH ", sql_string(identity_path), " AS ident (READ_ONLY)"))
    for (object in c("mapped_long_identity", "conflicting_events_identity",
                     "dedup_identity", "complete_visits_identity")) {
      dbExecute(con, paste0("DROP TABLE IF EXISTS ", object))
    }

    dbExecute(con, paste0(
      "CREATE TABLE mapped_long_identity AS SELECT ",
      "coalesce(m.canonical_patient_id,r.patient_id) canonical_patient_id,",
      "coalesce(m.patient_key,sha256(", sql_string(paste0(site, "|patient|")),
      "||r.patient_id)) patient_key,",
      "r.patient_id raw_patient_id,r.barcode,r.collection_ts,r.result_ts,r.analyte,r.result,",
      "r.sex,r.age,r.department,r.coarse_location,",
      "m.patient_id IS NOT NULL identity_reconciled ",
      "FROM long_raw r LEFT JOIN ident.patient_identity_map m ON m.site=",
      sql_string(site), " AND m.patient_id=r.patient_id"
    ))

    dbExecute(con, paste0(
      "CREATE TABLE conflicting_events_identity AS ",
      "SELECT DISTINCT canonical_patient_id,barcode,collection_date FROM (",
      "SELECT canonical_patient_id,barcode,CAST(collection_ts AS DATE) collection_date,analyte,",
      "count(DISTINCT result) n_results FROM mapped_long_identity ",
      "GROUP BY canonical_patient_id,barcode,CAST(collection_ts AS DATE),analyte",
      ") WHERE n_results>1"
    ))

    dbExecute(con, paste0(
      "CREATE TABLE dedup_identity AS SELECT r.canonical_patient_id,r.patient_key,r.barcode,",
      "CAST(r.collection_ts AS DATE) collection_date,r.analyte,min(r.collection_ts) collection_ts,",
      "arg_max(r.result,coalesce(r.result_ts,r.collection_ts)) result,",
      "arg_max(r.sex,coalesce(r.result_ts,r.collection_ts)) sex,",
      "arg_max(r.age,coalesce(r.result_ts,r.collection_ts)) age,",
      "arg_max(r.department,coalesce(r.result_ts,r.collection_ts)) department,",
      "arg_max(r.coarse_location,coalesce(r.result_ts,r.collection_ts)) coarse_location,",
      "max(r.result_ts) final_result_ts,max(r.identity_reconciled) identity_reconciled ",
      "FROM mapped_long_identity r LEFT JOIN conflicting_events_identity c ",
      "ON r.canonical_patient_id=c.canonical_patient_id AND r.barcode=c.barcode ",
      "AND CAST(r.collection_ts AS DATE)=c.collection_date WHERE c.canonical_patient_id IS NULL ",
      "GROUP BY r.canonical_patient_id,r.patient_key,r.barcode,CAST(r.collection_ts AS DATE),r.analyte"
    ))

    pivot <- vapply(seq_len(nrow(dict)), function(i) {
      paste0("max(CASE WHEN analyte=", sql_string(dict$analyte[i]),
             " THEN result END) AS ", dict$analyte_id[i])
    }, character(1))
    dbExecute(con, paste0(
      "CREATE TABLE complete_visits_identity AS SELECT canonical_patient_id,patient_key,barcode,collection_date,",
      "min(collection_ts) collection_ts,arg_max(sex,final_result_ts) sex,",
      "arg_max(age,final_result_ts) age,arg_max(department,final_result_ts) department,",
      "arg_max(coarse_location,final_result_ts) coarse_location,",
      "max(identity_reconciled) identity_reconciled,", paste(pivot, collapse = ","),
      " FROM dedup_identity GROUP BY canonical_patient_id,patient_key,barcode,collection_date ",
      "HAVING count(*)=", nrow(dict), " AND count(DISTINCT analyte)=", nrow(dict)
    ))

    out_sql <- paste0(normalizePath(dirname(out), winslash = "/", mustWork = TRUE),
                      "/", basename(out))
    dbExecute(con, paste0(
      "COPY (SELECT ", sql_string(site), " site,", sql_string(panel), " panel,patient_key,",
      "sha256(", sql_string(paste0(site, "|event|")),
      "||canonical_patient_id||'|'||barcode||'|'||CAST(collection_date AS VARCHAR)) barcode_key,",
      "collection_ts,collection_date,sex,age,department,coarse_location,",
      paste(dict$analyte_id, collapse = ","),
      " FROM complete_visits_identity ORDER BY patient_key,collection_ts,barcode_key) TO ",
      sql_string(out_sql), " (FORMAT PARQUET,COMPRESSION ZSTD,ROW_GROUP_SIZE 100000)"
    ))

    z <- as.data.table(dbGetQuery(con, paste0(
      "SELECT ", sql_string(site), " site,", sql_string(panel), " panel,",
      "(SELECT count(DISTINCT raw_patient_id) FROM mapped_long_identity) raw_patient_ids,",
      "(SELECT count(DISTINCT raw_patient_id) FROM mapped_long_identity WHERE identity_reconciled) linked_raw_patient_ids,",
      "(SELECT count(DISTINCT patient_key) FROM mapped_long_identity) reconciled_patient_ids,",
      "(SELECT count(*) FROM conflicting_events_identity) excluded_conflicting_events,",
      "(SELECT count(*) FROM complete_visits_identity) complete_visits,",
      "(SELECT count(DISTINCT patient_key) FROM complete_visits_identity) patients,",
      "(SELECT sum(identity_reconciled::INTEGER) FROM complete_visits_identity) identity_reconciled_visits,",
      "(SELECT min(collection_ts) FROM complete_visits_identity) first_collection,",
      "(SELECT max(collection_ts) FROM complete_visits_identity) last_collection"
    )))
    fwrite(z, audit_path)
    dbExecute(con, "CHECKPOINT")
    dbExecute(con, "DETACH ident")
    dbDisconnect(con, shutdown = TRUE)
    log_line(tag, " identity-final complete visits=", z$complete_visits,
             "; patients=", z$patients, "; reconciled visits=", z$identity_reconciled_visits,
             log_file = log_file)
  }
}
log_line("Identity-reconciled visit construction complete", log_file = log_file)
