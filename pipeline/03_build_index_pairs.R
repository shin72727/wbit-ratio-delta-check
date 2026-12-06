# common.R is read from the folder of this script.  When the script is not run
# through Rscript, it is read from <analysis root>/scripts, the analysis root
# being WBIT_ANALYSIS_ROOT or, when that is not set, the default path below.
script_dir <- local({
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
    dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
  } else {
    root_env <- Sys.getenv("WBIT_ANALYSIS_ROOT", unset = "")
    if (!nzchar(root_env)) {
      root_env <- "<analysis root>"
    }
    file.path(root_env, "scripts")
  }
})
source(file.path(script_dir, "common.R"))

root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(digest)
})

sql_file_path <- function(path) {
  paste0(normalizePath(dirname(path), winslash = "/", mustWork = TRUE),
         "/", basename(path))
}

sql_finite <- function(columns) {
  paste0("coalesce(isfinite(CAST(", columns,
         " AS DOUBLE)),FALSE)", collapse = " AND ")
}

scalar_query <- function(con, sql) {
  ans <- dbGetQuery(con, sql)
  if (nrow(ans) != 1L || ncol(ans) != 1L) {
    stop("Expected a one-row, one-column query result")
  }
  ans[[1L]][[1L]]
}

main <- function() {
  cfg <- load_config()
  analysis_id <- as.character(cfg$analysis_id)
  min_prior <- as.integer(cfg$minimum_prior_panels)
  gap_hours <- as.integer(cfg$minimum_history_gap_hours)
  if (length(min_prior) != 1L || is.na(min_prior) || min_prior < 2L) {
    stop("minimum_prior_panels must be a single integer >=2")
  }
  if (length(gap_hours) != 1L || is.na(gap_hours) || gap_hours < 1L) {
    stop("minimum_history_gap_hours must be a positive integer")
  }
  if (!identical(as.character(cfg$index_strategy),
                 "latest_eligible_complete_panel_per_patient")) {
    stop("This script implements only the locked latest-eligible index strategy")
  }
  pairing_cfg <- cfg$pairing
  if (!isTRUE(pairing_cfg$reciprocal_without_replacement) ||
      !isTRUE(pairing_cfg$drop_unpaired_odd_event) ||
      as.numeric(pairing_cfg$exact_simulated_class_fraction) != 0.5) {
    stop("Pairing configuration does not match the locked reciprocal 50% design")
  }
  expected_strata <- unlist(pairing_cfg$primary_strata, use.names = FALSE)
  if (!identical(expected_strata, c("collection_date", "coarse_location"))) {
    stop("This script requires collection_date and coarse_location pairing strata")
  }

  jobs <- CJ(site = names(cfg$sites), panel = names(cfg$panels), unique = TRUE)
  setorder(jobs, site, panel)
  split_path <- file.path(root, "derived", "patient_splits.parquet")
  selected_path <- file.path(root, "outputs", "feature_rankings",
                             "all_selected_ratios.csv")
  normalizePath(split_path, winslash = "/", mustWork = TRUE)
  normalizePath(selected_path, winslash = "/", mustWork = TRUE)

  visit_path <- function(site, panel) {
    normalizePath(file.path(root, "derived", "visits",
                            paste0(site, "_", panel, "_visits.parquet")),
                  winslash = "/", mustWork = TRUE)
  }
  jobs[, visit_path := mapply(visit_path, site, panel, USE.NAMES = FALSE)]

  index_dir <- file.path(root, "derived", "index_events")
  pair_dir <- file.path(root, "derived", "index_pairs")
  modeling_dir <- file.path(root, "derived", "modeling")
  audit_dir <- file.path(root, "outputs", "cohort_audit")
  schema_dir <- file.path(root, "outputs", "feature_schemas")
  manifest_dir <- file.path(root, "outputs", "manifests")
  logs_dir <- file.path(root, "logs")
  ensure_dirs(index_dir, pair_dir, modeling_dir, audit_dir, schema_dir,
              manifest_dir, logs_dir)

  jobs[, tag := paste(site, panel, sep = "_")]
  jobs[, index_output := file.path(index_dir, paste0(tag, "_index_manifest.parquet"))]
  jobs[, donor_output := file.path(pair_dir, paste0(tag, "_donor_manifest.parquet"))]
  jobs[, feature_output := file.path(modeling_dir, paste0(tag, "_paired.parquet"))]
  jobs[, audit_output := file.path(audit_dir, paste0(tag, "_index_pair_audit.csv"))]
  jobs[, schema_output := file.path(schema_dir, paste0(tag, "_feature_schema.csv"))]

  db_path <- file.path(root, "derived", "index_pair_build.duckdb")
  log_file <- file.path(logs_dir, "03_build_index_pairs.log")
  manifest_path <- file.path(manifest_dir, "index_pair_feature_hashes.csv")
  expected_outputs <- c(db_path, log_file, manifest_path,
                        jobs$index_output, jobs$donor_output,
                        jobs$feature_output, jobs$audit_output,
                        jobs$schema_output)
  existing <- expected_outputs[file.exists(expected_outputs)]
  if (length(existing)) {
    stop("Index/pair outputs already exist; refusing to overwrite: ",
         paste(existing, collapse = "; "))
  }

  selected <- fread(selected_path, encoding = "UTF-8")
  required_selected <- c("site", "panel", "feature_id", "numerator_id",
                         "denominator_id", "selected_order")
  missing_selected <- setdiff(required_selected, names(selected))
  if (length(missing_selected)) {
    stop("Selected-ratio file lacks columns: ",
         paste(missing_selected, collapse = ", "))
  }
  if (selected[, anyDuplicated(.(site, panel, feature_id))] != 0L) {
    stop("Selected-ratio file contains duplicate site-panel-feature rows")
  }

  con <- dbConnect(duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  split_sql <- sql_string(sql_file_path(split_path))
  split_bad <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,patient_key,count(*) n,",
    "count(DISTINCT split) ns FROM read_parquet(", split_sql, ") ",
    "GROUP BY site,patient_key HAVING n<>1 OR ns<>1)"
  ))
  if (split_bad != 0) stop("patient_splits.parquet is not one-to-one by site and patient")
  split_labels_bad <- scalar_query(con, paste0(
    "SELECT count(*) FROM read_parquet(", split_sql,
    ") WHERE split NOT IN ('train','validation','test') OR split IS NULL"
  ))
  if (split_labels_bad != 0) stop("patient_splits.parquet contains invalid split labels")

  all_audits <- list()
  all_schemas <- list()
  table_registry <- vector("list", nrow(jobs))

  for (job_i in seq_len(nrow(jobs))) {
    site_value <- as.character(jobs$site[job_i])
    panel_value <- as.character(jobs$panel[job_i])
    site <- site_value
    panel <- panel_value
    tag <- jobs$tag[job_i]
    sql_tag <- tolower(gsub("[^A-Za-z0-9]+", "_", tag))
    index_table <- paste0("index_", sql_tag)
    pair_table <- paste0("pairs_", sql_tag)
    donor_table <- paste0("donors_", sql_tag)
    feature_table <- paste0("features_", sql_tag)
    dict <- panel_dictionary(cfg, panel)
    analytes <- dict$analyte_id
    top_n <- as.integer(cfg$selected_ratio_counts[[panel]])
    ratios <- copy(selected[site == site_value & panel == panel_value])
    setorder(ratios, selected_order, feature_id)
    if (nrow(ratios) != top_n) {
      stop(tag, " has ", nrow(ratios), " selected ratios; expected ", top_n)
    }
    safe_ratio_id <- grepl("^lr__a[0-9]{2}__a[0-9]{2}$", ratios$feature_id)
    safe_components <- ratios$numerator_id %chin% analytes &
      ratios$denominator_id %chin% analytes &
      ratios$numerator_id != ratios$denominator_id
    canonical_order <- match(ratios$numerator_id, analytes) <
      match(ratios$denominator_id, analytes)
    if (any(!safe_ratio_id | !safe_components | !canonical_order)) {
      stop(tag, " selected-ratio identifiers violate the canonical dictionary")
    }
    expected_feature_id <- paste0("lr__", ratios$numerator_id, "__",
                                  ratios$denominator_id)
    if (!identical(ratios$feature_id, expected_feature_id)) {
      stop(tag, " selected feature_id does not match its numerator/denominator IDs")
    }

    visit_sql <- sql_string(sql_file_path(jobs$visit_path[job_i]))
    parquet_columns <- dbGetQuery(con, paste0(
      "DESCRIBE SELECT * FROM read_parquet(", visit_sql, ")"
    ))$column_name
    required_visit <- c("site", "panel", "patient_key", "barcode_key",
                        "collection_ts", "collection_date", "sex", "age",
                        "department", "coarse_location", analytes)
    missing_visit <- setdiff(required_visit, parquet_columns)
    if (length(missing_visit)) {
      stop(tag, " visit parquet lacks columns: ", paste(missing_visit, collapse = ", "))
    }

    log_line("Building daily histories and index events for ", tag,
             log_file = log_file)
    for (tbl in c("daily", "visits", "history_source", "candidate_history",
                  "eligible_candidates",
                  "latest_index_precommon",
                  "pair_order", "paired_members_pre", "paired_members",
                  "record_map")) {
      dbExecute(con, paste0("DROP TABLE IF EXISTS ", tbl))
    }

    dbExecute(con, paste0(
      "CREATE TEMP TABLE daily AS SELECT * EXCLUDE(daily_row) FROM (",
      "SELECT *,row_number() OVER (PARTITION BY site,panel,patient_key,collection_date ",
      "ORDER BY collection_ts,barcode_key) daily_row FROM read_parquet(",
      visit_sql, ") WHERE site=", sql_string(site), " AND panel=", sql_string(panel),
      ") WHERE daily_row=1"
    ))
    daily_n <- scalar_query(con, "SELECT count(*) FROM daily")
    daily_duplicate_keys <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT patient_key,collection_date,count(*) n ",
      "FROM daily GROUP BY patient_key,collection_date HAVING n<>1)"
    ))
    missing_splits <- scalar_query(con, paste0(
      "SELECT count(*) FROM daily d LEFT JOIN read_parquet(", split_sql,
      ") s USING(site,patient_key) WHERE s.patient_key IS NULL"
    ))
    if (missing_splits != 0) stop(tag, " has canonical visits without a patient split")

    dbExecute(con, paste0(
      "CREATE TEMP TABLE visits AS SELECT d.*,s.split,",
      "sha256(", sql_string(paste0(analysis_id, "|analysis-patient|")),
      "||d.site||'|'||d.patient_key) analysis_patient_id,",
      "sha256(", sql_string(paste0(analysis_id, "|analysis-event|")),
      "||d.site||'|'||d.panel||'|'||d.patient_key||'|'||d.barcode_key||'|'||",
      "CAST(d.collection_date AS VARCHAR)) index_event_id ",
      "FROM daily d JOIN read_parquet(", split_sql, ") s USING(site,patient_key)"
    ))

    ratio_sql <- vapply(seq_len(nrow(ratios)), function(k) {
      num <- ratios$numerator_id[k]
      den <- ratios$denominator_id[k]
      fid <- ratios$feature_id[k]
      paste0("CASE WHEN isfinite(CAST(", num, " AS DOUBLE)) AND ", num,
             ">0 AND isfinite(CAST(", den, " AS DOUBLE)) AND ", den,
             ">0 THEN ln(CAST(", num, " AS DOUBLE))-ln(CAST(", den,
             " AS DOUBLE)) ELSE NULL END AS ", fid)
    }, character(1))
    dbExecute(con, paste0(
      "CREATE TEMP TABLE history_source AS SELECT b.*,",
      "count(*) OVER prior_window AS cumulative_panel_count",
      " FROM (SELECT v.*,", paste(ratio_sql, collapse = ","),
      " FROM visits v) b WINDOW prior_window AS (PARTITION BY patient_key ",
      "ORDER BY collection_ts,barcode_key ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW)"
    ))

    raw_prior_sql <- unlist(lapply(analytes, function(a) c(
      paste0("CAST(i.", a, " AS DOUBLE) AS current__", a),
      paste0("CAST(h.", a, " AS DOUBLE) AS previous__", a)
    )), use.names = FALSE)
    ratio_prior_sql <- unlist(lapply(ratios$feature_id, function(fid) c(
      paste0("i.", fid, " AS current__", fid),
      paste0("h.", fid, " AS previous__", fid)
    )), use.names = FALSE)
    if (site == "Samsung") {
      prior_join <- "h.patient_key=i.patient_key AND h.collection_date<i.collection_date"
    } else {
      prior_join <- paste0(
        "h.patient_key=i.patient_key AND h.collection_ts<=i.collection_ts-INTERVAL '",
        gap_hours, " hours'"
      )
    }
    dbExecute(con, paste0(
      "CREATE TEMP TABLE candidate_history AS SELECT i.site,i.panel,i.split,",
      "i.patient_key,i.barcode_key,i.analysis_patient_id,i.index_event_id,",
      "i.collection_ts,i.collection_date,coalesce(i.sex,'Unknown') sex,",
      "CAST(i.age AS DOUBLE) age,coalesce(i.department,'Unknown') department,",
      "coalesce(i.coarse_location,'Unknown') coarse_location,",
      "h.collection_ts latest_history_ts,h.collection_date latest_history_date,",
      "h.cumulative_panel_count prior_panel_count,",
      paste(c(raw_prior_sql, ratio_prior_sql), collapse = ","),
      " FROM history_source i ASOF LEFT JOIN history_source h ON ", prior_join
    ))

    raw_eligibility_cols <- c(
      paste0("current__", analytes), paste0("previous__", analytes)
    )
    ratio_eligibility_cols <- unlist(lapply(ratios$feature_id, function(fid) c(
      paste0("current__", fid), paste0("previous__", fid)
    )), use.names = FALSE)
    history_eligibility_sql <- paste0(
      "prior_panel_count>=", min_prior,
      " AND ", sql_finite(raw_eligibility_cols)
    )
    common_feature_sql <- paste0(
      sql_finite("age"), " AND ", sql_finite(ratio_eligibility_cols)
    )
    dbExecute(con, paste0(
      "CREATE TEMP TABLE eligible_candidates AS SELECT * FROM candidate_history WHERE ",
      history_eligibility_sql
    ))
    dbExecute(con, paste0(
      "CREATE TEMP TABLE latest_index_precommon AS SELECT * EXCLUDE(latest_rank) FROM (",
      "SELECT *,row_number() OVER (PARTITION BY patient_key ",
      "ORDER BY collection_ts DESC,barcode_key DESC) latest_rank ",
      "FROM eligible_candidates",
      ") WHERE latest_rank=1"
    ))
    dbExecute(con, paste0(
      "CREATE TABLE ", index_table,
      " AS SELECT * FROM latest_index_precommon WHERE ", common_feature_sql
    ))

    seed_sql <- paste0(
      "CASE split WHEN 'train' THEN ", sql_string(as.character(cfg$seeds$pair_train)),
      " WHEN 'validation' THEN ", sql_string(as.character(cfg$seeds$pair_validation)),
      " WHEN 'test' THEN ", sql_string(as.character(cfg$seeds$pair_test)), " END"
    )
    dbExecute(con, paste0(
      "CREATE TEMP TABLE pair_order AS SELECT q.*,",
      "row_number() OVER (PARTITION BY split,collection_date,coarse_location ",
      "ORDER BY pair_random_key,index_event_id) pair_row,",
      "count(*) OVER (PARTITION BY split,collection_date,coarse_location) stratum_n ",
      "FROM (SELECT i.*,", seed_sql, " pair_seed,sha256(", seed_sql,
      "||'|'||site||'|'||panel||'|'||split||'|'||CAST(collection_date AS VARCHAR)",
      "||'|'||coarse_location||'|'||index_event_id) pair_random_key FROM ",
      index_table, " i) q"
    ))
    dbExecute(con, paste0(
      "CREATE TEMP TABLE paired_members_pre AS SELECT *,",
      "CAST(floor((pair_row-1)/2) AS BIGINT) pair_number,",
      "CAST(((pair_row-1)%2)+1 AS INTEGER) pair_member ",
      "FROM pair_order WHERE pair_row<=stratum_n-(stratum_n%2)"
    ))
    dbExecute(con, paste0(
      "CREATE TABLE ", pair_table, " AS SELECT site,panel,split,collection_date,",
      "coarse_location,pair_number,",
      "sha256(", sql_string(paste0(analysis_id, "|pair|")),
      "||site||'|'||panel||'|'||split||'|'||min(index_event_id)||'|'||",
      "max(index_event_id)) pair_id,",
      "sha256(", sql_string(paste0(analysis_id, "|pairing-stratum|")),
      "||site||'|'||panel||'|'||split||'|'||CAST(collection_date AS VARCHAR)",
      "||'|'||coarse_location) pairing_stratum_id,",
      "min(index_event_id) member_event_id_1,max(index_event_id) member_event_id_2 ",
      "FROM paired_members_pre GROUP BY site,panel,split,collection_date,",
      "coarse_location,pair_number HAVING count(*)=2"
    ))
    dbExecute(con, paste0(
      "CREATE TEMP TABLE paired_members AS SELECT m.*,p.pair_id,p.pairing_stratum_id ",
      "FROM paired_members_pre m JOIN ", pair_table,
      " p USING(site,panel,split,collection_date,coarse_location,pair_number)"
    ))
    dbExecute(con, paste0(
      "CREATE TABLE ", donor_table, " AS SELECT r.site,r.panel,r.split,r.pair_id,",
      "r.pairing_stratum_id,r.collection_date,r.coarse_location,r.pair_seed,",
      "r.pair_member recipient_pair_member,d.pair_member donor_pair_member,",
      "r.pair_random_key recipient_pair_order_key,",
      "d.pair_random_key donor_pair_order_key,",
      "r.analysis_patient_id recipient_patient_id,",
      "r.index_event_id recipient_event_id,",
      "d.analysis_patient_id donor_patient_id,d.index_event_id donor_event_id ",
      "FROM paired_members r JOIN paired_members d ON r.pair_id=d.pair_id ",
      "AND r.pair_member<>d.pair_member"
    ))
    dbExecute(con, paste0(
      "CREATE TEMP TABLE record_map AS ",
      "SELECT p.pair_id,p.pairing_stratum_id,p.pair_member,",
      "p.index_event_id recipient_event_id,p.index_event_id source_event_id,0 AS \"label\" ",
      "FROM paired_members p UNION ALL ",
      "SELECT r.pair_id,r.pairing_stratum_id,r.pair_member,",
      "r.index_event_id recipient_event_id,d.index_event_id source_event_id,1 AS \"label\" ",
      "FROM paired_members r JOIN paired_members d ON r.pair_id=d.pair_id ",
      "AND r.pair_member<>d.pair_member"
    ))

    analyte_feature_sql <- unlist(lapply(analytes, function(a) c(
      paste0("CAST(s.current__", a, " AS DOUBLE)-r.previous__", a,
             " AS conv__", a)
    )), use.names = FALSE)
    ratio_feature_sql <- unlist(lapply(seq_len(nrow(ratios)), function(k) {
      fid <- ratios$feature_id[k]
      num <- ratios$numerator_id[k]
      den <- ratios$denominator_id[k]
      source_ratio <- paste0("ln(CAST(s.current__", num,
                             " AS DOUBLE))-ln(CAST(s.current__", den,
                             " AS DOUBLE))")
      c(paste0(source_ratio, "-r.previous__", fid, " AS ratio_conv__", fid))
    }), use.names = FALSE)
    dbExecute(con, paste0(
      "CREATE TABLE ", feature_table, " AS SELECT r.site,r.panel,r.split,m.pair_id,",
      "sha256(", sql_string(paste0(analysis_id, "|record|")),
      "||m.pair_id||'|'||m.recipient_event_id||'|'||CAST(m.\"label\" AS VARCHAR)) record_id,",
      "r.index_event_id recipient_event_id,s.index_event_id donor_event_id,",
      "CAST(m.\"label\" AS INTEGER) AS \"label\",r.analysis_patient_id patient_key,",
      "r.collection_date,r.coarse_location,r.age,r.sex,r.department,",
      paste(c(analyte_feature_sql, ratio_feature_sql), collapse = ","),
      " FROM record_map m JOIN ", index_table,
      " r ON m.recipient_event_id=r.index_event_id JOIN ", index_table,
      " s ON m.source_event_id=s.index_event_id"
    ))

    tag_audit <- list()
    add_audit <- function(invariant, observed, expected, pass) {
      tag_audit[[length(tag_audit) + 1L]] <<- data.table(
        site = site, panel = panel, invariant = invariant,
        observed = as.character(observed), expected = as.character(expected),
        pass = isTRUE(pass)
      )
    }
    latest_precommon_n <- scalar_query(con, "SELECT count(*) FROM latest_index_precommon")
    index_n <- scalar_query(con, paste0("SELECT count(*) FROM ", index_table))
    latest_duplicate_patients <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT analysis_patient_id,count(*) n ",
      "FROM latest_index_precommon GROUP BY analysis_patient_id HAVING n<>1)"
    ))
    index_duplicate_patients <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT analysis_patient_id,count(*) n FROM ", index_table,
      " GROUP BY analysis_patient_id HAVING n<>1)"
    ))
    history_count_bad <- scalar_query(con, paste0(
      "SELECT count(*) FROM latest_index_precommon WHERE prior_panel_count<", min_prior
    ))
    history_gap_bad <- if (site == "Samsung") {
      scalar_query(con, paste0("SELECT count(*) FROM latest_index_precommon",
                               " WHERE NOT latest_history_date<collection_date"))
    } else {
      scalar_query(con, paste0("SELECT count(*) FROM latest_index_precommon",
                               " WHERE latest_history_ts>collection_ts-INTERVAL '",
                               gap_hours, " hours'"))
    }
    later_eligible <- scalar_query(con, paste0(
      "SELECT count(*) FROM eligible_candidates c JOIN latest_index_precommon",
      " i USING(patient_key) WHERE (c.collection_ts>i.collection_ts OR ",
      "(c.collection_ts=i.collection_ts AND c.barcode_key>i.barcode_key))"
    ))

    pair_n <- scalar_query(con, paste0("SELECT count(*) FROM ", pair_table))
    paired_n <- scalar_query(con, "SELECT count(*) FROM paired_members")
    odd_strata <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT split,collection_date,coarse_location,count(*) n ",
      "FROM ", index_table,
      " GROUP BY split,collection_date,coarse_location HAVING n%2=1)"
    ))
    bad_pair_size <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT pair_id,count(*) n FROM paired_members ",
      "GROUP BY pair_id HAVING n<>2)"
    ))
    donor_n <- scalar_query(con, paste0("SELECT count(*) FROM ", donor_table))
    self_donors <- scalar_query(con, paste0(
      "SELECT count(*) FROM ", donor_table,
      " WHERE recipient_patient_id=donor_patient_id OR recipient_event_id=donor_event_id"
    ))
    nonreciprocal <- scalar_query(con, paste0(
      "SELECT count(*) FROM ", donor_table, " a LEFT JOIN ", donor_table,
      " b ON a.pair_id=b.pair_id AND a.recipient_event_id=b.donor_event_id ",
      "AND a.donor_event_id=b.recipient_event_id WHERE b.pair_id IS NULL"
    ))
    reused_recipient <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT recipient_event_id,count(*) n FROM ", donor_table,
      " GROUP BY recipient_event_id HAVING n<>1)"
    ))
    donor_stratum_bad <- scalar_query(con, paste0(
      "SELECT count(*) FROM paired_members r JOIN paired_members d ",
      "ON r.pair_id=d.pair_id AND r.pair_member<>d.pair_member ",
      "WHERE r.site<>d.site OR r.panel<>d.panel OR r.split<>d.split OR ",
      "r.collection_date<>d.collection_date OR r.coarse_location<>d.coarse_location"
    ))
    feature_n <- scalar_query(con, paste0("SELECT count(*) FROM ", feature_table))
    bad_feature_blocks <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT pair_id,count(*) n,sum(\"label\") cases ",
      "FROM ", feature_table, " GROUP BY pair_id HAVING n<>4 OR cases<>2)"
    ))
    bad_recipient_records <- scalar_query(con, paste0(
      "SELECT count(*) FROM (SELECT pair_id,recipient_event_id,count(*) n,",
      "sum(\"label\") cases FROM ", feature_table,
      " GROUP BY pair_id,recipient_event_id HAVING n<>2 OR cases<>1)"
    ))
    duplicate_records <- scalar_query(con, paste0(
      "SELECT count(*)-count(DISTINCT record_id) FROM ", feature_table
    ))
    numeric_features <- c(paste0("conv__", analytes),
                          paste0("ratio_conv__", ratios$feature_id), "age")
    nonfinite_features <- scalar_query(con, paste0(
      "SELECT count(*) FROM ", feature_table, " WHERE NOT (",
      sql_finite(numeric_features), ")"
    ))
    id_columns <- c("record_id", "pair_id", "recipient_event_id", "donor_event_id",
                    "patient_key")
    invalid_hashed_ids <- scalar_query(con, paste0(
      "SELECT count(*) FROM ", feature_table, " WHERE ",
      paste0("NOT regexp_full_match(", id_columns,
             ",'[0-9a-f]{64}')", collapse = " OR ")
    ))
    output_columns <- dbGetQuery(con, paste0("DESCRIBE ", feature_table))$column_name
    leaked_identifier_columns <- sum(output_columns %chin% c("barcode_key", "patient_id",
                                                              "barcode", "analysis_patient_id"))

    add_audit("daily_one_visit_per_patient_date", daily_duplicate_keys, 0,
              daily_duplicate_keys == 0)
    add_audit("all_daily_visits_have_split", missing_splits, 0, missing_splits == 0)
    add_audit("selected_ratio_count", nrow(ratios), top_n, nrow(ratios) == top_n)
    add_audit("latest_eligible_index_selected_before_common_case_filter",
              latest_duplicate_patients + later_eligible, 0,
              latest_duplicate_patients == 0 && later_eligible == 0)
    add_audit("one_common_index_per_patient", index_duplicate_patients, 0,
              index_duplicate_patients == 0)
    add_audit("minimum_strict_prior_history", history_gap_bad, 0,
              history_gap_bad == 0 && history_count_bad == 0)
    add_audit("latest_indices_excluded_by_common_feature_filter",
              latest_precommon_n - index_n, "reported", TRUE)
    add_audit("paired_members_equal_two_per_pair", bad_pair_size, 0,
              bad_pair_size == 0 && paired_n == 2 * pair_n)
    add_audit("one_odd_event_dropped_per_odd_stratum", index_n - paired_n,
              odd_strata, index_n - paired_n == odd_strata)
    add_audit("reciprocal_donor_rows", donor_n, 2 * pair_n,
              donor_n == 2 * pair_n)
    add_audit("no_self_donor", self_donors, 0, self_donors == 0)
    add_audit("donor_map_is_reciprocal", nonreciprocal, 0, nonreciprocal == 0)
    add_audit("recipient_used_once", reused_recipient, 0, reused_recipient == 0)
    add_audit("donor_same_split_date_location", donor_stratum_bad, 0,
              donor_stratum_bad == 0)
    add_audit("four_records_per_pair_two_simulated", bad_feature_blocks, 0,
              bad_feature_blocks == 0 && feature_n == 4 * pair_n)
    add_audit("each_recipient_has_control_and_simulated_record",
              bad_recipient_records, 0, bad_recipient_records == 0)
    add_audit("exact_simulated_fraction", if (feature_n) {
      scalar_query(con, paste0("SELECT avg(\"label\") FROM ", feature_table))
    } else NA_real_, 0.5, feature_n > 0 && bad_feature_blocks == 0)
    add_audit("unique_record_ids", duplicate_records, 0, duplicate_records == 0)
    add_audit("finite_common_modeling_features", nonfinite_features, 0,
              nonfinite_features == 0)
    add_audit("hashed_output_ids", invalid_hashed_ids, 0, invalid_hashed_ids == 0)
    add_audit("no_raw_identifier_columns", leaked_identifier_columns, 0,
              leaked_identifier_columns == 0)
    audit_dt <- rbindlist(tag_audit)
    if (any(!audit_dt$pass)) {
      failed <- audit_dt[pass == FALSE, paste(invariant, collapse = ", ")]
      stop(tag, " invariant failure(s): ", failed)
    }
    all_audits[[tag]] <- audit_dt

    base_schema <- data.table(
      column_name = c("site", "panel", "split", "pair_id", "record_id",
                      "recipient_event_id", "donor_event_id", "label", "patient_key",
                      "collection_date", "coarse_location", "age", "sex", "department"),
      role = c("stratum", "stratum", "partition", "bootstrap_cluster", "record_id",
               "recipient_event_id", "donor_event_id", "outcome", "patient_key",
               "pairing_date", "categorical_covariate", "numeric_covariate",
               "categorical_covariate", "categorical_covariate"),
      source_feature_id = NA_character_, selected_order = NA_integer_,
      conventional = c(rep(FALSE, 10), rep(TRUE, 4)),
      ratio_augmented = c(rep(FALSE, 10), rep(TRUE, 4))
    )
    raw_schema <- rbindlist(lapply(seq_along(analytes), function(k) {
      rbind(
        data.table(column_name = paste0("conv__", analytes[k]),
                   role = "numeric_feature", source_feature_id = analytes[k],
                   selected_order = dict$panel_order[k], conventional = TRUE,
                   ratio_augmented = TRUE)
      )
    }))
    ratio_schema <- rbindlist(lapply(seq_len(nrow(ratios)), function(k) {
      fid <- ratios$feature_id[k]
      rbind(
        data.table(column_name = paste0("ratio_conv__", fid),
                   role = "numeric_feature", source_feature_id = fid,
                   selected_order = as.integer(ratios$selected_order[k]),
                   conventional = FALSE, ratio_augmented = TRUE)
      )
    }))
    schema_dt <- rbindlist(list(base_schema, raw_schema, ratio_schema), fill = TRUE)
    schema_dt[, column_order := seq_len(.N)]
    schema_dt[, `:=`(site = site, panel = panel)]
    setcolorder(schema_dt, c("site", "panel", "column_order", "column_name", "role",
                            "source_feature_id", "selected_order", "conventional",
                            "ratio_augmented"))
    if (!identical(schema_dt$column_name, output_columns)) {
      stop(tag, " feature schema does not exactly match the paired modeling columns")
    }
    all_schemas[[tag]] <- schema_dt
    table_registry[[job_i]] <- list(index = index_table, donor = donor_table,
                                    feature = feature_table)

    dbExecute(con, "DROP TABLE candidate_history")
    dbExecute(con, "DROP TABLE eligible_candidates")
    dbExecute(con, "DROP TABLE latest_index_precommon")
    dbExecute(con, "DROP TABLE history_source")
    dbExecute(con, "DROP TABLE visits")
    dbExecute(con, "DROP TABLE daily")
    dbExecute(con, "DROP TABLE pair_order")
    dbExecute(con, "DROP TABLE paired_members_pre")
    dbExecute(con, "DROP TABLE paired_members")
    dbExecute(con, "DROP TABLE record_map")
    log_line(tag, ": daily visits=", daily_n, "; eligible indices=", index_n,
             "; pairs=", pair_n, "; feature records=", feature_n,
             log_file = log_file)
  }

  # No final artefact is written until every site-panel passes its invariants.
  artefacts <- list()
  for (job_i in seq_len(nrow(jobs))) {
    tag <- jobs$tag[job_i]
    tbl <- table_registry[[job_i]]
    index_safe_query <- paste0(
      "SELECT site,panel,split,analysis_patient_id,index_event_id,",
      "collection_date,coarse_location,sex,age,department,prior_panel_count ",
      "FROM ", tbl$index, " ORDER BY split,index_event_id"
    )
    dbExecute(con, paste0("COPY (", index_safe_query, ") TO ",
                          sql_string(sql_file_path(jobs$index_output[job_i])),
                          " (FORMAT PARQUET,COMPRESSION ZSTD)"))
    dbExecute(con, paste0("COPY (SELECT * FROM ", tbl$donor,
                          " ORDER BY split,pair_id,recipient_pair_member) TO ",
                          sql_string(sql_file_path(jobs$donor_output[job_i])),
                          " (FORMAT PARQUET,COMPRESSION ZSTD)"))
    dbExecute(con, paste0("COPY (SELECT * FROM ", tbl$feature,
                          " ORDER BY split,pair_id,recipient_event_id,\"label\") TO ",
                          sql_string(sql_file_path(jobs$feature_output[job_i])),
                          " (FORMAT PARQUET,COMPRESSION ZSTD)"))
    fwrite(all_audits[[tag]], jobs$audit_output[job_i])
    fwrite(all_schemas[[tag]], jobs$schema_output[job_i])
    artefacts[[length(artefacts) + 1L]] <- data.table(
      site = jobs$site[job_i], panel = jobs$panel[job_i],
      artefact = c("index_manifest", "donor_manifest", "paired_modeling",
                   "invariant_audit", "feature_schema"),
      path = c(jobs$index_output[job_i], jobs$donor_output[job_i],
               jobs$feature_output[job_i], jobs$audit_output[job_i],
               jobs$schema_output[job_i])
    )
  }
  dbExecute(con, "CHECKPOINT")
  artefact_dt <- rbindlist(artefacts)
  artefact_dt[, sha256 := vapply(path, digest, character(1), algo = "sha256",
                                 file = TRUE, serialize = FALSE)]
  artefact_dt[, created_utc := timestamp_utc()]
  fwrite(artefact_dt, manifest_path)
  log_line("Index selection, reciprocal donor pairing, and paired modeling datasets complete",
           log_file = log_file)
}

main()
