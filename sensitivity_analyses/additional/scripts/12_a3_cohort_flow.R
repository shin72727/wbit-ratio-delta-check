# A3. Cohort flow and inclusion fractions (no retraining): Supplemental Tables 20 and 13D.
#
# Levels (per site and panel; patients = distinct identity-reconciled patient_key):
#   L0  any result in the upstream extract (Ilsan: one file per panel, ILSAN_EXTRACT_FST; Samsung:
#       SAMSUNG_EXTRACT_CSV), row filters of 01_build_visits_v2.R; restricted-extract check.
#   L0b entered the locked pipeline: distinct patient_key in staging mapped_long_identity.
#   L1  >= 1 complete panel (identity-final daily visits).
#   L2  >= 1 complete panel with >= 1 earlier complete panel under the locked gap rule.
#   L3  eligible index specimens (rows of index_{site}_{panel}); audit count of the common-feature filter.
#   L4  paired recipients (authentic records of the paired parquet).
# Plus hospital-level unions, specimen-level coverage, selection characteristics and daily volume with
# expected alerts per day (A1 alerts per 10,000 at p = 0.001).
#
# Implementation details (not definitional changes; documented in the log and gates):
#  * Samsung result parsing follows the data-preparation step that produced the Samsung source files
#    (not part of this repository): characters other than digits and '.' removed, then numeric
#    conversion; a plain numeric parse is reported alongside.
#  * Test-split denominators for L0/L0b use the locked deterministic patient-level split rule
#    (hash(salt || '|' || patient_key) % 100; 02_split_and_rank.R) applied to every patient; a gate checks
#    that the rule reproduces derived/patient_splits.parquet exactly.
#  * Prior counts are recomputed with the locked history SQL (03_build_index_pairs.R); a gate checks them
#    against the stored index tables.
# Reads the locked workspace and upstream extracts READ-ONLY (DuckDB read_only); writes only under
# additional_analyses. Outputs contain aggregate counts only.

t_start <- Sys.time()
LOCKED <- "<analysis root>"
INPUT <- "<data root>"
# File names of the upstream extracts under INPUT. The names are hospital-internal and not released;
# set them to the local file names before running.
SAMSUNG_EXTRACT_CSV <- "<Samsung upstream extract>.csv"
ILSAN_EXTRACT_FST <- c(CBC = "<Ilsan CBC upstream extract>.fst", LFT = "<Ilsan LFT upstream extract>.fst",
                       TFT = "<Ilsan TFT upstream extract>.fst")
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite); library(fst) })
source(file.path(AW, "scripts", "common_draws.R"))
RES <- file.path(AW, "results")
LOG <- file.path(AW, "logs", "12_a3_cohort_flow.log")
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...))
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
out_files <- file.path(RES, c("a3_cohort_flow.csv", "a3_specimen_coverage.csv", "a3_selection_characteristics.csv",
                              "a3_daily_volume.csv", "a3_gates.csv"))
existing <- out_files[file.exists(out_files)]
if (length(existing)) stop("A3 outputs already exist: ", paste(existing, collapse = "; "))
gl <- new_gate_log(file.path(RES, "a3_gates.csv"))
say("A3 cohort flow started")

## verbatim from the locked scripts/common.R (as_utc_posix) and the locked config
as_utc_posix <- function(x) {
  if (inherits(x, "Date")) return(as.POSIXct(x, tz = "UTC"))
  as.POSIXct(x, tz = "UTC")
}
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
ANALYSIS_ID <- as.character(cfg$analysis_id)
SALT <- as.character(cfg$split_hash_salt)
GAP_H <- as.integer(cfg$minimum_history_gap_hours)
stopifnot(nzchar(ANALYSIS_ID), GAP_H == 24L, as.integer(cfg$minimum_prior_panels) == 2L)
SITES <- c("Samsung", "Ilsan"); PANELS <- c("CBC", "LFT", "TFT")
dict_of <- function(panel) {
  an <- unlist(cfg$panels[[panel]]$analytes, use.names = FALSE)
  data.table(analyte_id = sprintf("a%02d", seq_along(an)), analyte = an)
}
WINDOW <- list(Ilsan = c(cfg$sites$Ilsan$study_start, cfg$sites$Ilsan$study_end),
               Samsung = c(cfg$sites$Samsung$study_start, cfg$sites$Samsung$study_end))
DAYS <- vapply(WINDOW, function(w) as.integer(as.Date(w[2]) - as.Date(w[1])) + 1L, integer(1))
stopifnot(DAYS[["Ilsan"]] == 1826L, DAYS[["Samsung"]] == 1095L)

split_counts <- fread(file.path(LOCKED, "outputs", "cohort_audit", "split_counts.csv"))
pair_counts <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
a1_alerts <- fread(file.path(RES, "a1_ppv_alerts.csv"))

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
dbExecute(con, "SET threads TO 16")
q <- function(sql) as.data.table(dbGetQuery(con, sql))
q1 <- function(sql) { x <- dbGetQuery(con, sql); stopifnot(nrow(x) == 1L, ncol(x) == 1L); x[[1L]][[1L]] }
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
dbExecute(con, paste0("ATTACH ", sqlq(npath(LOCKED, "derived", "staging", "patient_identity.duckdb")), " AS ident (READ_ONLY)"))
dbExecute(con, paste0("ATTACH ", sqlq(npath(LOCKED, "derived", "index_pair_build.duckdb")), " AS ipb (READ_ONLY)"))
SPLIT_PQ <- npath(LOCKED, "derived", "patient_splits.parquet")
split_case <- function(key_sql) paste0(
  "CASE WHEN hash(", sqlq(SALT), " || '|' || ", key_sql, ") % 100 < 64 THEN 'train' ",
  "WHEN hash(", sqlq(SALT), " || '|' || ", key_sql, ") % 100 < 80 THEN 'validation' ELSE 'test' END")

## ---- implementation gate: the locked split rule reproduces patient_splits.parquet ----
mism <- q1(paste0("SELECT count(*) FROM read_parquet(", sqlq(SPLIT_PQ), ") WHERE split <> ", split_case("patient_key"),
                  " OR split_bucket <> hash(", sqlq(SALT), " || '|' || patient_key) % 100"))
n_split <- q1(paste0("SELECT count(*) FROM read_parquet(", sqlq(SPLIT_PQ), ")"))
gl$gate("A3-impl-split", "both", "-", mism, 0,
        sprintf("hash(salt||'|'||patient_key) %% 100 reproduces split and split_bucket for all %d patient_splits rows", n_split))

## ---- L0: upstream extracts ----
## Ilsan: fst per panel, row filters as 01_build_visits_v2.R
l0_extract_rows <- list()
icfg <- cfg$sites$Ilsan
for (pn in PANELS) {
  src <- npath(INPUT, ILSAN_EXTRACT_FST[[pn]])
  dict <- dict_of(pn)
  meta <- metadata_fst(src); n_rows <- as.numeric(meta$nrOfRows)
  cols <- c(icfg$patient_col, icfg$barcode_col, icfg$analyte_col, icfg$result_col, icfg$collection_col)
  stopifnot(all(cols %in% meta$columnNames))
  s0 <- as.POSIXct(paste0(icfg$study_start, " 00:00:00"), tz = "UTC")
  s1 <- as.POSIXct(paste0(icfg$study_end, " 23:59:59"), tz = "UTC")
  ids <- character(); raw_counts <- integer(nrow(dict)); valid_counts <- integer(nrow(dict))
  for (from in seq.int(1, n_rows, by = 500000L)) {
    to <- min(n_rows, from + 500000L - 1)
    x <- read_fst(src, from = from, to = to, columns = cols, as.data.table = TRUE)
    setnames(x, cols, c("patient_id", "barcode", "analyte", "result", "collection_ts"))
    x[, patient_id := trimws(as.character(patient_id))]
    x[, barcode := trimws(as.character(barcode))]
    x[, analyte := trimws(as.character(analyte))]
    x[, result := as.numeric(result)]
    x[, collection_ts := as_utc_posix(collection_ts)]
    raw_counts <- raw_counts + tabulate(match(x$analyte, dict$analyte), nbins = nrow(dict))
    x <- x[analyte %chin% dict$analyte & !is.na(patient_id) & patient_id != "" &
             !is.na(barcode) & barcode != "" & is.finite(result) &
             !is.na(collection_ts) & collection_ts >= s0 & collection_ts <= s1]
    valid_counts <- valid_counts + tabulate(match(x$analyte, dict$analyte), nbins = nrow(dict))
    ids <- unique(c(ids, unique(x$patient_id)))
    rm(x); gc(verbose = FALSE)
  }
  dbWriteTable(con, paste0("l0raw_ilsan_", tolower(pn)), data.frame(raw_id = ids), temporary = TRUE, overwrite = TRUE)
  l0_extract_rows[[paste0("Ilsan_", pn)]] <- data.table(site = "Ilsan", panel = pn, analyte = dict$analyte,
                                                        extract_rows = raw_counts, rows_passing_filters = valid_counts)
  say("Ilsan ", pn, " L0 extract: ", n_rows, " rows; distinct raw IDs passing filters ", length(ids))
}
## Samsung: CSV, analyte names mapped as in the data-preparation step (panel analytes only)
sam_map <- data.table(raw_name = c(
  "Hemoglobin, Blood", "Hematocrit, Blood", "WBC Count, Blood", "Platelet Count, Blood", "Segmented neutrophil",
  "ANC (Absolute Neutrophil Count)", "Lymphocyte", "Monocyte", "Eosinophil", "Basophil",
  "MCV (Mean Corpuscular Volume)", "MCH (Mean Corpuscular Hemoglobin)",
  "MCHC (Mean Corpuscular Hemoglobin Concentration)", "RBC Count, Blood",
  "AST", "ALT", "ALP (Alkaline Phosphotase)", "GGT (Gamma-Glutamyl Transferase)", "Bilirubin, Total",
  "Protein, Total", "Albumin", "Cholesterol",
  "T4, Free (Free Thyroxine)", "TSH (Thyroid Stimulating Hormone)", "T3, Total (Triiodothyronine)"),
  analyte = c("HB", "HCT", "WBC", "PLT", "Neutrophil", "Neutrophil(절대치)", "Lymphocyte", "Monocyte",
              "Eosinophil", "Basophil", "MCV", "MCH", "MCHC", "RBC Count",
              "AST (GOT)", "ALT (GPT)", "ALP", "γ-GT", "Bilirubin, Total", "Protein", "Albumin", "Cholesterol",
              "T4, Free", "TSH", "T3"))
sam_map[, panel := fifelse(analyte %chin% dict_of("CBC")$analyte, "CBC",
                           fifelse(analyte %chin% dict_of("LFT")$analyte, "LFT", "TFT"))]
for (pn in PANELS) stopifnot(setequal(sam_map[panel == pn, analyte], dict_of(pn)$analyte))
dbWriteTable(con, "sam_map", as.data.frame(sam_map), temporary = TRUE, overwrite = TRUE)
CSV <- npath(INPUT, SAMSUNG_EXTRACT_CSV)
dbExecute(con, paste0("CREATE TEMP VIEW sam_csv AS SELECT * FROM read_csv(", sqlq(CSV),
                      ", header = true, all_varchar = true, delim = ',', quote = '\"')"))
stopifnot(identical(q("DESCRIBE sam_csv")$column_name,
                    c("환자번호", "결과보고", "검사명", "결과", "성별", "나이", "처방과", "CODE No.", "입원/외래")))
dbExecute(con, paste0(
  "CREATE TEMP TABLE sam_rows AS SELECT m.panel, m.analyte, trim(s.\"환자번호\") AS raw_id, ",
  "s.\"환자번호\" IS NOT NULL AND trim(s.\"환자번호\") <> '' AND s.\"CODE No.\" IS NOT NULL AND trim(s.\"CODE No.\") <> '' ",
  "AND coalesce(TRY_CAST(trim(s.\"결과보고\") AS DATE) BETWEEN DATE ", sqlq(WINDOW$Samsung[1]), " AND DATE ",
  sqlq(WINDOW$Samsung[2]), ", FALSE) AS base_ok, ",
  "coalesce(isfinite(TRY_CAST(regexp_replace(s.\"결과\", '[^0-9.]', '', 'g') AS DOUBLE)), FALSE) AS result_ok_upstream, ",
  "coalesce(isfinite(TRY_CAST(trim(s.\"결과\") AS DOUBLE)), FALSE) AS result_ok_plain ",
  "FROM sam_csv s JOIN sam_map m ON trim(s.\"검사명\") = m.raw_name"))
sam_counts <- q("SELECT panel, analyte, count(*) extract_rows, sum(CAST(base_ok AND result_ok_upstream AS INTEGER)) rows_passing_filters, sum(CAST(base_ok AND result_ok_plain AS INTEGER)) rows_passing_filters_plain_parse FROM sam_rows GROUP BY ALL")
for (pn in PANELS) {
  dbExecute(con, paste0("CREATE TEMP TABLE l0raw_samsung_", tolower(pn), " AS SELECT DISTINCT raw_id FROM sam_rows WHERE panel = ",
                        sqlq(pn), " AND base_ok AND result_ok_upstream"))
  dbExecute(con, paste0("CREATE TEMP TABLE l0rawplain_samsung_", tolower(pn), " AS SELECT DISTINCT raw_id FROM sam_rows WHERE panel = ",
                        sqlq(pn), " AND base_ok AND result_ok_plain"))
  l0_extract_rows[[paste0("Samsung_", pn)]] <- sam_counts[panel == pn, .(site = "Samsung", panel, analyte, extract_rows,
                                                                         rows_passing_filters, rows_passing_filters_plain_parse)]
}
dbExecute(con, "DROP TABLE sam_rows")
say("Samsung CSV scanned")
## patient keys: identity map when the raw ID is in the map, else sha256('<site>|patient|' || raw ID)
key_sql <- function(site, tbl) paste0(
  "SELECT r.raw_id, coalesce(m.patient_key, sha256(", sqlq(paste0(site, "|patient|")), " || r.raw_id)) AS patient_key, ",
  "m.patient_id IS NOT NULL AS linked FROM ", tbl, " r LEFT JOIN ident.patient_identity_map m ON m.site = ",
  sqlq(site), " AND m.patient_id = r.raw_id")
for (st in SITES) for (pn in PANELS) {
  dbExecute(con, paste0("CREATE TEMP TABLE l0_", tolower(st), "_", tolower(pn), " AS SELECT *, ", split_case("patient_key"),
                        " AS split FROM (", key_sql(st, paste0("l0raw_", tolower(st), "_", tolower(pn))), ")"))
  if (st == "Samsung") {
    dbExecute(con, paste0("CREATE TEMP TABLE l0plain_samsung_", tolower(pn), " AS SELECT *, ", split_case("patient_key"),
                          " AS split FROM (", key_sql(st, paste0("l0rawplain_samsung_", tolower(pn))), ")"))
  }
}

## ---- per site-panel flow ----
flow_rows <- list(); cov_rows <- list(); char_rows <- list(); vol_rows <- list()
keysets <- list()
char_summary <- function(dt, group, scope, st, pn, has_prior) {
  age <- as.numeric(dt$age)
  qa <- quantile(age, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE, type = 7)
  out <- data.table(site = st, panel = pn, scope = scope, group = group, n = nrow(dt),
                    inpatient_share = mean(dt$coarse_location == "Inpatient"),
                    outpatient_share = mean(dt$coarse_location == "Outpatient"),
                    unknown_location_share = mean(dt$coarse_location == "Unknown"),
                    female_share = mean(dt$sex == "F"), sex_unknown_n = sum(!dt$sex %chin% c("F", "M")),
                    age_median = qa[2], age_q1 = qa[1], age_q3 = qa[3], age_missing_n = sum(!is.finite(age)),
                    prior_panels_median = NA_real_, prior_panels_q1 = NA_real_, prior_panels_q3 = NA_real_)
  if (has_prior) {
    qp <- quantile(as.numeric(dt$prior_panel_count), c(0.25, 0.5, 0.75), names = FALSE, type = 7)
    out[, `:=`(prior_panels_median = qp[2], prior_panels_q1 = qp[1], prior_panels_q3 = qp[3])]
  }
  out
}
for (st in SITES) for (pn in PANELS) {
  tag <- paste(st, pn, sep = "_"); lt <- tolower(tag)
  say("==== ", tag, " ====")
  vpq <- npath(LOCKED, "derived", "visits", paste0(tag, "_visits.parquet"))
  ## daily dedup as locked (02_split_and_rank.R / 03_build_index_pairs.R)
  dbExecute(con, "DROP TABLE IF EXISTS daily")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE daily AS SELECT * EXCLUDE(daily_row) FROM (",
    "SELECT *, row_number() OVER (PARTITION BY site, panel, patient_key, collection_date ",
    "ORDER BY collection_ts, barcode_key) daily_row FROM read_parquet(", sqlq(vpq), ") WHERE site = ", sqlq(st),
    " AND panel = ", sqlq(pn), ") WHERE daily_row = 1"))
  miss_split <- q1(paste0("SELECT count(*) FROM daily d LEFT JOIN read_parquet(", sqlq(SPLIT_PQ),
                          ") s USING(site, patient_key) WHERE s.patient_key IS NULL"))
  gl$gate("A3-1", st, pn, miss_split, 0, "every daily complete panel has a patient split")
  dbExecute(con, "DROP TABLE IF EXISTS hs")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE hs AS SELECT d.*, s.split, sha256(", sqlq(paste0(ANALYSIS_ID, "|analysis-event|")),
    " || d.site || '|' || d.panel || '|' || d.patient_key || '|' || d.barcode_key || '|' || CAST(d.collection_date AS VARCHAR)) AS index_event_id, ",
    "count(*) OVER (PARTITION BY d.patient_key ORDER BY d.collection_ts, d.barcode_key ",
    "ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW) AS cumulative_panel_count ",
    "FROM daily d JOIN read_parquet(", sqlq(SPLIT_PQ), ") s USING(site, patient_key)"))
  prior_join <- if (st == "Samsung") {
    "h.patient_key = i.patient_key AND h.collection_date < i.collection_date"
  } else {
    paste0("h.patient_key = i.patient_key AND h.collection_ts <= i.collection_ts - INTERVAL '", GAP_H, " hours'")
  }
  dbExecute(con, "DROP TABLE IF EXISTS ch")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE ch AS SELECT i.split, i.patient_key, i.barcode_key, i.index_event_id, i.collection_ts, i.collection_date, ",
    "coalesce(i.sex, 'Unknown') AS sex, CAST(i.age AS DOUBLE) AS age, coalesce(i.coarse_location, 'Unknown') AS coarse_location, ",
    "h.collection_date AS latest_history_date, coalesce(h.cumulative_panel_count, 0) AS prior_panel_count ",
    "FROM hs i ASOF LEFT JOIN hs h ON ", prior_join))
  ## A3-1: L1 and daily panels per split
  l1 <- q("SELECT split, count(DISTINCT patient_key) patients, count(*) daily_complete_visits FROM ch GROUP BY split")
  ref <- split_counts[site == st & panel == pn]
  m <- merge(l1, ref, by = "split", all = TRUE, suffixes = c("", "_locked"))
  gl$gate("A3-1", st, pn, m[, sum(is.na(patients) | is.na(patients_locked) | patients != patients_locked |
                                    daily_complete_visits != daily_complete_visits_locked)], 0,
          "L1 patients and daily complete panels per split equal split_counts.csv")
  ## implementation gate: recomputed prior counts equal the stored index table
  itab <- paste0("ipb.index_", lt)
  chk <- q(paste0("SELECT count(*) n_index, count(c.index_event_id) n_found, ",
                  "sum(CAST(c.prior_panel_count = i.prior_panel_count AND c.latest_history_date = i.latest_history_date ",
                  "AND c.patient_key = i.patient_key AND c.split = i.split AS INTEGER)) n_equal FROM ", itab,
                  " i LEFT JOIN ch c ON c.index_event_id = i.index_event_id"))
  gl$gate("A3-impl-prior", st, pn, chk$n_index - chk$n_equal, 0,
          sprintf("recomputed prior_panel_count, latest_history_date, patient_key and split equal %s for all %d index rows",
                  itab, chk$n_index))
  ## L3: index table vs index manifest
  man <- npath(LOCKED, "derived", "index_events", paste0(tag, "_index_manifest.parquet"))
  l3 <- q(paste0("SELECT split, count(*) specimens, count(DISTINCT patient_key) patients FROM ", itab, " GROUP BY split"))
  l3man <- q(paste0("SELECT split, count(*) specimens FROM read_parquet(", sqlq(man), ") GROUP BY split"))
  mm <- merge(l3, l3man, by = "split", all = TRUE, suffixes = c("", "_manifest"))
  gl$gate("A3-2", st, pn, mm[, sum(is.na(specimens) | is.na(specimens_manifest) | specimens != specimens_manifest)] +
            l3[, sum(specimens != patients)], 0, "L3 (index table rows) equals the index manifest row count per split; one index per patient")
  ## L4: paired recipients (authentic records)
  ppq <- npath(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet"))
  dbExecute(con, "DROP TABLE IF EXISTS l4")
  dbExecute(con, paste0("CREATE TEMP TABLE l4 AS SELECT p.split, p.recipient_event_id, i.patient_key, i.index_event_id ",
                        "FROM read_parquet(", sqlq(ppq), ") p LEFT JOIN ", itab, " i ON i.index_event_id = p.recipient_event_id ",
                        "WHERE p.label = 0"))
  l4n <- q1("SELECT count(*) FROM l4"); l4miss <- q1("SELECT count(*) FROM l4 WHERE index_event_id IS NULL")
  gl$gate("A3-impl-l4", st, pn, l4miss, 0, "every paired recipient is found in the index table")
  ref_l4 <- pair_counts[site == st & panel == pn, all_split_paired_recipient_rows]
  gl$gate("A3-2", st, pn, abs(l4n - ref_l4) + q1("SELECT count(*) - count(DISTINCT patient_key) FROM l4"), 0,
          sprintf("L4 recipients (%d) equal all_split_paired_recipient_rows (%d); one record per patient", l4n, ref_l4))
  ## L0b: staging mapped_long_identity
  dbExecute(con, paste0("ATTACH ", sqlq(npath(LOCKED, "derived", "staging", paste0(tag, ".duckdb"))), " AS stg (READ_ONLY)"))
  dbExecute(con, "DROP TABLE IF EXISTS l0b")
  dbExecute(con, paste0("CREATE TEMP TABLE l0b AS SELECT DISTINCT patient_key, ", split_case("patient_key"),
                        " AS split FROM stg.mapped_long_identity"))
  l0b_raw <- q1("SELECT count(DISTINCT raw_patient_id) FROM stg.mapped_long_identity")
  dbExecute(con, "DETACH stg")
  aud <- fread(file.path(LOCKED, "outputs", "cohort_audit", paste0(tag, "_visit_audit_identity.csv")))
  l0b_n <- q1("SELECT count(*) FROM l0b")
  gl$gate("A3-4", st, pn, abs(l0b_n - aud$reconciled_patient_ids) + abs(l0b_raw - aud$raw_patient_ids), 0,
          sprintf("L0b distinct patient_key %d (raw IDs %d) equals visit_audit_identity reconciled_patient_ids %d (raw %d)",
                  l0b_n, l0b_raw, aud$reconciled_patient_ids, aud$raw_patient_ids))
  ## A3-3: L1 patients found in L0b (hard) and in L0 (otherwise L0 fractions withheld)
  l0tab <- paste0("l0_", lt)
  n_l1 <- q1("SELECT count(DISTINCT patient_key) FROM ch")
  in_l0b <- q1("SELECT count(*) FROM (SELECT DISTINCT patient_key FROM ch) c JOIN l0b USING(patient_key)")
  in_l0 <- q1(paste0("SELECT count(*) FROM (SELECT DISTINCT patient_key FROM ch) c JOIN (SELECT DISTINCT patient_key FROM ",
                     l0tab, ") z USING(patient_key)"))
  gl$gate("A3-3", st, pn, 1 - in_l0b / n_l1, 0.005, sprintf("share of L1 patients found in L0b = %.6f (>= 0.995 required)", in_l0b / n_l1))
  l0_ids_match <- in_l0 / n_l1 >= 0.995
  gl$gate("A3-3-L0", st, pn, 1 - in_l0 / n_l1, 0.005,
          sprintf("share of L1 patients found in L0 = %.6f (>= 0.995 required; otherwise L0 fractions withheld, not a stop)", in_l0 / n_l1),
          pass = TRUE)
  ## restricted-extract check: an extract with the same number of rows for every analyte holds complete panels only
  er <- l0_extract_rows[[tag]]
  restricted <- uniqueN(er$extract_rows) == 1L
  l0_status <- if (restricted) "not estimable from the extract (restricted to complete panels: every analyte has the same number of rows)" else
    if (!l0_ids_match) "withheld (ID systems do not match)" else "estimable"
  say(tag, ": L0 status = ", l0_status)
  ## counts by scope
  latest_audit <- fread(file.path(LOCKED, "outputs", "cohort_audit", paste0(tag, "_index_pair_audit.csv")))
  excl <- as.integer(latest_audit[invariant == "latest_indices_excluded_by_common_feature_filter", observed])
  for (scope in c("all", "test")) {
    wh <- if (scope == "all") "TRUE" else "split = 'test'"
    L0r <- q1(paste0("SELECT count(DISTINCT raw_id) FROM ", l0tab, " WHERE ", wh))
    L0 <- q1(paste0("SELECT count(DISTINCT patient_key) FROM ", l0tab, " WHERE ", wh))
    L0plain <- if (st == "Samsung") q1(paste0("SELECT count(DISTINCT patient_key) FROM l0plain_", lt, " WHERE ", wh)) else NA_real_
    L0b <- q1(paste0("SELECT count(*) FROM l0b WHERE ", wh))
    L1 <- q1(paste0("SELECT count(DISTINCT patient_key) FROM ch WHERE ", wh))
    L2 <- q1(paste0("SELECT count(DISTINCT patient_key) FROM ch WHERE prior_panel_count >= 1 AND ", wh))
    L3 <- q1(paste0("SELECT count(*) FROM ", itab, " WHERE ", wh))
    L4 <- q1(paste0("SELECT count(*) FROM l4 WHERE ", wh))
    est <- l0_status == "estimable"
    flow_rows[[length(flow_rows) + 1L]] <- data.table(
      site = st, panel = pn, scope = scope, l0_status = l0_status,
      L0_raw_ids = if (est) L0r else NA_real_, L0_patients = if (est) L0 else NA_real_,
      L0_patients_plain_numeric_parse = if (est) L0plain else NA_real_,
      L0_patients_as_counted = L0,
      L0b_raw_ids = if (scope == "all") l0b_raw else NA_real_, L0b_patients = L0b,
      L1_patients = L1, L2_patients = L2, L3_index_specimens = L3,
      L3_excluded_by_common_feature_filter = if (scope == "all") excl else NA_integer_,
      L4_paired_recipients = L4,
      frac_L1_of_L0 = if (est) L1 / L0 else NA_real_, frac_L3_of_L1 = L3 / L1, frac_L4_of_L1 = L4 / L1,
      frac_L4_of_L0 = if (est) L4 / L0 else NA_real_, frac_L4_of_L0b = L4 / L0b,
      share_L1_patients_in_L0 = in_l0 / n_l1, share_L1_patients_in_L0b = in_l0b / n_l1)
    ## specimen-level coverage
    cv <- q(paste0("SELECT count(*) daily_panels, sum(CAST(prior_panel_count >= 1 AS INTEGER)) ge1, ",
                   "sum(CAST(prior_panel_count >= 2 AS INTEGER)) ge2 FROM ch WHERE ", wh))
    cov_rows[[length(cov_rows) + 1L]] <- data.table(site = st, panel = pn, scope = scope, daily_complete_panels = cv$daily_panels,
                                                    with_ge1_earlier = cv$ge1, with_ge2_earlier = cv$ge2,
                                                    share_ge1_earlier = cv$ge1 / cv$daily_panels,
                                                    share_ge2_earlier = cv$ge2 / cv$daily_panels)
    ## selection characteristics
    ga <- q(paste0("SELECT sex, age, coarse_location FROM (SELECT *, row_number() OVER (PARTITION BY patient_key ",
                   "ORDER BY collection_ts DESC, barcode_key DESC) rn FROM ch WHERE ", wh, ") WHERE rn = 1"))
    gb <- q(paste0("SELECT sex, age, coarse_location FROM ch WHERE ", wh))
    gc_ <- q(paste0("SELECT sex, age, coarse_location, prior_panel_count FROM ", itab, " WHERE ", wh))
    gd <- q(paste0("SELECT i.sex, i.age, i.coarse_location, i.prior_panel_count FROM ", itab,
                   " i JOIN l4 ON l4.index_event_id = i.index_event_id WHERE ", sub("split", "i.split", wh)))
    char_rows[[length(char_rows) + 1L]] <- rbind(
      char_summary(ga, "a_all_complete_panel_patients_at_latest_panel", scope, st, pn, FALSE),
      char_summary(gb, "b_all_complete_daily_panels", scope, st, pn, FALSE),
      char_summary(gc_, "c_eligible_index_specimens", scope, st, pn, TRUE),
      char_summary(gd, "d_paired_index_specimens", scope, st, pn, TRUE))
  }
  ## daily volume over the study window (all splits)
  dv <- q("SELECT collection_date, sum(CAST(prior_panel_count >= 2 AS INTEGER)) ge2, sum(CAST(prior_panel_count >= 1 AS INTEGER)) ge1 FROM ch GROUP BY collection_date")
  days <- data.table(collection_date = seq(as.Date(WINDOW[[st]][1]), as.Date(WINDOW[[st]][2]), by = "day"))
  dv[, collection_date := as.Date(collection_date)]
  outside <- dv[!collection_date %in% days$collection_date, .N]
  dv <- merge(days, dv, by = "collection_date", all.x = TRUE)
  dv[is.na(ge2), ge2 := 0L][is.na(ge1), ge1 := 0L]
  stopifnot(nrow(dv) == DAYS[[st]], outside == 0L)
  vol <- data.table(site = st, panel = pn, study_days = nrow(dv),
                    panels_ge2_earlier = sum(dv$ge2), mean_per_day_ge2 = mean(dv$ge2),
                    median_per_day_ge2 = median(dv$ge2), p90_per_day_ge2 = quantile(dv$ge2, 0.9, names = FALSE, type = 7),
                    panels_ge1_earlier = sum(dv$ge1), mean_per_day_ge1 = mean(dv$ge1),
                    median_per_day_ge1 = median(dv$ge1), p90_per_day_ge1 = quantile(dv$ge1, 0.9, names = FALSE, type = 7))
  al <- a1_alerts[site == st & panel == pn & abs(assumed_prevalence - 0.001) < 1e-12]
  stopifnot(nrow(al) == 4L)
  for (k in seq_len(nrow(al))) {
    vol_rows[[length(vol_rows) + 1L]] <- cbind(vol, data.table(
      detector = al$detector[k], configuration = al$configuration[k], assumed_prevalence = 0.001,
      alerts_per_10000 = al$alerts_per_10000[k], alerts_per_10000_ci_lower = al$alerts_per_10000_ci_lower[k],
      alerts_per_10000_ci_upper = al$alerts_per_10000_ci_upper[k],
      expected_alerts_per_day = vol$mean_per_day_ge2 * al$alerts_per_10000[k] / 10000,
      expected_alerts_per_day_ci_lower = vol$mean_per_day_ge2 * al$alerts_per_10000_ci_lower[k] / 10000,
      expected_alerts_per_day_ci_upper = vol$mean_per_day_ge2 * al$alerts_per_10000_ci_upper[k] / 10000,
      expected_true_alerts_per_day = vol$mean_per_day_ge2 * al$true_alerts_per_10000[k] / 10000,
      expected_false_alerts_per_day = vol$mean_per_day_ge2 * al$false_alerts_per_10000[k] / 10000))
  }
  ## key sets for the hospital-level unions
  dbExecute(con, paste0("CREATE TEMP TABLE keys_l4_", lt, " AS SELECT DISTINCT patient_key, split FROM l4"))
  dbExecute(con, paste0("CREATE TEMP TABLE keys_l1_", lt, " AS SELECT DISTINCT patient_key, split FROM ch"))
  dbExecute(con, paste0("CREATE TEMP TABLE keys_l0b_", lt, " AS SELECT patient_key, split FROM l0b"))
  keysets[[tag]] <- list(l0_status = l0_status, restricted = restricted)
}

## ---- hospital level: unions across the three panels ----
for (st in SITES) for (scope in c("all", "test")) {
  ls <- tolower(st); wh <- if (scope == "all") "TRUE" else "split = 'test'"
  uni <- function(prefix) q1(paste0("SELECT count(DISTINCT patient_key) FROM (",
                                    paste0("SELECT patient_key, split FROM ", prefix, ls, "_", tolower(PANELS), collapse = " UNION ALL "),
                                    ") WHERE ", wh))
  restricted_panels <- PANELS[vapply(PANELS, function(p) keysets[[paste(st, p, sep = "_")]]$restricted, logical(1))]
  note <- if (length(restricted_panels)) paste0("lower bound: the ", paste(restricted_panels, collapse = "/"),
                                                " extract is restricted to complete panels") else "all three extracts unrestricted"
  U0 <- uni("l0_"); U4 <- uni("keys_l4_"); U1 <- uni("keys_l1_"); U0b <- uni("keys_l0b_")
  flow_rows[[length(flow_rows) + 1L]] <- data.table(
    site = st, panel = "All panels (union)", scope = scope, l0_status = note,
    L0_patients = U0, L0_patients_as_counted = U0, L0b_patients = U0b, L1_patients = U1, L4_paired_recipients = U4,
    frac_L1_of_L0 = U1 / U0, frac_L4_of_L1 = U4 / U1, frac_L4_of_L0 = U4 / U0, frac_L4_of_L0b = U4 / U0b)
}
gl$write()
say("All A3 gates passed. Writing results.")
flow <- rbindlist(flow_rows, fill = TRUE)
fwrite(flow, file.path(RES, "a3_cohort_flow.csv"))
fwrite(rbindlist(cov_rows), file.path(RES, "a3_specimen_coverage.csv"))
fwrite(rbindlist(char_rows), file.path(RES, "a3_selection_characteristics.csv"))
fwrite(rbindlist(vol_rows), file.path(RES, "a3_daily_volume.csv"))
fwrite(rbindlist(l0_extract_rows, fill = TRUE), file.path(AW, "logs", "12_a3_l0_extract_rows_per_analyte.csv"))
say(sprintf("A3 complete (%.1f s)", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
