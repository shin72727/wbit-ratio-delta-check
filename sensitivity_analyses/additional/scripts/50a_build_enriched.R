# A8 part (c), enriched neural network (Supplemental Table 15), stage 1: BUILD (no model training).
# Additional analysis.
# Files: scripts 50_*, roots under roots_enriched/, results enriched_*.csv.
#
# Shadow roots roots_enriched/A8_ENR_{panel} (both sites in one root; locked trainer, locked seed
# 20260822, locked --categorical default). Per record:
#   conv__aXX          raw differences (locked values)
#   conv__cur__aXX     current analyte values of the record's current specimen (the donor's
#                      specimen for simulated records; donor_event_id = recipient_event_id for
#                      authentic records), index tables current__aXX (read only)
#   conv__interval_days prior-to-current interval of the recipient, collection_date -
#                      latest_history_date (days), index tables
#   ratio_conv__       the locked ICC-selected ratios (locked values)
# Configuration conventional = "enriched"; ratio_augmented = "enriched + ratios". Because the
# previous values equal current values minus the differences, the enriched network has the
# complete current and previous levels.
# Gates (A8-3, build part): core, conv__a* and ratio_conv__* identical to the locked parquets;
# current (donor) - previous (recipient) equals conv__ (<= 1e-9); interval >= 1 day for every
# record; donor, recipient and record share the collection date; configs byte-identical to the
# locked config. The contract dry run (40b) then checks the retained predictors
# (age + raw + current + interval (+ ratios)).
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
t_start <- Sys.time()
cat("A8c build started", format(t_start), "\n")
ROOTS <- file.path(AW, "roots_enriched")
dir.create(ROOTS, recursive = TRUE, showWarnings = FALSE)
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
stopifnot(as.integer(cfg$seeds$fnn) == 20260822L)
SITES <- c("Samsung", "Ilsan")
PANELS <- c("LFT", "TFT")
CORE <- c("site", "panel", "split", "pair_id", "record_id", "recipient_event_id",
          "donor_event_id", "label", "patient_key", "collection_date", "coarse_location",
          "age", "sex", "department")
panel_analytes <- function(pn) sprintf("a%02d", seq_along(cfg$panels[[pn]]$analytes))
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
qi <- function(x) paste0("\"", x, "\"")
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
locked_paired <- function(st, pn) npath(LOCKED, "derived", "modeling", paste0(st, "_", pn, "_paired.parquet"))
index_tbl <- function(st, pn) paste0("ib.index_", tolower(st), "_", tolower(pn))

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
dbExecute(con, paste0("ATTACH ", sqlq(npath(LOCKED, "derived", "index_pair_build.duckdb")),
                      " AS ib (READ_ONLY)"))

gate_rows <- list()
GATE_FILE <- file.path(AW, "logs", "50a_build_gates.csv")
write_gates <- function() if (length(gate_rows)) fwrite(rbindlist(gate_rows, fill = TRUE), GATE_FILE)
gate <- function(name, site, panel, value, tol, detail = "") {
  passed <- isTRUE(is.finite(value) && value <= tol)
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(
    stage = "build", gate = name, site = site, panel = panel, value = value, tolerance = tol,
    passed = passed, detail = detail)
  cat(sprintf("[gate %s] %s %s: value=%.3g tol=%.3g -> %s %s\n", name, site, panel, value, tol,
              if (passed) "PASS" else "FAIL", detail))
  if (!passed) { write_gates(); stop("Gate ", name, " FAILED for ", site, " ", panel, ": ", detail) }
  invisible(TRUE)
}

manifest_rows <- list(); expected_rows <- list(); record_rows <- list(); interval_rows <- list()
locked_cfg_path <- file.path(LOCKED, "config", "analysis_config.json")
for (pn in PANELS) {
  rn <- paste0("A8_ENR_", pn)
  root <- file.path(ROOTS, rn)
  dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
  dst <- file.path(root, "config", "analysis_config.json")
  stopifnot(file.copy(locked_cfg_path, dst, overwrite = TRUE))
  gate("config_identical_to_locked", rn, pn,
       as.numeric(!(unname(tools::md5sum(dst)) == unname(tools::md5sum(locked_cfg_path)) &&
                    identical(fromJSON(dst, simplifyVector = FALSE), cfg))), 0,
       "byte-identical copy; parsed JSON identical (no change for A8c)")
  an <- panel_analytes(pn)
  for (st in SITES) {
    tag <- paste0(st, "_", pn)
    lk_cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(", sqlq(locked_paired(st, pn)), ")"))$column_name
    ratio_cols <- grep("^ratio_conv__", lk_cols, value = TRUE)
    fids <- sub("^ratio_conv__", "", ratio_cols)
    sel <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(tag, "_selected.csv")), encoding = "UTF-8")
    gate("ratio_list_equals_locked_selection", st, pn, as.numeric(!setequal(fids, sel$feature_id) ||
         length(fids) != as.integer(cfg$selected_ratio_counts[[pn]])), 0, paste(fids, collapse = ","))
    dbExecute(con, "DROP TABLE IF EXISTS erec")
    dbExecute(con, paste0(
      "CREATE TEMP TABLE erec AS SELECT p.record_id,",
      paste0("CAST(s.current__", an, " AS DOUBLE) AS cur__", an, collapse = ","), ",",
      paste0("CAST(s.current__", an, " AS DOUBLE)-r.previous__", an, " AS rc__", an, collapse = ","), ",",
      paste0("p.conv__", an, " AS st__", an, collapse = ","), ",",
      "CAST(date_diff('day', r.latest_history_date, r.collection_date) AS DOUBLE) AS interval_days,",
      "p.collection_date AS p_date, r.collection_date AS r_date, s.collection_date AS s_date,",
      "p.recipient_event_id, p.split, p.\"label\" AS label",
      " FROM read_parquet(", sqlq(locked_paired(st, pn)), ") p",
      " JOIN ", index_tbl(st, pn), " s ON p.donor_event_id=s.index_event_id",
      " JOIN ", index_tbl(st, pn), " r ON p.recipient_event_id=r.index_event_id"))
    n_lk <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(", sqlq(locked_paired(st, pn)), ")"))$n
    n_e <- dbGetQuery(con, "SELECT count(*) n, count(DISTINCT record_id) nd FROM erec")
    gate("A8-3_join_rows", st, pn, abs(n_e$n - n_lk) + abs(n_e$nd - n_lk), 0,
         sprintf("%d records joined to donor and recipient index rows", n_e$n))
    v <- dbGetQuery(con, paste0("SELECT max(greatest(", paste0("abs(rc__", an, "-st__", an, ")", collapse = ","),
                                ")) mx FROM erec"))$mx
    gate("A8-3_current_minus_previous_equals_conv", st, pn, v, 1e-9,
         "max|current (record's specimen) - previous (recipient) - conv__|")
    iv <- dbGetQuery(con, paste0("SELECT count(*) FILTER (WHERE NOT (interval_days>=1)) bad, ",
                                 "count(*) FILTER (WHERE NOT (p_date=r_date AND p_date=s_date)) baddate, ",
                                 "count(*) FILTER (WHERE NOT (", paste0("isfinite(cur__", an, ")", collapse = " AND "),
                                 ")) badcur FROM erec"))
    gate("A8-3_interval_at_least_1_day", st, pn, iv$bad, 0, "records with interval < 1 day or missing")
    gate("A8-3_same_collection_date", st, pn, iv$baddate, 0, "record, recipient and donor share the collection date")
    gate("A8-3_current_values_finite", st, pn, iv$badcur, 0, "non-finite current analyte values")
    iv_rec <- dbGetQuery(con, "SELECT count(*) n FROM (SELECT recipient_event_id, count(DISTINCT interval_days) k FROM erec GROUP BY 1 HAVING k<>1)")$n
    gate("A8-3_interval_shared_by_recipient_records", st, pn, iv_rec, 0, "")
    interval_rows[[tag]] <- as.data.table(dbGetQuery(con, paste0(
      "SELECT ", sqlq(st), " AS site, ", sqlq(pn), " AS panel, split, count(*) records, ",
      "min(interval_days) min_days, quantile_cont(interval_days, 0.5) median_days, max(interval_days) max_days ",
      "FROM erec GROUP BY split ORDER BY split")))

    sel_sql <- c(paste0("p.", qi(CORE)),
                 paste0("p.conv__", an),
                 paste0("e.cur__", an, " AS conv__cur__", an),
                 "e.interval_days AS conv__interval_days",
                 paste0("p.ratio_conv__", fids))
    outp <- normalizePath(file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet")),
                          winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0(
      "COPY (SELECT ", paste(sel_sql, collapse = ","), " FROM read_parquet(", sqlq(locked_paired(st, pn)), ") p",
      " JOIN erec e ON p.record_id=e.record_id ORDER BY p.split, p.pair_id, p.recipient_event_id, p.\"label\")",
      " TO ", sqlq(outp), " (FORMAT PARQUET, COMPRESSION ZSTD)"))

    ## read back
    sh <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(outp), ")")))
    lk <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(locked_paired(st, pn)), ")")))
    gate("A8-3_row_order_and_count", st, pn, as.numeric(!identical(sh$record_id, lk$record_id)), 0,
         sprintf("%d records in the locked parquet order", nrow(sh)))
    cmp <- c(CORE, paste0("conv__", an), ratio_cols)
    bad <- cmp[!vapply(cmp, function(cc) identical(sh[[cc]], lk[[cc]]), TRUE)]
    gate("A8-3_conv_and_ratio_identical_to_locked", st, pn, length(bad), 0,
         if (length(bad)) paste(bad, collapse = ",") else sprintf("%d columns identical (core, conv__a*, ratio_conv__)", length(cmp)))
    er <- as.data.table(dbGetQuery(con, "SELECT * FROM erec")); setkey(er, record_id)
    shk <- copy(sh); setkey(shk, record_id)
    dcur <- max(vapply(an, function(a) max(abs(shk[[paste0("conv__cur__", a)]] - er[[paste0("cur__", a)]])), 0))
    gate("current_values_written", st, pn, dcur + max(abs(shk$conv__interval_days - er$interval_days)), 0, "")
    nf <- sum(vapply(grep("^(conv__|ratio_conv__|age$)", names(sh), value = TRUE), function(cc) sum(!is.finite(sh[[cc]])), 0))
    gate("predictors_finite", st, pn, nf, 0, "")
    record_rows[[tag]] <- sh[, .(records_key = paste0("ENR_", pn), site = st, split, record_id, origin = paste0(st, "_", split))]
    dbExecute(con, "DROP TABLE IF EXISTS erec")
  }
  ## expected predictors in the order of the two-file union (trainer: union_by_name, files sorted)
  files <- sort(normalizePath(Sys.glob(file.path(root, "derived", "modeling", "*_paired.parquet")), winslash = "/"),
                method = "radix")
  files <- files[order(tolower(files))]
  union_cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet([", paste(sqlq(files), collapse = ","),
                                       "], union_by_name=true)"))$column_name
  for (st in SITES) {
    lk_cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(", sqlq(locked_paired(st, pn)), ")"))$column_name
    own_ratio <- grep("^ratio_conv__", lk_cols, value = TRUE)
    conv_u <- union_cols[startsWith(union_cols, "conv__")]
    ratio_u <- union_cols[startsWith(union_cols, "ratio_conv__")]
    ratio_u <- ratio_u[ratio_u %in% own_ratio]
    want_conv <- c(paste0("conv__", an), paste0("conv__cur__", an), "conv__interval_days")
    gate("enriched_conv_columns", st, pn, as.numeric(!identical(conv_u, want_conv)), 0,
         sprintf("conv__ prefix = %d raw + %d current + interval", length(an), length(an)))
    for (cf in c("conventional", "ratio_augmented")) {
      expected_rows[[length(expected_rows) + 1L]] <- data.table(
        root_name = rn, site = st, configuration = cf,
        predictors = paste(c("age", conv_u, if (cf == "ratio_augmented") ratio_u), collapse = ";"))
    }
  }
  manifest_rows[[pn]] <- data.table(
    root_name = rn, run_group = "ENR", train_site = "Samsung Ilsan", test_site = "Samsung Ilsan", panel = pn,
    sites = "Samsung Ilsan", configurations = "conventional ratio_augmented",
    categorical = "coarse_location sex department", seed = 20260822L, paired_glob = "",
    records_key = paste0("ENR_", pn), compare_locked = FALSE,
    root_path = normalizePath(root, winslash = "/"))
}
fwrite(rbindlist(manifest_rows), file.path(ROOTS, "manifest.csv"))
ex <- rbindlist(expected_rows)
fwrite(ex, file.path(ROOTS, "expected_predictors.csv"))
print(as.data.frame(ex[, .(root_name, site, configuration, n = lengths(strsplit(predictors, ";")))]), row.names = FALSE)
recs <- rbindlist(record_rows)
dbWriteTable(con, "exp_recs", as.data.frame(recs), overwrite = TRUE)
er <- normalizePath(file.path(ROOTS, "expected_records.parquet"), winslash = "/", mustWork = FALSE)
if (file.exists(er)) file.remove(er)
dbExecute(con, paste0("COPY (SELECT * FROM exp_recs ORDER BY records_key, site, split, record_id) TO ", sqlq(er),
                      " (FORMAT PARQUET)"))
fwrite(rbindlist(interval_rows), file.path(AW, "logs", "50a_interval_summary.csv"))
write_gates()
cat(sprintf("\nA8c build: all %d gates passed. Runtime %.1f s\n", length(gate_rows),
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
