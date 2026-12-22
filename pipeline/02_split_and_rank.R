source("<analysis root>/scripts/common.R")

root <- analysis_root()
.libPaths(c(file.path(root, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
  library(digest)
})

cfg <- load_config()
ensure_dirs(file.path(root, "derived"),
            file.path(root, "outputs", "cohort_audit"),
            file.path(root, "outputs", "feature_rankings"),
            file.path(root, "logs"))
log_file <- file.path(root, "logs", "02_split_and_rank.log")
db_path <- file.path(root, "derived", "analysis.duckdb")
split_parquet <- file.path(root, "derived", "patient_splits.parquet")
if (any(file.exists(c(log_file, db_path, split_parquet)))) {
  stop("Split/ranking outputs already exist; refusing to overwrite")
}

visit_paths <- unlist(lapply(names(cfg$panels), function(panel) {
  lapply(names(cfg$sites), function(site) {
    p <- file.path(root, "derived", "visits", paste0(site, "_", panel, "_visits.parquet"))
    normalizePath(p, winslash = "/", mustWork = TRUE)
  })
}), use.names = FALSE)
path_list_sql <- paste(sql_string(visit_paths), collapse = ",")

con <- dbConnect(duckdb(), dbdir = db_path, read_only = FALSE)
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
dbExecute(con, paste0(
  "CREATE VIEW all_visits AS SELECT * FROM read_parquet([", path_list_sql,
  "], union_by_name=true)"
))
dbExecute(con, paste0(
  "CREATE VIEW daily_visits AS ",
  "SELECT * EXCLUDE(daily_row) FROM (",
  "SELECT *, row_number() OVER (PARTITION BY site,panel,patient_key,collection_date ",
  "ORDER BY collection_ts,barcode_key) AS daily_row FROM all_visits",
  ") WHERE daily_row=1"
))

pct <- unlist(cfg$split_percentages, use.names = TRUE)
train_cut <- as.integer(pct[["train"]])
validation_cut <- train_cut + as.integer(pct[["validation"]])
salt <- cfg$split_hash_salt
dbExecute(con, paste0(
  "CREATE TABLE patient_splits AS ",
  "SELECT site, patient_key, split_bucket, ",
  "CASE WHEN split_bucket<", train_cut, " THEN 'train' ",
  "WHEN split_bucket<", validation_cut, " THEN 'validation' ELSE 'test' END AS split ",
  "FROM (SELECT DISTINCT site,patient_key, ",
  "hash(", sql_string(salt), " || '|' || patient_key) % 100 AS split_bucket ",
  "FROM all_visits)"
))
split_sql_path <- paste0(normalizePath(dirname(split_parquet), winslash = "/", mustWork = TRUE),
                         "/", basename(split_parquet))
dbExecute(con, paste0(
  "COPY (SELECT * FROM patient_splits ORDER BY site,patient_key) TO ",
  sql_string(split_sql_path), " (FORMAT PARQUET, COMPRESSION ZSTD)"
))

split_audit <- as.data.table(dbGetQuery(con, paste0(
  "SELECT v.site,v.panel,s.split,count(DISTINCT v.patient_key) AS patients,",
  "count(*) AS daily_complete_visits FROM daily_visits v JOIN patient_splits s ",
  "USING(site,patient_key) GROUP BY v.site,v.panel,s.split ORDER BY v.site,v.panel,s.split"
)))
fwrite(split_audit, file.path(root, "outputs", "cohort_audit", "split_counts.csv"))

icc_from_vector <- function(x, group_id) {
  ok <- is.finite(x)
  if (!any(ok)) return(list(icc = NA_real_, observations = 0L, repeated_patients = 0L,
                            total_patients = 0L))
  dt <- data.table(g = group_id[ok], x = x[ok])
  agg <- dt[, .(n = .N, s = sum(x), ss = sum(x * x)), by = g]
  total_patients <- nrow(agg)
  agg <- agg[n >= 2]
  m <- nrow(agg)
  if (m < 2L) return(list(icc = NA_real_, observations = sum(agg$n),
                          repeated_patients = m, total_patients = total_patients))
  N <- sum(agg$n)
  grand <- sum(agg$s) / N
  group_mean <- agg$s / agg$n
  ss_between <- sum(agg$n * (group_mean - grand)^2)
  ss_within <- sum(pmax(agg$ss - (agg$s^2 / agg$n), 0))
  ms_between <- ss_between / (m - 1)
  ms_within <- ss_within / (N - m)
  k0 <- (N - sum(agg$n^2) / N) / (m - 1)
  denominator <- ms_between + (k0 - 1) * ms_within
  icc <- if (is.finite(denominator) && denominator != 0) {
    (ms_between - ms_within) / denominator
  } else NA_real_
  list(icc = icc, observations = N, repeated_patients = m,
       total_patients = total_patients)
}

ranking_rows <- list()
selected_rows <- list()
for (site in names(cfg$sites)) {
  for (panel in names(cfg$panels)) {
    tag <- paste(site, panel, sep = "_")
    dict <- panel_dictionary(cfg, panel)
    analyte_cols <- dict$analyte_id
    query <- paste0(
      "SELECT v.patient_key,v.collection_ts,", paste(analyte_cols, collapse = ","),
      " FROM daily_visits v JOIN patient_splits s USING(site,patient_key) ",
      "WHERE v.site=", sql_string(site), " AND v.panel=", sql_string(panel),
      " AND s.split='train' ORDER BY v.patient_key,v.collection_ts,v.barcode_key"
    )
    log_line("Loading authentic training visits for ", tag, log_file = log_file)
    d <- as.data.table(dbGetQuery(con, query))
    if (!nrow(d)) stop("No training visits for ", tag)
    group_id <- rleid(d$patient_key)
    X <- as.matrix(d[, ..analyte_cols])
    storage.mode(X) <- "double"

    pair_idx <- as.data.table(t(combn(seq_along(analyte_cols), 2)))
    setnames(pair_idx, c("i", "j"))
    out <- vector("list", nrow(pair_idx))
    for (k in seq_len(nrow(pair_idx))) {
      i <- pair_idx$i[k]
      j <- pair_idx$j[k]
      positive <- is.finite(X[, i]) & is.finite(X[, j]) & X[, i] > 0 & X[, j] > 0
      x <- rep(NA_real_, nrow(X))
      x[positive] <- log(X[positive, i]) - log(X[positive, j])
      z <- icc_from_vector(x, group_id)
      out[[k]] <- data.table(
        site = site, panel = panel,
        feature_id = paste0("lr__", analyte_cols[i], "__", analyte_cols[j]),
        numerator_id = analyte_cols[i], denominator_id = analyte_cols[j],
        numerator = dict$analyte[i], denominator = dict$analyte[j],
        positive_fraction = mean(positive), icc = z$icc,
        observations = z$observations,
        repeated_patients = z$repeated_patients,
        total_patients_with_valid_values = z$total_patients
      )
    }
    rank_dt <- rbindlist(out)
    min_positive <- as.numeric(cfg$ratio_minimum_positive_fraction)
    min_patients <- as.integer(cfg$ratio_minimum_repeated_patients)
    rank_dt[, eligible := positive_fraction >= min_positive &
              repeated_patients >= min_patients & is.finite(icc)]
    setorder(rank_dt, -eligible, -icc, feature_id)
    rank_dt[, rank_all := seq_len(.N)]
    rank_dt[eligible == TRUE, rank_eligible := seq_len(.N)]
    top_n <- as.integer(cfg$selected_ratio_counts[[panel]])
    selected <- rank_dt[eligible == TRUE][seq_len(min(top_n, .N))]
    if (nrow(selected) < top_n) {
      stop(tag, " has only ", nrow(selected), " eligible ratios; expected ", top_n)
    }
    selected[, selected_order := seq_len(.N)]
    fwrite(rank_dt, file.path(root, "outputs", "feature_rankings", paste0(tag, "_icc.csv")))
    fwrite(selected, file.path(root, "outputs", "feature_rankings", paste0(tag, "_selected.csv")))
    ranking_rows[[tag]] <- rank_dt
    selected_rows[[tag]] <- selected
    log_line("Ranked ", nrow(rank_dt), " canonical log-ratios for ", tag,
             "; selected ", paste(selected$feature_id, collapse = ", "),
             log_file = log_file)
    rm(d, X, group_id, rank_dt, selected, out)
    gc(verbose = FALSE)
  }
}

all_rankings <- rbindlist(ranking_rows, fill = TRUE)
all_selected <- rbindlist(selected_rows, fill = TRUE)
fwrite(all_rankings, file.path(root, "outputs", "feature_rankings", "all_icc_rankings.csv"))
fwrite(all_selected, file.path(root, "outputs", "feature_rankings", "all_selected_ratios.csv"))

manifest <- data.table(
  artefact = c("patient_splits", "all_icc_rankings", "all_selected_ratios"),
  path = c(split_parquet,
           file.path(root, "outputs", "feature_rankings", "all_icc_rankings.csv"),
           file.path(root, "outputs", "feature_rankings", "all_selected_ratios.csv")))
manifest[, sha256 := vapply(path, digest, character(1), algo = "sha256",
                            file = TRUE, serialize = FALSE)]
fwrite(manifest, file.path(root, "outputs", "manifests", "split_and_feature_hashes.csv"))
dbExecute(con, "CHECKPOINT")
log_line("Patient split and training-only ICC ranking complete", log_file = log_file)

