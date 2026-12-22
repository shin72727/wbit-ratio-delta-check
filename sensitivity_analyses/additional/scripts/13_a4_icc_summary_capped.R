# A4. ICC data summary and capped-ICC sensitivity (no retraining): Supplemental Table 21.
#
# Data: identity-final visits joined to patient_splits (split = train), daily dedup exactly as in
# 02_split_and_rank.R (one panel per patient per calendar day, first by collection_ts, barcode_key);
# rows ordered by patient_key, collection_ts, barcode_key as in the locked ranking query.
# Variants: ALL (locked estimator, reproduction), LATEST2, LATEST5 (each patient's most recent 2 or 5 daily
# panels, order collection_ts DESC, barcode_key DESC, cap applied before the per-ratio validity filter),
# EQUAL (equal patient weight). Ranking among the locked-eligible ratios only; ties by feature_id.
# Robustness label (Supplemental Table 21 footnote): CBC and LFT, >= 9 of the 10 selected ratios kept and
# Spearman rho >= 0.90; TFT (3 eligible ratios), unchanged order.
# Gates: A4-verbatim (icc_from_vector identical to the locked function), A4-1 (ALL reproduces the locked
# ICC <= 1e-10 and observations/repeated_patients exactly), A4-2 (training patients and panels equal
# split_counts.csv). No model is retrained.
# Reads the locked workspace READ-ONLY; writes only under additional_analyses.

t_start <- Sys.time()
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "common_draws.R"))
source(file.path(AW, "scripts", "icc_from_vector.R"))
RES <- file.path(AW, "results")
LOG <- file.path(AW, "logs", "13_a4_icc_summary_capped.log")
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...))
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
out_files <- file.path(RES, c("a4_icc_data_summary.csv", "a4_icc_variant_rankings.csv", "a4_icc_variant_summary.csv", "a4_gates.csv"))
existing <- out_files[file.exists(out_files)]
if (length(existing)) stop("A4 outputs already exist: ", paste(existing, collapse = "; "))
gl <- new_gate_log(file.path(RES, "a4_gates.csv"))
say("A4 ICC summary started")

## ---- gate: icc_from_vector is a verbatim copy of the locked function ----
load_def <- function(path, name) {
  env <- new.env(parent = baseenv())
  for (e in parse(path, keep.source = FALSE, encoding = "UTF-8")) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) && as.character(e[[2L]]) == name) eval(e, env)
  }
  get(name, envir = env)
}
locked_fn <- load_def(file.path(LOCKED, "scripts", "02_split_and_rank.R"), "icc_from_vector")
gl$gate("A4-verbatim", "all", "-", as.numeric(!identical(deparse(locked_fn), deparse(icc_from_vector))), 0,
        "deparsed scripts/icc_from_vector.R identical to icc_from_vector in locked 02_split_and_rank.R")

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
rank_locked <- fread(file.path(LOCKED, "outputs", "feature_rankings", "all_icc_rankings.csv"), encoding = "UTF-8")
split_counts <- fread(file.path(LOCKED, "outputs", "cohort_audit", "split_counts.csv"))
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
SPLIT_PQ <- normalizePath(file.path(LOCKED, "derived", "patient_splits.parquet"), winslash = "/", mustWork = TRUE)

## equal-patient-weight estimator (A4, variant 4)
icc_equal <- function(x, group_id) {
  ok <- is.finite(x)
  dt <- data.table(g = group_id[ok], x = x[ok])
  agg <- dt[, .(n = .N, mu = mean(x), s2 = if (.N >= 2L) var(x) else NA_real_), by = g]
  agg <- agg[n >= 2]
  m <- nrow(agg)
  if (m < 2L) return(list(icc = NA_real_, observations = sum(agg$n), repeated_patients = m))
  sw2 <- mean(agg$s2)
  sb2 <- var(agg$mu) - mean(agg$s2 / agg$n)
  list(icc = sb2 / (sb2 + sw2), observations = sum(agg$n), repeated_patients = m)
}
log_ratio <- function(X, i, j) {
  positive <- is.finite(X[, i]) & is.finite(X[, j]) & X[, i] > 0 & X[, j] > 0
  x <- rep(NA_real_, nrow(X))
  x[positive] <- log(X[positive, i]) - log(X[positive, j])
  x
}

summary_rows <- list(); rank_rows <- list(); var_rows <- list()
for (st in c("Samsung", "Ilsan")) for (pn in c("CBC", "LFT", "TFT")) {
  tag <- paste(st, pn, sep = "_")
  an <- unlist(cfg$panels[[pn]]$analytes, use.names = FALSE)
  analyte_cols <- sprintf("a%02d", seq_along(an))
  vpq <- normalizePath(file.path(LOCKED, "derived", "visits", paste0(tag, "_visits.parquet")), winslash = "/", mustWork = TRUE)
  d <- as.data.table(dbGetQuery(con, paste0(
    "WITH daily_visits AS (SELECT * EXCLUDE(daily_row) FROM (SELECT *, row_number() OVER (PARTITION BY site, panel, ",
    "patient_key, collection_date ORDER BY collection_ts, barcode_key) AS daily_row FROM read_parquet(", sqlq(vpq),
    ")) WHERE daily_row = 1) ",
    "SELECT v.patient_key, v.collection_ts, v.barcode_key, v.collection_date, ", paste0("v.", analyte_cols, collapse = ", "),
    " FROM daily_visits v JOIN read_parquet(", sqlq(SPLIT_PQ), ") s USING(site, patient_key) ",
    "WHERE v.site = ", sqlq(st), " AND v.panel = ", sqlq(pn), " AND s.split = 'train' ",
    "ORDER BY v.patient_key, v.collection_ts, v.barcode_key")))
  ## A4-2
  ref <- split_counts[site == st & panel == pn & split == "train"]
  gl$gate("A4-2", st, pn, abs(uniqueN(d$patient_key) - ref$patients) + abs(nrow(d) - ref$daily_complete_visits), 0,
          sprintf("training patients %d and daily panels %d vs split_counts.csv %d / %d", uniqueN(d$patient_key), nrow(d),
                  ref$patients, ref$daily_complete_visits))
  group_id <- rleid(d$patient_key)
  X <- as.matrix(d[, ..analyte_cols]); storage.mode(X) <- "double"
  ## data summary (panel level)
  cnt <- d[, .N, by = patient_key]
  contrib <- cnt[N >= 2]
  m_p <- nrow(contrib); N_p <- sum(contrib$N)
  top_k <- ceiling(0.1 * m_p)
  top <- contrib[order(-N, patient_key, method = "radix")][seq_len(top_k)]
  d[, prev_date := shift(collection_date), by = patient_key]
  gaps <- as.numeric(d$collection_date - d$prev_date); gaps <- gaps[!is.na(gaps)]
  qn <- quantile(contrib$N, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  qg <- quantile(gaps, c(0.25, 0.5, 0.75, 0.9), names = FALSE, type = 7)
  k0 <- (N_p - sum(contrib$N^2) / N_p) / (m_p - 1)
  lr <- rank_locked[rank_locked$site == st & rank_locked$panel == pn]
  el <- lr[lr$eligible == TRUE]
  summary_rows[[tag]] <- data.table(
    site = st, panel = pn, training_patients_ge1_panel = nrow(cnt), training_daily_panels = nrow(d),
    contributing_patients_m = m_p, contributing_panels_N = N_p,
    panels_per_contributing_patient_median = qn[2], panels_per_contributing_patient_q1 = qn[1],
    panels_per_contributing_patient_q3 = qn[3], panels_per_contributing_patient_max = max(contrib$N),
    top10pct_patients_n = top_k, top10pct_share_of_N = sum(top$N) / N_p,
    consecutive_intervals_n = length(gaps), interval_days_median = qg[2], interval_days_q1 = qg[1], interval_days_q3 = qg[3],
    interval_days_p90 = qg[4], interval_share_le7d = mean(gaps <= 7), interval_share_gt365d = mean(gaps > 365),
    interval_days_min = min(gaps), k0_locked_estimator = k0,
    cap_none = TRUE, eligible_ratios = nrow(el), candidate_ratios = nrow(lr),
    per_ratio_N_min_eligible = min(el$observations), per_ratio_N_max_eligible = max(el$observations),
    per_ratio_m_min_eligible = min(el$repeated_patients), per_ratio_m_max_eligible = max(el$repeated_patients))
  ## capped subsets (cap applied to panels before the per-ratio validity filter)
  ## recency rank within patient: 1 = most recent (collection_ts DESC, barcode_key DESC)
  d[, recency := {
    o <- order(collection_ts, barcode_key, decreasing = TRUE, method = "radix")
    r <- integer(.N); r[o] <- seq_len(.N); r
  }, by = patient_key]
  sub_idx <- list(LATEST2 = which(d$recency <= 2L), LATEST5 = which(d$recency <= 5L))
  ## ratios
  pair_idx <- t(combn(seq_along(analyte_cols), 2))
  res <- list()
  for (k in seq_len(nrow(pair_idx))) {
    i <- pair_idx[k, 1]; j <- pair_idx[k, 2]
    fid <- paste0("lr__", analyte_cols[i], "__", analyte_cols[j])
    x <- log_ratio(X, i, j)
    z_all <- icc_from_vector(x, group_id)
    out <- list(data.table(feature_id = fid, variant = "ALL", icc = z_all$icc, observations = z_all$observations,
                           repeated_patients = z_all$repeated_patients))
    for (v in names(sub_idx)) {
      ii <- sub_idx[[v]]
      zc <- icc_from_vector(x[ii], rleid(d$patient_key[ii]))
      out[[length(out) + 1L]] <- data.table(feature_id = fid, variant = v, icc = zc$icc, observations = zc$observations,
                                            repeated_patients = zc$repeated_patients)
    }
    ze <- icc_equal(x, group_id)
    out[[length(out) + 1L]] <- data.table(feature_id = fid, variant = "EQUAL", icc = ze$icc, observations = ze$observations,
                                          repeated_patients = ze$repeated_patients)
    res[[k]] <- rbindlist(out)
  }
  res <- rbindlist(res)
  res[, `:=`(site = st, panel = pn)]
  ## A4-1: ALL reproduces the locked ICC and counts for every candidate ratio
  chk <- merge(res[variant == "ALL"], lr[, .(feature_id, icc_locked = icc, obs_locked = observations, m_locked = repeated_patients)],
               by = "feature_id", all = TRUE)
  stopifnot(nrow(chk) == nrow(lr))
  icc_diff <- chk[is.finite(icc_locked) | is.finite(icc), max(abs(icc - icc_locked))]
  count_diff <- chk[, sum(observations != obs_locked | repeated_patients != m_locked | is.na(icc) != is.na(icc_locked))]
  gl$gate("A4-1", st, pn, icc_diff, 1e-10, sprintf("ALL vs locked all_icc_rankings.csv ICC (%d ratios)", nrow(chk)))
  gl$gate("A4-1", st, pn, count_diff, 0, "ALL observations and repeated_patients equal all_icc_rankings.csv")
  ## rankings among locked-eligible ratios only (eligibility not recomputed); ties by feature_id
  res <- res[feature_id %chin% el$feature_id]
  res <- merge(res, el[, .(feature_id, numerator, denominator, icc_locked = icc, rank_locked = rank_eligible)], by = "feature_id")
  setorder(res, variant, -icc, feature_id)
  res[, rank_variant := seq_len(.N), by = variant]
  top_n <- as.integer(cfg$selected_ratio_counts[[pn]])
  res[, `:=`(selected_locked = rank_locked <= top_n, selected_variant = rank_variant <= top_n)]
  rank_rows[[tag]] <- res
  for (v in c("LATEST2", "LATEST5", "EQUAL")) {
    rv <- res[variant == v]
    ov <- rv[selected_locked & selected_variant, .N]
    entering <- rv[selected_variant & !selected_locked][order(rank_variant), feature_id]
    leaving <- rv[selected_locked & !selected_variant][order(rank_locked), feature_id]
    rho <- suppressWarnings(cor(rv$icc, rv$icc_locked, method = "spearman"))
    same_order <- identical(rv[order(rank_variant), feature_id], rv[order(rank_locked), feature_id])
    same_selected_order <- identical(rv[selected_variant == TRUE][order(rank_variant), feature_id],
                                     rv[selected_locked == TRUE][order(rank_locked), feature_id])
    var_rows[[length(var_rows) + 1L]] <- data.table(
      site = st, panel = pn, variant = v, eligible_ratios = nrow(rv), selected_n = top_n,
      selected_overlap = ov, spearman_vs_locked = rho, same_order_all_eligible = same_order,
      same_selected_set_and_order = same_selected_order,
      entering_top = paste(entering, collapse = ";"), leaving_top = paste(leaving, collapse = ";"),
      observations_min = min(rv$observations), observations_max = max(rv$observations),
      repeated_patients_min = min(rv$repeated_patients), repeated_patients_max = max(rv$repeated_patients),
      variant_pass = if (pn == "TFT") same_order else (ov >= 9L && rho >= 0.90))
  }
  say(tag, ": done")
  rm(d, X); gc(verbose = FALSE)
}
gl$write()
say("All A4 gates passed. Writing results.")
vs <- rbindlist(var_rows)
vs[, robust_to_capping_and_weighting := all(variant_pass), by = .(site, panel)]
vs[, interpretation := fifelse(robust_to_capping_and_weighting, "robust to capping and patient weighting",
                               "sensitive to how frequently tested patients are weighted")]
fwrite(rbindlist(summary_rows), file.path(RES, "a4_icc_data_summary.csv"))
rk <- rbindlist(rank_rows)
setcolorder(rk, c("site", "panel", "variant", "feature_id", "numerator", "denominator"))
fwrite(rk, file.path(RES, "a4_icc_variant_rankings.csv"))
fwrite(vs, file.path(RES, "a4_icc_variant_summary.csv"))
say(sprintf("A4 complete (%.1f s)", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
