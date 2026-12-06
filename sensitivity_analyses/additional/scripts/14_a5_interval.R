# A5. Prior interval (no retraining): Supplemental Table 17.
# Additional analysis.
#
# Interval of a record = collection_date - latest_history_date (days) of its recipient (index table,
# joined on recipient_event_id = index_event_id). Strata (fixed): <=30, 31-90, 91-180, 181-365, >365 days.
# Per stratum and detector: AUROC by configuration, delta AUROC (ratio - conventional) with within-stratum
# bootstrap (common draws; each record carries its pair block's multiplicity; the stratum AUROC uses the
# records of recipients in that stratum); sensitivity and specificity at the global locked threshold (point).
# Interpretable stratum: >= 50 authentic and >= 50 simulated test records. Heterogeneity contrast:
# delta(>365) - delta(<=30 if interpretable, else 31-90), per draw.
# Gates: G0, A5-1 (every test recipient in the index table), A5-2 (intervals >= 1 day), A5-3 (both records
# of every recipient in the same stratum), A5-4 (pooling all strata reproduces the stored per-draw AUROC).
# Reads the locked workspace READ-ONLY; writes only under additional_analyses.

t_start <- Sys.time()
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "auc_functions.R"))
source(file.path(AW, "scripts", "common_draws.R"))
source(file.path(AW, "scripts", "metric_functions.R"))
RES <- file.path(AW, "results")
LOG <- file.path(AW, "logs", "14_a5_interval.log")
if (file.exists(LOG)) invisible(file.remove(LOG))
say <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...))
  cat(msg, "\n", sep = ""); cat(msg, "\n", sep = "", file = LOG, append = TRUE)
}
out_files <- file.path(RES, c("a5_interval_distribution.csv", "a5_interval_strata.csv", "a5_interval_heterogeneity.csv", "a5_gates.csv"))
existing <- out_files[file.exists(out_files)]
if (length(existing)) stop("A5 outputs already exist: ", paste(existing, collapse = "; "))
gl <- new_gate_log(file.path(RES, "a5_gates.csv"))
say("A5 interval analysis started")

stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
block_counts <- locked_block_counts()
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
dbExecute(con, paste0("ATTACH ", sqlq(normalizePath(file.path(LOCKED, "derived", "index_pair_build.duckdb"), winslash = "/", mustWork = TRUE)),
                      " AS ipb (READ_ONLY)"))
STRATA <- c("<=30", "31-90", "91-180", "181-365", ">365")
stratum_of <- function(days) as.character(cut(days, c(-Inf, 30, 90, 180, 365, Inf), labels = STRATA, right = TRUE))
dist_summary <- function(x, st, pn, scope) {
  qq <- quantile(x, c(0.25, 0.5, 0.75, 0.9), names = FALSE, type = 7)
  data.table(site = st, panel = pn, scope = scope, recipients = length(x), median_days = qq[2], q1_days = qq[1], q3_days = qq[3],
             p90_days = qq[4], max_days = max(x), min_days = min(x),
             share_le1 = mean(x <= 1), share_le7 = mean(x <= 7), share_le30 = mean(x <= 30), share_gt90 = mean(x > 90),
             share_gt180 = mean(x > 180), share_gt365 = mean(x > 365), share_gt730 = mean(x > 730),
             n_le30 = sum(x <= 30), n_31_90 = sum(x > 30 & x <= 90), n_91_180 = sum(x > 90 & x <= 180),
             n_181_365 = sum(x > 180 & x <= 365), n_gt365 = sum(x > 365))
}

## ---- data ----
data <- list(); dist_rows <- list()
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]; st <- STRATUM_ORDER$site[j]; pn <- STRATUM_ORDER$panel[j]
  dd <- load_locked_predictions(con, st, pn)
  itab <- paste0("ipb.index_", tolower(tag))
  iv <- as.data.table(dbGetQuery(con, paste0(
    "SELECT index_event_id, split, CAST(collection_date - latest_history_date AS INTEGER) AS interval_days FROM ", itab)))
  te <- dd$test
  te[, ord := .I]
  te <- merge(te, iv[, .(recipient_event_id = index_event_id, idx_split = split, interval_days)], by = "recipient_event_id",
              all.x = TRUE, sort = FALSE)
  setorder(te, ord)
  gl$gate("A5-1", st, pn, te[, sum(is.na(interval_days) | idx_split != "test")], 0,
          sprintf("every test record's recipient is found in %s (test split) (%d records)", itab, nrow(te)))
  gl$gate("A5-2", st, pn, te[, sum(interval_days < 1L)], 0, "all intervals >= 1 day")
  te[, stratum := stratum_of(interval_days)]
  gl$gate("A5-3", st, pn, te[, uniqueN(stratum), by = recipient_event_id][, sum(V1 != 1L)] +
            te[, .N, by = recipient_event_id][, sum(N != 2L)], 0, "both records of every recipient fall in the same stratum")
  dd$test <- te
  data[[tag]] <- dd
  ## distribution: paired recipients, all splits (paired parquet authentic records) and test split
  ppq <- normalizePath(file.path(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet")), winslash = "/", mustWork = TRUE)
  pr <- as.data.table(dbGetQuery(con, paste0(
    "SELECT p.split, CAST(i.collection_date - i.latest_history_date AS INTEGER) AS interval_days FROM read_parquet(", sqlq(ppq),
    ") p JOIN ", itab, " i ON i.index_event_id = p.recipient_event_id WHERE p.label = 0")))
  stopifnot(nrow(pr) == fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))[site == st & panel == pn,
                                                                                                          all_split_paired_recipient_rows])
  test_rec <- te[label == 0L, interval_days]
  stopifnot(length(test_rec) == pr[split == "test", .N], identical(sort(test_rec), sort(pr[split == "test", interval_days])))
  dist_rows[[length(dist_rows) + 1L]] <- dist_summary(pr$interval_days, st, pn, "all splits")
  dist_rows[[length(dist_rows) + 1L]] <- dist_summary(pr[split == "test", interval_days], st, pn, "test")
}
say("Generating common draws (all six strata)")
W_all <- common_draws(needed = STRATUM_ORDER$tag, block_counts = block_counts)

## ---- per site-panel ----
ALIASES <- c("fnn__conventional", "fnn__ratio_augmented", "rule__conventional", "rule__ratio_augmented")
strata_rows <- list(); het_rows <- list()
for (j in seq_len(nrow(STRATUM_ORDER))) {
  tag <- STRATUM_ORDER$tag[j]; st <- STRATUM_ORDER$site[j]; pn <- STRATUM_ORDER$panel[j]
  dd <- data[[tag]]; te <- dd$test; W <- W_all[[tag]]; R <- nrow(W)
  A_full <- gate_G0(gl, st, pn, te, W, stored)
  ## A5-4: pooling all strata (records regrouped stratum by stratum) reproduces the stored per-draw AUROC
  pool_ord <- order(match(te$stratum, STRATA), seq_len(nrow(te)))
  for (a in ALIASES) {
    prep <- prepare_weighted_auc(te$label[pool_ord], te[[a]][pool_ord], te$pair_index[pool_ord])
    pooled <- vapply(seq_len(R), function(r) weighted_auc_prepared(prep, W[r, ]), numeric(1))
    det_ <- sub("__.*$", "", a); cf_ <- sub("^.*__", "", a)
    ref <- stored[stored[["site"]] == st & stored[["panel"]] == pn & stored[["detector"]] == det_ &
                    stored[["configuration"]] == cf_][order(replicate)]
    gl$gate("A5-4", st, pn, max(abs(pooled - ref$auroc)), 1e-12, sprintf("%s: pooled strata vs stored per-draw AUROC", a))
  }
  ## per stratum
  dstore <- list()
  for (s in STRATA) {
    k <- which(te$stratum == s)
    n_auth <- sum(te$label[k] == 0L); n_sim <- sum(te$label[k] == 1L)
    interpretable <- n_auth >= 50L && n_sim >= 50L
    blocks <- sort(unique(te$pair_index[k]))
    local_block <- match(te$pair_index[k], blocks)
    M <- matrix(NA_real_, nrow = R, ncol = length(ALIASES), dimnames = list(NULL, ALIASES))
    pt <- setNames(rep(NA_real_, length(ALIASES)), ALIASES)
    ss <- list()
    if (length(k) > 0L) {
      for (a in ALIASES) {
        if (n_auth > 0L && n_sim > 0L) {
          prep <- prepare_weighted_auc(te$label[k], te[[a]][k], local_block)
          pt[a] <- weighted_auc_prepared(prep, rep(1, length(blocks)))
          for (r in seq_len(R)) M[r, a] <- weighted_auc_prepared(prep, W[r, blocks])
        }
        thr <- dd$thresholds[[a]]
        fl <- te[[a]][k] > thr
        ss[[a]] <- c(sens = if (n_sim) mean(fl[te$label[k] == 1L]) else NA_real_,
                     spec = if (n_auth) mean(!fl[te$label[k] == 0L]) else NA_real_)
      }
    }
    dstore[[s]] <- list(M = M, pt = pt, interpretable = interpretable)
    for (det in c("fnn", "rule")) {
      a0 <- paste0(det, "__conventional"); a1 <- paste0(det, "__ratio_augmented")
      d_draw <- M[, a1] - M[, a0]
      ok <- is.finite(d_draw)
      q0 <- if (any(is.finite(M[, a0]))) ci6(M[, a0], na.rm = TRUE) else c(NA, NA)
      q1 <- if (any(is.finite(M[, a1]))) ci6(M[, a1], na.rm = TRUE) else c(NA, NA)
      qd <- if (any(ok)) ci6(d_draw[ok]) else c(NA, NA)
      strata_rows[[length(strata_rows) + 1L]] <- data.table(
        site = st, panel = pn, detector = det, stratum = s, stratum_order = match(s, STRATA),
        test_records = length(k), authentic = n_auth, simulated = n_sim, pair_blocks_touched = length(blocks),
        interpretable = interpretable,
        auroc_conventional = pt[a0], auroc_conventional_ci_lower = q0[1], auroc_conventional_ci_upper = q0[2],
        auroc_ratio_augmented = pt[a1], auroc_ratio_augmented_ci_lower = q1[1], auroc_ratio_augmented_ci_upper = q1[2],
        delta_auroc = pt[a1] - pt[a0], delta_auroc_ci_lower = qd[1], delta_auroc_ci_upper = qd[2],
        delta_auroc_formatted = if (is.finite(pt[a1] - pt[a0])) fmt_ci(pt[a1] - pt[a0], qd[1], qd[2], fmt_diff) else NA_character_,
        na_draws = sum(!ok), draws_used = sum(ok),
        sensitivity_conventional = if (length(ss)) ss[[a0]][["sens"]] else NA_real_,
        specificity_conventional = if (length(ss)) ss[[a0]][["spec"]] else NA_real_,
        sensitivity_ratio_augmented = if (length(ss)) ss[[a1]][["sens"]] else NA_real_,
        specificity_ratio_augmented = if (length(ss)) ss[[a1]][["spec"]] else NA_real_)
    }
  }
  ## heterogeneity contrast: delta(>365) - delta(shortest interpretable: <=30 if interpretable, else 31-90)
  ref_s <- if (dstore[["<=30"]]$interpretable) "<=30" else "31-90"
  for (det in c("fnn", "rule")) {
    a0 <- paste0(det, "__conventional"); a1 <- paste0(det, "__ratio_augmented")
    dl <- dstore[[">365"]]; ds <- dstore[[ref_s]]
    c_draw <- (dl$M[, a1] - dl$M[, a0]) - (ds$M[, a1] - ds$M[, a0])
    ok <- is.finite(c_draw)
    est <- (dl$pt[a1] - dl$pt[a0]) - (ds$pt[a1] - ds$pt[a0])
    qc <- if (any(ok)) ci6(c_draw[ok]) else c(NA, NA)
    het_rows[[length(het_rows) + 1L]] <- data.table(
      site = st, panel = pn, detector = det, long_stratum = ">365", reference_stratum = ref_s,
      long_interpretable = dl$interpretable, reference_interpretable = ds$interpretable,
      delta_long = dl$pt[a1] - dl$pt[a0], delta_reference = ds$pt[a1] - ds$pt[a0],
      contrast = est, contrast_ci_lower = qc[1], contrast_ci_upper = qc[2],
      contrast_formatted = if (is.finite(est)) fmt_ci(est, qc[1], qc[2], fmt_diff) else NA_character_,
      na_draws = sum(!ok), draws_used = sum(ok),
      ci_excludes_zero = is.finite(qc[1]) && (qc[1] > 0 || qc[2] < 0))
  }
  say(tag, ": strata done")
}
gl$write()
say("All A5 gates passed. Writing results.")
sr <- rbindlist(strata_rows)
setorder(sr, site, panel, detector, stratum_order)
## interpretation per detector-panel (decided in the plan)
interp <- sr[interpretable == TRUE, .(all_interpretable_positive = all(delta_auroc > 0),
                                      interpretable_strata = .N), by = .(panel, detector, site)]
interp_panel <- interp[, .(gain_present_across_strata_both_sites = all(all_interpretable_positive) && uniqueN(site) == 2L),
                       by = .(panel, detector)]
het <- rbindlist(het_rows)
het <- merge(het, interp_panel, by = c("panel", "detector"), all.x = TRUE, sort = FALSE)
setcolorder(het, c("site", "panel", "detector"))
fwrite(rbindlist(dist_rows), file.path(RES, "a5_interval_distribution.csv"))
fwrite(sr, file.path(RES, "a5_interval_strata.csv"))
fwrite(het, file.path(RES, "a5_interval_heterogeneity.csv"))
say(sprintf("A5 complete (%.1f s)", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
