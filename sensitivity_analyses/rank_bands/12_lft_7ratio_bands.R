# Sensitivity analysis: LFT bands of SEVEN ratios covering all 28 eligible ratios
# (top 1-7, ranks 8-14, ranks 15-21, lowest 7 = ranks 22-28), summarized in the
# Supplemental Figure 1 legend (aggregate results: results/lft7_*.csv); the top band here is NOT the main analysis configuration (ten ratios).
# Sources: ranks 1-10 deltas come from the locked parquet's stored ratio_conv
# columns; ranks 11-28 deltas come from the stage-1 band matrices (bdi__ columns,
# validated against the stored features). Rule scored here; FNN parquets are
# written to shadow roots (config selected_ratio_counts LFT=7) for the locked trainer.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")

cfg7 <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                 simplifyVector = FALSE)
cfg7$selected_ratio_counts$LFT <- 7L

bands7 <- list(top01_07 = 1:7, r08_14 = 8:14, r15_21 = 15:21, low7 = 22:28)

rule_defs <- list(); rule_scores_store <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(tag, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]
  e[, rk := seq_len(.N)]
  stopifnot(nrow(e) == 28)

  paired <- normalizePath(file.path(LOCKED, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")), winslash = "/")
  obj <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; analytes <- obj$analytes
  dt[, label := as.integer(label)]
  bdi_cols <- grep("^bdi__", names(dt), value = TRUE)
  dbWriteTable(con, "bdi", as.data.frame(dt[, c("record_id", bdi_cols), with = FALSE]),
               overwrite = TRUE)

  ## per-feature source: stored ratio_conv (ranks 1-10) or stage-1 bdi (ranks 11-28)
  src_of <- function(fids, rks) {
    if (any(rks > 10)) {
      miss <- setdiff(paste0("bdi__", fids[rks > 10]), bdi_cols)
      if (length(miss)) stop(tag, ": missing stage-1 deltas ", paste(miss, collapse = ","))
    }
    ifelse(rks <= 10, paste0("p.ratio_conv__", fids), paste0("q.bdi__", fids))
  }

  for (b in names(bands7)) {
    rks <- bands7[[b]]; fids <- e[rks, feature_id]
    src <- src_of(fids, rks)
    ratio_sql <- paste0(src, " AS ratio_conv__", fids, collapse = ",")
    root <- file.path(OUT, "roots", paste0("LFT7_", b))
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
    write_json(cfg7, file.path(root, "config", "analysis_config.json"),
               auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    core <- paste0("p.", c("site", "panel", "split", "pair_id", "record_id",
                           "recipient_event_id", "donor_event_id", "\"label\"",
                           "patient_key", "collection_date", "coarse_location",
                           "age", "sex", "department"))
    conv_cols <- paste0("p.conv__", analytes)
    outp <- normalizePath(file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet")),
                          winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0(
      "COPY (SELECT ", paste(c(core, conv_cols), collapse = ","), ",", ratio_sql,
      " FROM read_parquet(", sqlq(paired), ") p JOIN bdi q USING(record_id)",
      " ORDER BY p.split,p.pair_id,p.recipient_event_id,p.\"label\") TO ",
      sqlq(outp), " (FORMAT PARQUET, COMPRESSION ZSTD)"))
    n <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(", sqlq(outp), ")"))$n
    stopifnot(n == nrow(dt))
    cat(sprintf("  %s %s: shadow parquet written (%d rows, 7 ratios)\n", tag, b, n))
  }

  ## rule scoring (verbatim scale/score machinery from 02/07)
  source(file.path(OUT, "auc_functions.R"))
  fit_scales <- function(X, tc) {
    X0 <- X[tc, , drop = FALSE]
    centres <- apply(X0, 2L, median)
    mad_scale <- 1.4826 * vapply(seq_len(ncol(X0)), function(j)
      median(abs(X0[, j] - centres[j])), numeric(1))
    iqr_scale <- apply(X0, 2L, IQR, type = 7) / 1.349
    use_iqr <- !is.finite(mad_scale) | mad_scale <= 0
    scales <- mad_scale; scales[use_iqr] <- iqr_scale[use_iqr]
    stopifnot(all(is.finite(scales) & scales > 0))
    list(centres = centres, scales = scales)
  }
  fid_top10 <- e[1:10, feature_id]
  rc <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id,", paste0("ratio_conv__", fid_top10, collapse = ","),
    " FROM read_parquet(", sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]
  stopifnot(identical(rc$record_id, dt$record_id))
  tc <- dt$split == "train" & dt$label == 0L
  conv_cols <- paste0("conv__", analytes)
  sc_list <- list()
  for (b in names(bands7)) {
    rks <- bands7[[b]]; fids <- e[rks, feature_id]
    cols <- lapply(seq_along(fids), function(i)
      if (rks[i] <= 10) rc[[paste0("ratio_conv__", fids[i])]] else dt[[paste0("bdi__", fids[i])]])
    Xr <- do.call(cbind, cols)
    X <- cbind(as.matrix(dt[, ..conv_cols]), Xr)
    storage.mode(X) <- "double"
    stopifnot(all(is.finite(X)))
    sc <- fit_scales(X, tc)
    Z <- sweep(sweep(X, 2L, sc$centres, "-"), 2L, sc$scales, "/")
    sc_list[[b]] <- apply(abs(Z), 1L, max)
  }
  keep <- dt$split != "train"
  rule_scores_store[[tag]] <- data.table(
    record_id = dt$record_id[keep], pair_id = dt$pair_id[keep],
    split = dt$split[keep], label = dt$label[keep],
    as.data.table(lapply(sc_list, function(s) s[keep])))
  rule_defs[[tag]] <- e[unlist(bands7), .(site = site, panel = "LFT",
    band = rep(names(bands7), each = 7), feature_id, icc, rk)]
  cat(tag, "rule scoring (7-ratio bands) done\n")
}
saveRDS(rule_scores_store, file.path(OUT, "rule", "lft7_rule_scores.rds"), compress = FALSE)
fwrite(rbindlist(rule_defs), file.path(OUT, "lft7_bands_definition.csv"))
cat("Stage 12 build complete. Next: FNN training on LFT7_* roots.\n")
