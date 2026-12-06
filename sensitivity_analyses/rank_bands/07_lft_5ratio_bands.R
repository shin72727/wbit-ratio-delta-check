# Sensitivity analysis: LFT bands of FIVE ratios (top 1-5, ranks 11-15, lowest 5 =
# ranks 24-28 of 28 eligible), reported in Supplemental Figure 1; the top band here is
# NOT the main analysis configuration (which uses ten ratios).
# Reuses validated materials: top-5 deltas come from the locked parquet's
# stored ratio_conv columns; 11-15 and 24-28 deltas are subsets of the stage-1
# band matrices (already median-imputed). Rule scored here; FNN parquets are
# written to shadow roots (config selected_ratio_counts LFT=5) for the locked
# trainer.

LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")

## config copy with LFT selected count = 5
cfg5 <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"),
                 simplifyVector = FALSE)
cfg5$selected_ratio_counts$LFT <- 5L

bands5 <- list(top01_05 = 1:5, r11_15 = 11:15, low5 = 24:28)

rule_defs <- list(); rule_scores_store <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings",
                       paste0(tag, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]
  e[, rk := seq_len(.N)]
  stopifnot(nrow(e) == 28)

  paired <- normalizePath(file.path(LOCKED, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")), winslash = "/")
  obj <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; analytes <- obj$analytes
  dt[, label := as.integer(label)]

  ## register the stage-1 matrix (record_id + bdi columns) into duckdb
  bdi_cols <- grep("^bdi__", names(dt), value = TRUE)
  dbWriteTable(con, "bdi", as.data.frame(dt[, c("record_id", bdi_cols), with = FALSE]),
               overwrite = TRUE)

  for (b in names(bands5)) {
    fids <- e[bands5[[b]], feature_id]
    src <- if (b == "top01_05") paste0("p.ratio_conv__", fids) else {
      miss <- setdiff(paste0("bdi__", fids), bdi_cols)
      if (length(miss)) stop(tag, " ", b, ": missing deltas ", paste(miss, collapse = ","))
      paste0("q.bdi__", fids)
    }
    ratio_sql <- paste0(src, " AS ratio_conv__", fids, collapse = ",")
    root <- file.path(OUT, "roots", paste0("LFT5_", b))
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE,
               showWarnings = FALSE)
    dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
    write_json(cfg5, file.path(root, "config", "analysis_config.json"),
               auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    core <- paste0("p.", c("site", "panel", "split", "pair_id", "record_id",
                           "recipient_event_id", "donor_event_id", "\"label\"",
                           "patient_key", "collection_date", "coarse_location",
                           "age", "sex", "department"))
    conv_cols <- paste0("p.conv__", analytes)
    outp <- normalizePath(file.path(root, "derived", "modeling",
                                    paste0(tag, "_paired.parquet")),
                          winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0(
      "COPY (SELECT ", paste(c(core, conv_cols), collapse = ","), ",", ratio_sql,
      " FROM read_parquet(", sqlq(paired), ") p JOIN bdi q USING(record_id)",
      " ORDER BY p.split,p.pair_id,p.recipient_event_id,p.\"label\") TO ",
      sqlq(outp), " (FORMAT PARQUET, COMPRESSION ZSTD)"))
    n <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(", sqlq(outp), ")"))$n
    stopifnot(n == nrow(dt))
    cat(sprintf("  %s %s: shadow parquet written (%d rows, 5 ratios)\n", tag, b, n))
  }

  ## rule scoring (reuse verbatim scale/score machinery from 02)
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
  ## top-5 stored deltas must be fetched from the locked parquet in dt's order
  fid_top5 <- e[bands5$top01_05, feature_id]
  rc <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id,", paste0("ratio_conv__", fid_top5, collapse = ","),
    " FROM read_parquet(", sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]
  stopifnot(identical(rc$record_id, dt$record_id))
  tc <- dt$split == "train" & dt$label == 0L
  conv_cols <- paste0("conv__", analytes)
  sc_list <- list()
  for (b in names(bands5)) {
    fids <- e[bands5[[b]], feature_id]
    Xr <- if (b == "top01_05") as.matrix(rc[, paste0("ratio_conv__", fids), with = FALSE])
          else as.matrix(dt[, paste0("bdi__", fids), with = FALSE])
    X <- cbind(as.matrix(dt[, ..conv_cols]), Xr)
    storage.mode(X) <- "double"
    sc <- fit_scales(X, tc)
    Z <- sweep(sweep(X, 2L, sc$centres, "-"), 2L, sc$scales, "/")
    sc_list[[b]] <- apply(abs(Z), 1L, max)
  }
  keep <- dt$split != "train"
  rule_scores_store[[tag]] <- data.table(
    record_id = dt$record_id[keep], pair_id = dt$pair_id[keep],
    split = dt$split[keep], label = dt$label[keep],
    as.data.table(lapply(sc_list, function(s) s[keep])))
  rule_defs[[tag]] <- e[unlist(bands5), .(site = site, panel = "LFT",
    band = rep(names(bands5), each = 5), feature_id, icc, rk)]
  cat(tag, "rule scoring (5-ratio bands) done\n")
}
saveRDS(rule_scores_store, file.path(OUT, "rule", "lft5_rule_scores.rds"),
        compress = FALSE)
fwrite(rbindlist(rule_defs), file.path(OUT, "lft5_bands_definition.csv"))
cat("Stage 7 build complete. Next: FNN training on LFT5_* roots.\n")
