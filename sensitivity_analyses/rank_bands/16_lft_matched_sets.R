# ICC-matched redundancy contrast (Supplemental Table 9; Supplemental Figure 2B). Per site, two 7-ratio sets:
#   broad7  = maximum-ICC spanning tree over the 8 LFT analytes (7 ratios, all 8 analytes
#             connected -> 7 independent log-contrast directions, no linear redundancy)
#   narrow7 = 7 of the 10 ratios among {gamma-GT, ALP, albumin, cholesterol, protein}
#             (<= 4 directions) chosen so that mean ICC matches broad7 as closely as possible.
# Writes shadow roots LFTM_broad7 / LFTM_narrow7 (config LFT=7) and rule scores. The broad set is
# also input set V7 of Supplemental Table 10, and both sets are the original-seed reference of
# Supplemental Table 14B.
LOCKED <- "<analysis root>"
OUT <- "<rank-band folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
cfg7 <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
cfg7$selected_ratio_counts$LFT <- 7L
family <- c("\u03b3-GT", "ALP", "Albumin", "Cholesterol", "Protein")

max_spanning_tree <- function(e) {  # e: numerator, denominator, icc, rk (sorted by icc desc)
  parent <- setNames(unique(c(e$numerator, e$denominator)), unique(c(e$numerator, e$denominator)))
  find <- function(x) { while (parent[[x]] != x) x <- parent[[x]]; x }
  chosen <- integer(0)
  for (i in seq_len(nrow(e))) {
    a <- find(e$numerator[i]); b <- find(e$denominator[i])
    if (a != b) { parent[[a]] <- b; chosen <- c(chosen, i) }
    if (length(chosen) == length(parent) - 1) break
  }
  chosen
}

defs <- list(); rule_scores_store <- list()
for (site in c("Samsung", "Ilsan")) {
  tag <- paste0(site, "_LFT")
  r <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(tag, "_icc.csv")))
  e <- r[eligible == TRUE][order(-icc, feature_id)]; e[, rk := seq_len(.N)]
  stopifnot(nrow(e) == 28, length(unique(c(e$numerator, e$denominator))) == 8)
  broad <- max_spanning_tree(e); stopifnot(length(broad) == 7)
  fam_idx <- which(e$numerator %in% family & e$denominator %in% family); stopifnot(length(fam_idx) == 10)
  target <- mean(e$icc[broad])
  combos <- combn(fam_idx, 7)
  means <- apply(combos, 2, function(ix) mean(e$icc[ix]))
  narrow <- combos[, which.min(abs(means - target))]
  cat(sprintf("%s: broad7 mean ICC %.4f (ranks %s) | narrow7 mean ICC %.4f (ranks %s)\n", site,
              target, paste(e$rk[broad], collapse = ","), mean(e$icc[narrow]), paste(sort(e$rk[narrow]), collapse = ",")))
  sets <- list(broad7 = sort(e$rk[broad]), narrow7 = sort(e$rk[narrow]))

  paired <- normalizePath(file.path(LOCKED, "derived", "modeling", paste0(tag, "_paired.parquet")), winslash = "/")
  obj <- readRDS(file.path(OUT, "rule", paste0(tag, "_band_matrix.rds")))
  dt <- obj$dt; analytes <- obj$analytes; dt[, label := as.integer(label)]
  bdi_cols <- grep("^bdi__", names(dt), value = TRUE)
  dbWriteTable(con, "bdi", as.data.frame(dt[, c("record_id", bdi_cols), with = FALSE]), overwrite = TRUE)
  src_of <- function(fids, rks) {
    if (any(rks > 10)) {
      miss <- setdiff(paste0("bdi__", fids[rks > 10]), bdi_cols)
      if (length(miss)) stop(tag, ": missing stage-1 deltas ", paste(miss, collapse = ","))
    }
    ifelse(rks <= 10, paste0("p.ratio_conv__", fids), paste0("q.bdi__", fids))
  }
  for (b in names(sets)) {
    rks <- sets[[b]]; fids <- e[rks, feature_id]; src <- src_of(fids, rks)
    ratio_sql <- paste0(src, " AS ratio_conv__", fids, collapse = ",")
    root <- file.path(OUT, "roots", paste0("LFTM_", b))
    dir.create(file.path(root, "derived", "modeling"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
    write_json(cfg7, file.path(root, "config", "analysis_config.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    core <- paste0("p.", c("site", "panel", "split", "pair_id", "record_id", "recipient_event_id", "donor_event_id",
                           "\"label\"", "patient_key", "collection_date", "coarse_location", "age", "sex", "department"))
    conv_cols <- paste0("p.conv__", analytes)
    outp <- normalizePath(file.path(root, "derived", "modeling", paste0(tag, "_paired.parquet")), winslash = "/", mustWork = FALSE)
    if (file.exists(outp)) file.remove(outp)
    dbExecute(con, paste0("COPY (SELECT ", paste(c(core, conv_cols), collapse = ","), ",", ratio_sql,
      " FROM read_parquet(", sqlq(paired), ") p JOIN bdi q USING(record_id)",
      " ORDER BY p.split,p.pair_id,p.recipient_event_id,p.\"label\") TO ", sqlq(outp), " (FORMAT PARQUET, COMPRESSION ZSTD)"))
    n <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(", sqlq(outp), ")"))$n
    stopifnot(n == nrow(dt))
  }
  ## rule scoring
  fit_scales <- function(X, tc) {
    X0 <- X[tc, , drop = FALSE]; centres <- apply(X0, 2L, median)
    mad_scale <- 1.4826 * vapply(seq_len(ncol(X0)), function(j) median(abs(X0[, j] - centres[j])), numeric(1))
    iqr_scale <- apply(X0, 2L, IQR, type = 7) / 1.349
    use_iqr <- !is.finite(mad_scale) | mad_scale <= 0
    scales <- mad_scale; scales[use_iqr] <- iqr_scale[use_iqr]
    stopifnot(all(is.finite(scales) & scales > 0)); list(centres = centres, scales = scales)
  }
  fid_top10 <- e[1:10, feature_id]
  rc <- as.data.table(dbGetQuery(con, paste0("SELECT record_id,", paste0("ratio_conv__", fid_top10, collapse = ","),
                                             " FROM read_parquet(", sqlq(paired), ")")))
  rc <- rc[match(dt$record_id, rc$record_id)]; stopifnot(identical(rc$record_id, dt$record_id))
  tc <- dt$split == "train" & dt$label == 0L
  conv_cols <- paste0("conv__", analytes); sc_list <- list()
  for (b in names(sets)) {
    rks <- sets[[b]]; fids <- e[rks, feature_id]
    cols <- lapply(seq_along(fids), function(i) if (rks[i] <= 10) rc[[paste0("ratio_conv__", fids[i])]] else dt[[paste0("bdi__", fids[i])]])
    X <- cbind(as.matrix(dt[, ..conv_cols]), do.call(cbind, cols)); storage.mode(X) <- "double"
    sc <- fit_scales(X, tc)
    Z <- sweep(sweep(X, 2L, sc$centres, "-"), 2L, sc$scales, "/")
    sc_list[[b]] <- apply(abs(Z), 1L, max)
  }
  keep <- dt$split != "train"
  rule_scores_store[[tag]] <- data.table(record_id = dt$record_id[keep], pair_id = dt$pair_id[keep],
    split = dt$split[keep], label = dt$label[keep], as.data.table(lapply(sc_list, function(s) s[keep])))
  defs[[tag]] <- rbindlist(lapply(names(sets), function(b) e[sets[[b]], .(site = site, set = b, rk, feature_id,
    ratio = paste0(numerator, "/", denominator), icc)]))
  cat(tag, "matched-set roots + rule scoring done\n")
}
saveRDS(rule_scores_store, file.path(OUT, "rule", "lftm_rule_scores.rds"), compress = FALSE)
fwrite(rbindlist(defs), file.path(OUT, "lftm_sets_definition.csv"))
print(as.data.frame(rbindlist(defs)[, .(n = .N, mean_icc = round(mean(icc), 4), n_analytes = length(unique(unlist(strsplit(ratio, "/", fixed = TRUE))))), by = .(site, set)]), row.names = FALSE)
cat("Stage 16 complete. Next: FNN training on LFTM_* roots.\n")
