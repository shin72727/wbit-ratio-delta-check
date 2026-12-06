# A7 cross-site evaluation (train at A, test at B; Supplemental Table 16), stage 1: BUILD (no model
# training, no test outcome inspected).
# Additional analysis.
# Files: scripts 40_*, roots under roots_transport/, features/a7/{A}_{panel}_xs_paired.parquet and
# *_origin.csv, results crosssite_*.csv.
#
# Steps
#  A7-0  unit harmonization: medians of current levels of paired index specimens (index tables,
#        all splits), Samsung / Ilsan, per analyte. LFT (8) and TFT free T4, TSH: ratio in
#        [0.67, 1.5]; TFT total T3: ratio in [50, 200] (Samsung ng/dL, Ilsan ng/mL). A failed
#        panel is stopped and reported (no transport for that panel).
#  Shadow parquet per training site A and panel (all rows labelled site = A):
#        A train (split train), A validation (split validation), and in split test: A test,
#        B validation, B test. Inputs: raw differences conv__ (B's total T3 difference expressed
#        in A's unit: Samsung->Ilsan x 100, Ilsan->Samsung / 100) and A's ICC-selected ratio list
#        ratio_conv__ (LFT 10, TFT 3) in the locked preprocessor order of model
#        (A, panel, ratio_augmented). For B rows, ratios in B's own list are B's stored values;
#        a ratio of A's list absent from B's list is computed from B's levels as
#        (ln cur_i - ln cur_j) - (ln prev_i - ln prev_j), current levels of the record's donor
#        specimen and previous levels of the recipient (index tables, read only).
#  A7-2  B rows: donor current - recipient previous (index tables) equals B's stored conv__
#        (<= 1e-9); recomputed ratios that are also in B's list equal the stored values (<= 1e-12).
#  Also: A rows identical to the locked A parquet; record_id unique per site-panel-split; 4-row
#        pair blocks; patient keys and pair ids of A and B disjoint; column order equals the
#        locked preprocessor order; root configs byte-identical to the locked config.
# Reads the locked workspace READ-ONLY; writes only under additional_analyses.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({
  library(DBI); library(duckdb); library(data.table); library(jsonlite)
})
t_start <- Sys.time()
cat("A7 build started", format(t_start), "\n")
FEAT <- file.path(AW, "features", "a7")
ROOTS <- file.path(AW, "roots_transport")
for (d in c(FEAT, ROOTS, file.path(AW, "logs"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
stopifnot(as.integer(cfg$seeds$fnn) == 20260822L,
          identical(unlist(cfg$panels$TFT$analytes), c("T3", "T4, Free", "TSH")),
          length(cfg$panels$LFT$analytes) == 8L)
SITES <- c("Samsung", "Ilsan")
PANELS <- c("LFT", "TFT")
other_site <- function(s) setdiff(SITES, s)
CORE <- c("site", "panel", "split", "pair_id", "record_id", "recipient_event_id",
          "donor_event_id", "label", "patient_key", "collection_date", "coarse_location",
          "age", "sex", "department")
panel_analytes <- function(pn) sprintf("a%02d", seq_along(cfg$panels[[pn]]$analytes))
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
qi <- function(x) paste0("\"", x, "\"")
npath <- function(...) normalizePath(file.path(...), winslash = "/", mustWork = TRUE)
locked_paired <- function(st, pn) npath(LOCKED, "derived", "modeling", paste0(st, "_", pn, "_paired.parquet"))
index_tbl <- function(st, pn) paste0("ib.index_", tolower(st), "_", tolower(pn))
pp_json <- function(st, pn, cf) fromJSON(file.path(LOCKED, "models", "fnn", paste0(st, "_", pn), cf,
                                                   "preprocessor.json"), simplifyVector = FALSE)
counts <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))

con <- dbConnect(duckdb())
on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
dbExecute(con, paste0("ATTACH ", sqlq(npath(LOCKED, "derived", "index_pair_build.duckdb")),
                      " AS ib (READ_ONLY)"))

## ---- gate bookkeeping ----
gate_rows <- list()
GATE_FILE <- file.path(AW, "logs", "40a_build_gates.csv")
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

## =============================================================== A7-0 unit harmonization
unit_rows <- list(); panel_ok <- c(LFT = TRUE, TFT = TRUE)
for (pn in PANELS) {
  an <- panel_analytes(pn)
  lev <- list()
  for (st in SITES) {
    x <- as.data.table(dbGetQuery(con, paste0(
      "SELECT ", paste0("CAST(i.current__", an, " AS DOUBLE) AS current__", an, collapse = ","),
      " FROM ", index_tbl(st, pn), " i WHERE i.index_event_id IN (SELECT DISTINCT recipient_event_id",
      " FROM read_parquet(", sqlq(locked_paired(st, pn)), "))")))
    gate("A7-0_paired_index_specimens", st, pn,
         abs(nrow(x) - counts[site == st & panel == pn, all_split_paired_recipient_rows]), 0,
         sprintf("%d paired index specimens found in the index table", nrow(x)))
    lev[[st]] <- x
  }
  for (k in seq_along(an)) {
    a <- an[k]
    ms <- median(lev$Samsung[[paste0("current__", a)]]); mi <- median(lev$Ilsan[[paste0("current__", a)]])
    is_t3 <- pn == "TFT" && a == "a01"
    lo <- if (is_t3) 50 else 0.67; hi <- if (is_t3) 200 else 1.5
    r <- ms / mi
    ok <- is.finite(r) && r >= lo && r <= hi
    unit_rows[[length(unit_rows) + 1L]] <- data.table(
      panel = pn, analyte_id = a, analyte = cfg$panels[[pn]]$analytes[[k]],
      n_paired_index_specimens_samsung = nrow(lev$Samsung), n_paired_index_specimens_ilsan = nrow(lev$Ilsan),
      median_current_samsung = ms, median_current_ilsan = mi, ratio_samsung_over_ilsan = r,
      allowed_lower = lo, allowed_upper = hi,
      expected_units = if (is_t3) "Samsung ng/dL, Ilsan ng/mL" else "same unit expected",
      passed = ok)
    if (!ok) panel_ok[[pn]] <- FALSE
  }
}
unit_checks <- rbindlist(unit_rows)
fwrite(unit_checks, file.path(AW, "logs", "40a_unit_checks.csv"))
print(as.data.frame(unit_checks[, .(panel, analyte, median_current_samsung, median_current_ilsan,
                                    ratio = signif(ratio_samsung_over_ilsan, 4), passed)]), row.names = FALSE)
for (pn in PANELS) {
  gate_rows[[length(gate_rows) + 1L]] <- data.table(
    stage = "build", gate = "A7-0_unit_harmonization", site = "both", panel = pn,
    value = sum(!unit_checks[panel == pn, passed]), tolerance = 0, passed = panel_ok[[pn]],
    detail = if (panel_ok[[pn]]) "all Samsung/Ilsan median ratios within the planned ranges" else
      "UNIT QUERY: transport for this panel stopped")
  if (!panel_ok[[pn]]) cat("A7-0 FAILED for", pn, "- transport for this panel is stopped (unit query)\n")
}
RUN_PANELS <- PANELS[panel_ok[PANELS]]
if (!length(RUN_PANELS)) { write_gates(); stop("A7-0 failed for every panel") }

## =============================================================== shadow parquets
manifest_rows <- list(); expected_rows <- list(); record_rows <- list()
locked_cfg_path <- file.path(LOCKED, "config", "analysis_config.json")
for (pn in RUN_PANELS) for (A in SITES) {
  B <- other_site(A)
  tag <- paste0(A, "_", pn)
  cat("\n==== training site", A, "-> test site", B, ":", pn, "====\n")
  an <- panel_analytes(pn)
  ## A's ratio list and numeric order from the locked preprocessors
  ppr <- pp_json(A, pn, "ratio_augmented"); ppc <- pp_json(A, pn, "conventional")
  nr <- vapply(ppr$numeric_transforms, function(t) t$name, ""); nc <- vapply(ppc$numeric_transforms, function(t) t$name, "")
  conv_order <- nr[startsWith(nr, "conv__")]
  ratio_cols <- nr[startsWith(nr, "ratio_conv__")]
  A_list <- sub("^ratio_conv__", "", ratio_cols)
  gate("locked_preprocessor_order", A, pn,
       as.numeric(!(identical(nr, c("age", paste0("conv__", an), ratio_cols)) &&
                    identical(nc, c("age", paste0("conv__", an))) &&
                    length(A_list) == as.integer(cfg$selected_ratio_counts[[pn]]))), 0,
       sprintf("ratio model numeric order: age + %d conv__ + %d ratio_conv__ (A's list)", length(an), length(A_list)))
  selA <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(A, "_", pn, "_selected.csv")), encoding = "UTF-8")
  selB <- fread(file.path(LOCKED, "outputs", "feature_rankings", paste0(B, "_", pn, "_selected.csv")), encoding = "UTF-8")
  gate("A_list_equals_locked_selection", A, pn, as.numeric(!setequal(A_list, selA$feature_id)), 0,
       paste(A_list, collapse = ","))
  B_list <- selB$feature_id
  in_B <- A_list[A_list %in% B_list]; not_in_B <- A_list[!A_list %in% B_list]
  cat("A's ratios absent from B's list (recomputed from B's levels):",
      if (length(not_in_B)) paste(not_in_B, collapse = ",") else "none", "\n")
  num_of <- function(fid) selA$numerator_id[selA$feature_id == fid]
  den_of <- function(fid) selA$denominator_id[selA$feature_id == fid]
  stopifnot(all(vapply(A_list, function(f) identical(f, paste0("lr__", num_of(f), "__", den_of(f))), TRUE)))
  b_cols <- dbGetQuery(con, paste0("DESCRIBE SELECT * FROM read_parquet(", sqlq(locked_paired(B, pn)), ")"))$column_name
  gate("B_stored_ratio_columns", B, pn,
       as.numeric(!setequal(sub("^ratio_conv__", "", grep("^ratio_conv__", b_cols, value = TRUE)), B_list)), 0,
       "B parquet ratio_conv__ columns = B's locked selection")

  ## B rows: reconstruction from the index tables (read only)
  lnr <- function(alias, kind, fid) paste0("(ln(CAST(", alias, ".", kind, "__", num_of(fid), " AS DOUBLE))-ln(CAST(",
                                          alias, ".", kind, "__", den_of(fid), " AS DOUBLE)))")
  rec_sql <- c(
    "p.record_id", "p.split AS b_split", "p.\"label\" AS label",
    paste0("CAST(s.current__", an, " AS DOUBLE)-r.previous__", an, " AS rc__", an),
    paste0("p.conv__", an, " AS st__", an),
    paste0(vapply(A_list, function(f) paste0(lnr("s", "current", f), "-", lnr("r", "previous", f)), ""),
           " AS rr__", A_list),
    if (length(in_B)) paste0("p.ratio_conv__", in_B, " AS sr__", in_B),
    if (length(not_in_B)) unlist(lapply(not_in_B, function(f) c(
      paste0("least(s.current__", num_of(f), ",s.current__", den_of(f), ",r.previous__", num_of(f),
             ",r.previous__", den_of(f), ") AS minlev__", f))))
  )
  dbExecute(con, "DROP TABLE IF EXISTS brec")
  dbExecute(con, paste0(
    "CREATE TEMP TABLE brec AS SELECT ", paste(rec_sql, collapse = ","),
    " FROM read_parquet(", sqlq(locked_paired(B, pn)), ") p",
    " JOIN ", index_tbl(B, pn), " s ON p.donor_event_id=s.index_event_id",
    " JOIN ", index_tbl(B, pn), " r ON p.recipient_event_id=r.index_event_id",
    " WHERE p.split IN ('validation','test')"))
  n_b_locked <- dbGetQuery(con, paste0("SELECT count(*) n FROM read_parquet(", sqlq(locked_paired(B, pn)),
                                       ") WHERE split IN ('validation','test')"))$n
  n_brec <- dbGetQuery(con, "SELECT count(*) n, count(DISTINCT record_id) nd FROM brec")
  gate("A7-2_B_join_rows", B, pn, abs(n_brec$n - n_b_locked) + abs(n_brec$nd - n_b_locked), 0,
       sprintf("%d B validation+test records joined to donor and recipient index rows", n_brec$n))
  v_conv <- dbGetQuery(con, paste0("SELECT max(greatest(", paste0("abs(rc__", an, "-st__", an, ")", collapse = ","),
                                   ")) mx FROM brec"))$mx
  gate("A7-2_B_conv_reconstruction", B, pn, v_conv, 1e-9,
       "max|donor current - recipient previous - stored conv__| (B validation+test)")
  if (length(in_B)) {
    v_rat <- dbGetQuery(con, paste0("SELECT max(greatest(", paste0("abs(rr__", in_B, "-sr__", in_B, ")", collapse = ","),
                                    ")) mx FROM brec"))$mx
    gate("A7-2_B_ratio_reconstruction", B, pn, v_rat, 1e-12,
         sprintf("max|recomputed - stored ratio_conv__| over %d ratios in both lists", length(in_B)))
  }
  if (length(not_in_B)) {
    v_pos <- dbGetQuery(con, paste0("SELECT count(*) n FROM brec WHERE ",
                                    paste0("NOT (minlev__", not_in_B, ">0 AND isfinite(rr__", not_in_B, "))",
                                           collapse = " OR ")))$n
    gate("A7-2_B_recomputed_ratio_defined", B, pn, v_pos, 0,
         sprintf("records with a non-positive level or non-finite value for %s", paste(not_in_B, collapse = ",")))
  }

  ## T3 unit: B's total T3 difference expressed in A's unit
  conv_expr <- function(col, a) {
    if (pn == "TFT" && a == "a01") {
      if (A == "Samsung") paste0("p.", col, "*100.0") else paste0("p.", col, "/100.0")
    } else paste0("p.", col)
  }
  core_a <- paste0("p.", qi(CORE))
  core_b <- core_a
  core_b[CORE == "site"] <- paste0(sqlq(A), "::VARCHAR AS site")
  core_b[CORE == "split"] <- "'test'::VARCHAR AS split"
  num_a <- c(paste0("p.conv__", an, " AS conv__", an), paste0("p.ratio_conv__", A_list, " AS ratio_conv__", A_list))
  rsrc <- ifelse(A_list %in% B_list, paste0("p.ratio_conv__", A_list), paste0("b.rr__", A_list))
  num_b <- c(paste0(vapply(an, function(a) conv_expr(paste0("conv__", a), a), ""), " AS conv__", an),
             paste0(rsrc, " AS ratio_conv__", A_list))
  outp <- normalizePath(file.path(FEAT, paste0(tag, "_xs_paired.parquet")), winslash = "/", mustWork = FALSE)
  if (file.exists(outp)) file.remove(outp)
  dbExecute(con, paste0(
    "COPY (SELECT * FROM (",
    "SELECT ", paste(c(core_a, num_a), collapse = ","), " FROM read_parquet(", sqlq(locked_paired(A, pn)), ") p",
    " UNION ALL ",
    "SELECT ", paste(c(core_b, num_b), collapse = ","), " FROM read_parquet(", sqlq(locked_paired(B, pn)), ") p",
    " JOIN brec b ON p.record_id=b.record_id WHERE p.split IN ('validation','test')",
    ") ORDER BY split, pair_id, recipient_event_id, \"label\") TO ", sqlq(outp),
    " (FORMAT PARQUET, COMPRESSION ZSTD)"))

  ## origin map
  org <- as.data.table(dbGetQuery(con, paste0(
    "SELECT record_id, ", sqlq(A), " AS source_site, split AS source_split, split AS shadow_split, ",
    "\"label\" AS label, pair_id FROM read_parquet(", sqlq(locked_paired(A, pn)), ") UNION ALL ",
    "SELECT record_id, ", sqlq(B), " AS source_site, split AS source_split, 'test' AS shadow_split, ",
    "\"label\" AS label, pair_id FROM read_parquet(", sqlq(locked_paired(B, pn)), ") ",
    "WHERE split IN ('validation','test')")))
  org[, origin := fifelse(source_site == A,
                          c(train = "A_train", validation = "A_val", test = "A_test")[source_split],
                          c(validation = "B_val", test = "B_test")[source_split])]
  stopifnot(!anyNA(org$origin))
  org[, `:=`(train_site = A, test_site = B, panel = pn)]
  setcolorder(org, c("record_id", "origin", "train_site", "test_site", "panel", "source_site",
                     "source_split", "shadow_split", "label", "pair_id"))
  setorder(org, origin, pair_id, record_id)
  fwrite(org, file.path(FEAT, paste0(tag, "_origin.csv")))

  ## ---- read back and check the shadow parquet ----
  sh <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(outp), ")")))
  lkA <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(locked_paired(A, pn)), ")")))
  lkB <- as.data.table(dbGetQuery(con, paste0("SELECT * FROM read_parquet(", sqlq(locked_paired(B, pn)),
                                              ") WHERE split IN ('validation','test')")))
  expected_names <- c(CORE, paste0("conv__", an), ratio_cols)
  gate("column_names_order", A, pn, as.numeric(!identical(names(sh), expected_names)), 0,
       "core + conv__ + ratio_conv__ in the locked preprocessor order")
  sh <- merge(sh, org[, .(record_id, origin)], by = "record_id", all.x = TRUE, sort = FALSE)
  gate("origin_map_complete", A, pn, sum(is.na(sh$origin)) + abs(nrow(sh) - nrow(org)), 0,
       sprintf("%d shadow rows mapped to an origin", nrow(sh)))
  ## counts per split and origin
  cnt <- sh[, .N, by = .(split, origin)]
  lkA_cnt <- lkA[, .N, by = split]; lkB_cnt <- lkB[, .N, by = split]
  want <- c(A_train = lkA_cnt[split == "train", N], A_val = lkA_cnt[split == "validation", N],
            A_test = lkA_cnt[split == "test", N], B_val = lkB_cnt[split == "validation", N],
            B_test = lkB_cnt[split == "test", N])
  got <- setNames(cnt$N, cnt$origin)[names(want)]
  split_ok <- all(cnt[origin == "A_train", split] == "train") && all(cnt[origin == "A_val", split] == "validation") &&
    all(cnt[origin %in% c("A_test", "B_val", "B_test"), split] == "test")
  gate("rows_per_origin_and_split", A, pn, sum(abs(got - want)) + as.numeric(!split_ok), 0,
       paste(sprintf("%s=%d", names(want), want), collapse = " "))
  ## A rows identical to the locked A parquet (all columns that exist in both)
  shA <- sh[origin %in% c("A_train", "A_val", "A_test")]
  setkey(shA, record_id); lkA2 <- copy(lkA); setkey(lkA2, record_id)
  cmpA <- c(CORE, paste0("conv__", an), ratio_cols)
  badA <- cmpA[!vapply(cmpA, function(cc) identical(shA[[cc]], lkA2[[cc]]), TRUE)]
  gate("A_rows_identical_to_locked", A, pn, length(badA) + as.numeric(!identical(shA$record_id, lkA2$record_id)), 0,
       if (length(badA)) paste(badA, collapse = ",") else sprintf("%d A rows, %d columns identical", nrow(shA), length(cmpA)))
  ## B rows: core (except site/split) identical; conv__ = stored (converted); ratios
  shB <- sh[origin %in% c("B_val", "B_test")]
  setkey(shB, record_id); lkB2 <- copy(lkB); setkey(lkB2, record_id)
  brec <- as.data.table(dbGetQuery(con, "SELECT * FROM brec")); setkey(brec, record_id)
  cmpB <- setdiff(CORE, c("site", "split"))
  badB <- cmpB[!vapply(cmpB, function(cc) identical(shB[[cc]], lkB2[[cc]]), TRUE)]
  fac <- function(a) if (pn == "TFT" && a == "a01") (if (A == "Samsung") 100 else 1 / 100) else 1
  conv_dev <- max(vapply(an, function(a) {
    ref <- if (fac(a) == 1) lkB2[[paste0("conv__", a)]] else
      if (A == "Samsung") lkB2[[paste0("conv__", a)]] * 100 else lkB2[[paste0("conv__", a)]] / 100
    max(abs(shB[[paste0("conv__", a)]] - ref))
  }, 0))
  rat_dev <- max(vapply(A_list, function(f) {
    ref <- if (f %in% B_list) lkB2[[paste0("ratio_conv__", f)]] else brec[[paste0("rr__", f)]]
    max(abs(shB[[paste0("ratio_conv__", f)]] - ref))
  }, 0))
  gate("B_rows_core_identical", B, pn, length(badB) + as.numeric(!all(shB$site == A) || !all(shB$split == "test")), 0,
       if (length(badB)) paste(badB, collapse = ",") else sprintf("%d B rows; site relabelled %s, split test", nrow(shB), A))
  gate("B_rows_conv_values", B, pn, conv_dev, 0,
       if (pn == "TFT") sprintf("conv__ = stored B values; total T3 x %s", if (A == "Samsung") "100" else "1/100") else
         "conv__ = stored B values")
  gate("B_rows_ratio_values", B, pn, rat_dev, 0, "ratio_conv__ = stored (in B's list) or recomputed (absent)")
  nonfinite <- sum(vapply(c("age", paste0("conv__", an), ratio_cols), function(cc) sum(!is.finite(sh[[cc]])), 0))
  gate("predictors_finite", A, pn, nonfinite, 0, "non-finite age / conv__ / ratio_conv__ cells")
  ## trainer contract invariants (also checked by the trainer itself and the dry run)
  dup_rec <- sh[, .N, by = .(site, panel, split, record_id)][N != 1L, .N]
  bad_blk <- sh[, .(n = .N, wbit = sum(label == 1L), pts = uniqueN(patient_key)), by = .(split, pair_id)][
    n != 4L | wbit != 2L | pts != 2L, .N]
  pk_overlap <- length(intersect(unique(lkA$patient_key), unique(lkB$patient_key)))
  pid_overlap <- length(intersect(unique(lkA$pair_id), unique(lkB$pair_id)))
  pk_splits <- sh[, uniqueN(split), by = patient_key][V1 != 1L, .N]
  gate("record_id_unique_per_split", A, pn, dup_rec, 0, "")
  gate("pair_blocks_4_2_2", A, pn, bad_blk, 0, "4 records / 2 simulated / 2 patients per (split, pair_id)")
  gate("A_B_disjoint_ids", A, pn, pk_overlap + pid_overlap, 0, "patient_key and pair_id sets of A and B disjoint")
  gate("patient_single_split", A, pn, pk_splits, 0, "no patient_key spans two shadow splits")
  cat(sprintf("%s: shadow parquet %s (%d rows: %s)\n", tag, basename(outp), nrow(sh),
              paste(sprintf("%s=%d", names(got), got), collapse = " ")))

  ## ---- roots (config byte copy) ----
  for (grp in c("DEPT", "NODEPT")) {
    rn <- sprintf("A7_XS_%s_%s_%s", A, pn, grp)
    root <- file.path(ROOTS, rn)
    dir.create(file.path(root, "config"), recursive = TRUE, showWarnings = FALSE)
    dst <- file.path(root, "config", "analysis_config.json")
    stopifnot(file.copy(locked_cfg_path, dst, overwrite = TRUE))
    same_bytes <- unname(tools::md5sum(dst)) == unname(tools::md5sum(locked_cfg_path))
    same_json <- identical(fromJSON(dst, simplifyVector = FALSE), cfg)
    gate("config_identical_to_locked", rn, pn, as.numeric(!(same_bytes && same_json)), 0,
         "byte-identical copy; parsed JSON identical (no change for A7)")
    manifest_rows[[length(manifest_rows) + 1L]] <- data.table(
      root_name = rn, run_group = grp, train_site = A, test_site = B, panel = pn, sites = A,
      configurations = "conventional ratio_augmented",
      categorical = if (grp == "DEPT") "coarse_location sex department" else "coarse_location sex",
      seed = 20260822L, paired_glob = outp, records_key = tag,
      compare_locked = TRUE,
      root_path = normalizePath(root, winslash = "/"))
    for (cf in c("conventional", "ratio_augmented")) {
      expected_rows[[length(expected_rows) + 1L]] <- data.table(
        root_name = rn, site = A, configuration = cf,
        predictors = paste(c("age", paste0("conv__", an), if (cf == "ratio_augmented") ratio_cols), collapse = ";"))
    }
  }
  record_rows[[tag]] <- org[, .(records_key = tag, site = A, split = shadow_split, record_id, origin)]
  dbExecute(con, "DROP TABLE IF EXISTS brec")
}

man <- rbindlist(manifest_rows)
man[, ord := match(run_group, c("DEPT", "NODEPT"))]
setorder(man, ord, panel, train_site); man[, ord := NULL]
fwrite(man, file.path(ROOTS, "manifest.csv"))
fwrite(rbindlist(expected_rows), file.path(ROOTS, "expected_predictors.csv"))
recs <- rbindlist(record_rows)
dbWriteTable(con, "exp_recs", as.data.frame(recs), overwrite = TRUE)
er <- normalizePath(file.path(ROOTS, "expected_records.parquet"), winslash = "/", mustWork = FALSE)
if (file.exists(er)) file.remove(er)
dbExecute(con, paste0("COPY (SELECT * FROM exp_recs ORDER BY records_key, split, record_id) TO ", sqlq(er),
                      " (FORMAT PARQUET)"))
write_gates()
cat(sprintf("\nA7 build: %d roots in manifest; all %d gates passed. Runtime %.1f s\n", nrow(man), length(gate_rows),
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
