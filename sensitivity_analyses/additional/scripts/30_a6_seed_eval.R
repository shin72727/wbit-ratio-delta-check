# A6 training-seed variability (Supplemental Table 14A-B; Table 2 footnote): evaluation. Outputs
# results/seeds_*.
#
# Additional analysis.
# The locked seed 20260822 remains the primary result.
#
# Prediction sources (neural network, conventional and ratio-augmented):
#   locked     <analysis root>/outputs/predictions/fnn (seed 20260822, primary)
#   gate       roots_seed/A6_SEED_S20260822 (gate A6-1 only; must reproduce the locked predictions)
#   seeds      roots_seed/A6_SEED_S{seed} for CBC and TFT (all 10 seeds) and LFT (6006-10010);
#              band_dose/roots/SEED_top10_{1001..5005} for LFT (reused after gate A6-2)
#   LFTM       band_dose/roots/LFTM_{broad7,narrow7} (seed 20260822) and
#              roots_seed/A6_LFTM_{broad7,narrow7}_S{seed}; ratio_augmented only, LFT
#   rule       locked rule predictions (deterministic; used for gate G0 only)
# Gates: G0 (regenerated common draws reproduce the stored per-draw AUROC of fnn and rule x
#   {conventional, ratio_augmented}, all 6 strata, <= 1e-12), G0-point (unit-weight AUROC,
#   partial AUROC, threshold, sensitivity, specificity of the locked predictions equal
#   test_metrics.csv, <= 1e-12), A6-1 (gate root reproduces the 12 locked models, max |score diff|
#   <= 1e-12, identical thresholds), A6-2 / A6-3 / A6-5 (from logs/30_a6_reuse_check.csv,
#   30_a6_config_check.csv, 30_a6_contract_check.csv), A6-4 (every stored threshold equals the
#   recomputed validation order statistic, validation specificity >= 0.99, model_seed as expected).
# No result file is written unless every gate passes (the gates file is always written).
LOCKED <- "<analysis root>"
BD <- "<rank-band folder>"
AW <- "<additional-analysis folder>"
RS <- file.path(AW, "roots_seed")
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table); library(jsonlite) })
source(file.path(AW, "scripts", "auc_functions.R"))   # AUROC computation of the locked 06_evaluate.R
source(file.path(AW, "scripts", "rule_functions.R"))  # select_validation_threshold (locked threshold rule)
## ---- verbatim from <analysis root>/scripts/06_evaluate.R (roc_points, partial_auc) ----
roc_points <- function(label, score) {
  d <- data.table(label = as.integer(label), score = as.numeric(score))
  d <- d[!is.na(label) & is.finite(score)]
  n_positive <- sum(d$label == 1L)
  n_negative <- sum(d$label == 0L)
  if (!n_positive || !n_negative) {
    return(data.table(fpr = numeric(), tpr = numeric()))
  }
  grouped <- d[, .(
    positive = sum(label == 1L), negative = sum(label == 0L)
  ), by = score]
  setorder(grouped, -score)
  data.table(
    fpr = c(0, cumsum(grouped$negative) / n_negative),
    tpr = c(0, cumsum(grouped$positive) / n_positive)
  )
}

partial_auc <- function(label, score, minimum_specificity) {
  max_fpr <- 1 - minimum_specificity
  if (!is.finite(max_fpr) || max_fpr <= 0 || max_fpr >= 1) {
    stop("minimum_specificity must be strictly between zero and one")
  }
  curve <- roc_points(label, score)
  if (!nrow(curve)) {
    return(c(raw = NA_real_, normalised = NA_real_))
  }
  exact <- which(abs(curve$fpr - max_fpr) < 1e-15)
  below <- which(curve$fpr < max_fpr)
  x <- curve$fpr[below]
  y <- curve$tpr[below]
  if (length(exact)) {
    y_at_limit <- max(curve$tpr[exact])
  } else {
    above <- which(curve$fpr > max_fpr)[1L]
    if (is.na(above) || !length(below)) {
      return(c(raw = NA_real_, normalised = NA_real_))
    }
    lower <- tail(below, 1L)
    x0 <- curve$fpr[lower]
    x1 <- curve$fpr[above]
    y0 <- curve$tpr[lower]
    y1 <- curve$tpr[above]
    if (x1 <= x0) stop("Non-increasing ROC interpolation interval")
    y_at_limit <- y0 + (max_fpr - x0) * (y1 - y0) / (x1 - x0)
  }
  x <- c(x, max_fpr)
  y <- c(y, y_at_limit)
  area <- sum(diff(x) * (head(y, -1L) + tail(y, -1L)) / 2)
  c(raw = area, normalised = area / max_fpr)
}
## ---- end verbatim ----

t_start <- Sys.time()
LOG <- file.path(AW, "logs", "30_a6_seed_eval.log")
cat("", file = LOG)
say <- function(...) { msg <- paste0(...); cat(msg, "\n"); cat(msg, "\n", file = LOG, append = TRUE) }
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
ci6 <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, type = 6)
cfg <- fromJSON(file.path(LOCKED, "config", "analysis_config.json"), simplifyVector = FALSE)
REPS <- as.integer(cfg$bootstrap_replicates); stopifnot(REPS == 2000L)
TS <- as.numeric(cfg$operating_threshold$target_specificity); stopifnot(abs(TS - 0.99) < 1e-12)
LOCKED_SEED <- as.integer(cfg$seeds$fnn); stopifnot(LOCKED_SEED == 20260822L)
SEEDS <- c(1001L, 2002L, 3003L, 4004L, 5005L, 6006L, 7007L, 8008L, 9009L, 10010L)
REUSE <- c(1001L, 2002L, 3003L, 4004L, 5005L)
SITES <- c("Samsung", "Ilsan"); PANELS <- c("CBC", "LFT", "TFT"); CFGS <- c("conventional", "ratio_augmented")
RES <- file.path(AW, "results")
say("A6 seed evaluation started ", format(t_start))

gate_rows <- list()
gate <- function(name, site, panel, value, tolerance, pass, detail = "") {
  gate_rows[[length(gate_rows) + 1L]] <<- data.table(gate = name, site = site, panel = panel,
    value = as.character(value), tolerance = as.character(tolerance), pass = isTRUE(pass), detail = detail)
}
truthy <- function(x) as.character(x) %in% c("TRUE", "True", "true")

## ------------------------------------------------------------ 0. pre-training gate logs
cc <- fread(file.path(AW, "logs", "30_a6_contract_check.csv"), colClasses = "character")
for (rn in unique(cc$root_name)) {
  x <- cc[root_name == rn]
  gate("A6-5 contract dry run", "both", paste(unique(x$panel), collapse = " "), sum(!truthy(x$passed)), 0,
       all(truthy(x$passed)), sprintf("%s: %d site x panel x configuration checks; retained predictors, order and transforms equal the reference preprocessor", rn, nrow(x)))
}
rcu <- fread(file.path(AW, "logs", "30_a6_reuse_check.csv"), colClasses = "character")
for (s in REUSE) {
  x <- rcu[seed == as.character(s)]
  gate("A6-2 reuse band_dose SEED_top10", "both", "LFT", sum(!truthy(x$passed)), 0,
       nrow(x) == 15L && all(truthy(x$passed)), sprintf("seed %d: %d checks (config, parquet content, model_seed, artifact sha256, retained set)", s, nrow(x)))
}
cfc <- fread(file.path(AW, "logs", "30_a6_config_check.csv"), colClasses = "character")
gate("A6-3 LFTM configs", "both", "LFT", sum(!truthy(cfc[grepl("^A6-3", check), passed])), 0,
     nrow(cfc[grepl("^A6-3", check)]) == 22L && all(truthy(cfc[grepl("^A6-3", check), passed])),
     "2 band_dose LFTM + 20 new LFTM configs equal the locked config except selected_ratio_counts.LFT = 7 and seeds.fnn")
gate("A6 configs (main and gate roots)", "both", "all", sum(!truthy(cfc[!grepl("^A6-3", check), passed])), 0,
     nrow(cfc[!grepl("^A6-3", check)]) == 11L && all(truthy(cfc[!grepl("^A6-3", check), passed])),
     "11 main/gate configs equal the locked config except seeds.fnn (gate root identical)")

## ------------------------------------------------------------ 1. prediction sources
pp <- function(root, det, st, pn, cf) file.path(root, "outputs", "predictions", det, sprintf("%s_%s_%s_predictions.parquet", st, pn, cf))
S <- list()
add <- function(...) S[[length(S) + 1L]] <<- data.table(...)
for (st in SITES) for (pn in PANELS) for (cf in CFGS) {
  add(det = "fnn", kind = "locked", set = "locked_selection", site = st, panel = pn, configuration = cf,
      seed = LOCKED_SEED, source = "locked workspace", path = pp(LOCKED, "fnn", st, pn, cf))
  add(det = "rule", kind = "locked_rule", set = "locked_selection", site = st, panel = pn, configuration = cf,
      seed = NA_integer_, source = "locked workspace (rule)", path = pp(LOCKED, "rule", st, pn, cf))
  add(det = "fnn", kind = "gate", set = "locked_selection", site = st, panel = pn, configuration = cf,
      seed = LOCKED_SEED, source = "roots_seed/A6_SEED_S20260822", path = pp(file.path(RS, "A6_SEED_S20260822"), "fnn", st, pn, cf))
  for (s in SEEDS) {
    if (pn == "LFT" && s %in% REUSE) {
      root <- file.path(BD, "roots", sprintf("SEED_top10_%d", s)); sname <- sprintf("band_dose/roots/SEED_top10_%d (reused)", s)
    } else {
      root <- file.path(RS, sprintf("A6_SEED_S%d", s)); sname <- sprintf("roots_seed/A6_SEED_S%d", s)
    }
    add(det = "fnn", kind = "seed", set = "locked_selection", site = st, panel = pn, configuration = cf,
        seed = s, source = sname, path = pp(root, "fnn", st, pn, cf))
  }
}
for (st in SITES) for (b in c("broad7", "narrow7")) {
  add(det = "fnn", kind = "lftm_locked", set = b, site = st, panel = "LFT", configuration = "ratio_augmented",
      seed = LOCKED_SEED, source = sprintf("band_dose/roots/LFTM_%s", b),
      path = pp(file.path(BD, "roots", paste0("LFTM_", b)), "fnn", st, "LFT", "ratio_augmented"))
  for (s in SEEDS)
    add(det = "fnn", kind = "lftm", set = b, site = st, panel = "LFT", configuration = "ratio_augmented",
        seed = s, source = sprintf("roots_seed/A6_LFTM_%s_S%d", b, s),
        path = pp(file.path(RS, sprintf("A6_LFTM_%s_S%d", b, s)), "fnn", st, "LFT", "ratio_augmented"))
}
src <- rbindlist(S)
src[, col := ifelse(det == "rule", paste("rule", configuration, sep = "|"),
                    paste(kind, set, configuration, seed, sep = "|"))]
stopifnot(!anyDuplicated(src[, .(site, panel, col)]))
missing <- src[!file.exists(path)]
if (nrow(missing)) { print(missing[, .(site, panel, col, path)]); stop("Missing prediction parquets: ", nrow(missing)) }
say("Prediction sources: ", nrow(src), " (", nrow(src[det == "fnn"]), " fnn, ", nrow(src[det == "rule"]), " rule)")

read_pred <- function(path, det) {
  ms <- if (det == "fnn") "CAST(model_seed AS BIGINT) AS model_seed" else "CAST(NULL AS BIGINT) AS model_seed"
  as.data.table(dbGetQuery(con, paste0(
    "SELECT CAST(split AS VARCHAR) AS split, CAST(pair_id AS VARCHAR) AS pair_id, ",
    "CAST(record_id AS VARCHAR) AS record_id, CAST(\"label\" AS INTEGER) AS \"label\", ",
    "CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS stored_threshold, ",
    "CAST(site AS VARCHAR) AS site, CAST(panel AS VARCHAR) AS panel, ",
    "CAST(\"configuration\" AS VARCHAR) AS cfg, CAST(detector AS VARCHAR) AS det, ", ms, " ",
    "FROM read_parquet(", sqlq(normalizePath(path, winslash = "/")), ") ",
    "WHERE split IN ('validation','test') ORDER BY split, pair_id, record_id")))
}

## ------------------------------------------------------------ 2. read, align, point metrics
test_tabs <- list(); pidx_of <- list(); mrows <- list(); full_keep <- list()
for (st in SITES) for (pn in PANELS) {
  tag <- paste(st, pn, sep = "_"); t0 <- Sys.time()
  s_src <- src[site == st & panel == pn]
  stopifnot(s_src$kind[1] == "locked", s_src$configuration[1] == "conventional")
  base <- NULL; pidx <- NULL
  for (i in seq_len(nrow(s_src))) {
    r <- s_src[i]
    d <- read_pred(r$path, r$det)
    if (!all(d$site == st) || !all(d$panel == pn) || !all(d$cfg == r$configuration) || !all(d$det == r$det))
      stop("site/panel/configuration/detector mismatch: ", tag, " ", r$col)
    seed_ok <- if (r$det == "fnn") all(!is.na(d$model_seed) & d$model_seed == r$seed) else NA
    finite_ok <- all(is.finite(d$score))
    thr <- select_validation_threshold(d$score, d$split, d$label, TS)
    stored_ok <- uniqueN(d$stored_threshold) == 1L && identical(thr$threshold, d$stored_threshold[1L])
    te <- d[split == "test"]
    if (is.null(base)) {
      base <- te[, .(pair_id, record_id, label)]
      pidx <- cumsum(c(TRUE, base$pair_id[-1L] != base$pair_id[-nrow(base)]))
    }
    m <- match(base$record_id, te$record_id)
    if (nrow(te) != nrow(base) || anyNA(m) || !identical(te$label[m], base$label) || !identical(te$pair_id[m], base$pair_id))
      stop("test record sets differ: ", tag, " ", r$col)
    sc <- te$score[m]
    if (r$kind != "gate") base[[r$col]] <- sc
    if (r$kind %in% c("gate", "locked")) full_keep[[paste(tag, r$kind, r$configuration)]] <- d[, .(split, record_id, score, stored_threshold)]
    pa <- partial_auc(base$label, sc, 0.99)
    mrows[[length(mrows) + 1L]] <- data.table(
      det = r$det, kind = r$kind, set = r$set, site = st, panel = pn, configuration = r$configuration, seed = r$seed,
      col = r$col, source = r$source, threshold = thr$threshold, validation_specificity = thr$specificity,
      n_validation_controls = sum(d$split == "validation" & d$label == 0L),
      auroc = point_auc(base$label, sc, pidx),
      pauc_sp99_raw = unname(pa[["raw"]]), pauc_sp99_normalised = unname(pa[["normalised"]]),
      sensitivity = mean(sc[base$label == 1L] > thr$threshold),
      specificity = mean(sc[base$label == 0L] <= thr$threshold),
      n_test_records = nrow(base), stored_threshold_identical = stored_ok, model_seed_ok = seed_ok, finite_ok = finite_ok)
  }
  test_tabs[[tag]] <- base; pidx_of[[tag]] <- pidx
  say(sprintf("%s: %d sources aligned on %d test records (%d pair blocks), %.1fs", tag, nrow(s_src), nrow(base),
              max(pidx), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
M <- rbindlist(mrows)

## A6-4: thresholds, validation specificity, model_seed, finite scores (every fnn model incl. gate/reused/LFTM)
for (i in which(M$det == "fnn")) {
  r <- M[i]
  gate("A6-4 threshold/seed", r$site, r$panel,
       sprintf("val_spec=%.6f", r$validation_specificity), ">= 0.99; bit-identical stored threshold",
       r$stored_threshold_identical && r$validation_specificity >= TS && isTRUE(r$model_seed_ok) && r$finite_ok,
       sprintf("%s [%s]: stored threshold identical=%s; model_seed ok=%s; finite=%s", r$col, r$source,
               r$stored_threshold_identical, r$model_seed_ok, r$finite_ok))
}
## A6-1: gate root reproduces the 12 locked models (validation + test, per record)
for (st in SITES) for (pn in PANELS) for (cf in CFGS) {
  tag <- paste(st, pn, sep = "_")
  g <- full_keep[[paste(tag, "gate", cf)]]; l <- full_keep[[paste(tag, "locked", cf)]]
  same_ids <- identical(g$record_id, l$record_id) && identical(g$split, l$split)
  md <- if (same_ids) max(abs(g$score - l$score)) else NA_real_
  thr_same <- identical(g$stored_threshold[1L], l$stored_threshold[1L])
  gate("A6-1 locked-seed reproduction", st, pn, if (is.na(md)) "record sets differ" else format(md, digits = 3), "<= 1e-12",
       same_ids && !is.na(md) && md <= 1e-12 && thr_same,
       sprintf("%s: %d validation+test records; thresholds identical=%s", cf, nrow(g), thr_same))
}
## G0-point: locked fnn and rule point metrics vs test_metrics.csv
tm <- fread(file.path(LOCKED, "outputs", "evaluation", "test_metrics.csv"))
for (i in which(M$kind %in% c("locked", "locked_rule"))) {
  r <- M[i]
  ref <- tm[site == r$site & panel == r$panel & detector == r$det & configuration == r$configuration]
  stopifnot(nrow(ref) == 1L)
  dd <- c(auroc = abs(r$auroc - ref$auroc), pauc_raw = abs(r$pauc_sp99_raw - ref$pauc_sp99_raw),
          pauc_norm = abs(r$pauc_sp99_normalised - ref$pauc_sp99_normalised),
          threshold = abs(r$threshold - ref$threshold), sensitivity = abs(r$sensitivity - ref$sensitivity),
          specificity = abs(r$specificity - ref$specificity))
  gate("G0-point locked metrics vs test_metrics.csv", r$site, r$panel, format(max(dd), digits = 3), "<= 1e-12",
       all(is.finite(dd)) && max(dd) <= 1e-12, sprintf("%s %s: max |diff| over auroc, pAUC raw/normalised, threshold, sens, spec", r$det, r$configuration))
}

## ------------------------------------------------------------ 3. regenerated common draws
test_blocks <- fread(file.path(LOCKED, "outputs", "reporting", "cohort_and_test_pair_counts.csv"))
set.seed(as.integer(cfg$seeds$bootstrap))
stopifnot(identical(RNGkind(), c("Mersenne-Twister", "Inversion", "Rejection")))
jobs <- CJ(site = c("Ilsan", "Samsung"), panel = PANELS, unique = TRUE); setorder(jobs, site, panel)
stopifnot(identical(paste(jobs$site, jobs$panel),
                    c("Ilsan CBC", "Ilsan LFT", "Ilsan TFT", "Samsung CBC", "Samsung LFT", "Samsung TFT")))
draws <- list()
for (j in seq_len(nrow(jobs))) {
  st <- jobs$site[j]; pn <- jobs$panel[j]; tag <- paste(st, pn, sep = "_"); t0 <- Sys.time()
  bc <- test_blocks[site == st & panel == pn, test_pair_blocks]; stopifnot(length(bc) == 1L)
  s <- test_tabs[[tag]]; pidx <- pidx_of[[tag]]
  stopifnot(max(pidx) == bc, all(tabulate(pidx, nbins = bc) == 4L))
  score_cols <- setdiff(names(s), c("pair_id", "record_id", "label"))
  prepared <- lapply(score_cols, function(cn) prepare_weighted_auc(s$label, s[[cn]], pidx)); names(prepared) <- score_cols
  mat <- matrix(NA_real_, nrow = REPS, ncol = length(score_cols), dimnames = list(NULL, score_cols))
  for (r in seq_len(REPS)) {
    w <- tabulate(sample.int(bc, bc, replace = TRUE), nbins = bc)
    for (k in seq_along(score_cols)) mat[r, k] <- weighted_auc_prepared(prepared[[k]], w)
  }
  if (anyNA(mat)) stop(tag, ": NA bootstrap AUROC")
  draws[[tag]] <- mat
  say(sprintf("%s: %d draws x %d score columns, %.1fs", tag, REPS, length(score_cols), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

## G0: per-draw AUROC of the locked fnn/rule predictions equals the stored bootstrap file
stored <- fread(file.path(LOCKED, "outputs", "evaluation", "bootstrap_auroc_site_panel.csv"))
for (st in SITES) for (pn in PANELS) for (det in c("fnn", "rule")) for (cf in CFGS) {
  tag <- paste(st, pn, sep = "_")
  ref <- stored[detector == det & site == st & panel == pn & configuration == cf][order(replicate)]
  cn <- if (det == "fnn") paste("locked", "locked_selection", cf, LOCKED_SEED, sep = "|") else paste("rule", cf, sep = "|")
  ok_n <- nrow(ref) == REPS && identical(as.integer(ref$replicate), seq_len(REPS))
  md <- if (ok_n) max(abs(draws[[tag]][, cn] - ref$auroc)) else NA_real_
  gate("G0 common draws", st, pn, format(md, digits = 3), "<= 1e-12", ok_n && !is.na(md) && md <= 1e-12,
       sprintf("%s %s: %d draws vs stored per-draw AUROC", det, cf, nrow(ref)))
}

## supplementary check: locked-seed fnn delta AUROC and type-6 CI equal band_dose/main_ratio_vs_conventional_recomputed.csv
mr <- fread(file.path(BD, "main_ratio_vs_conventional_recomputed.csv"))
for (st in SITES) for (pn in PANELS) {
  tag <- paste(st, pn, sep = "_")
  a <- paste("locked", "locked_selection", "ratio_augmented", LOCKED_SEED, sep = "|")
  b <- paste("locked", "locked_selection", "conventional", LOCKED_SEED, sep = "|")
  dd <- draws[[tag]][, a] - draws[[tag]][, b]; q <- ci6(dd)
  pt <- M[site == st & panel == pn & col == a, auroc] - M[site == st & panel == pn & col == b, auroc]
  ref <- mr[site == st & panel == pn & detector == "fnn"]; stopifnot(nrow(ref) == 1L)
  md <- max(abs(c(pt - ref$delta, q[1] - ref$lo6, q[2] - ref$hi6)))
  gate("G0-delta locked fnn delta and CI vs main_ratio_vs_conventional_recomputed.csv", st, pn, format(md, digits = 3),
       "<= 1e-12", md <= 1e-12, "delta, lo6, hi6")
}

G <- rbindlist(gate_rows)
fwrite(G, file.path(RES, "seeds_gates.csv"))
say(sprintf("Gates: %d checks, %d failed", nrow(G), sum(!G$pass)))
print(G[, .(n = .N, failed = sum(!pass)), by = gate])
if (!all(G$pass)) { print(G[pass == FALSE]); stop("A6 gate(s) FAILED: no result files written.") }
say("All gates passed.")

## ------------------------------------------------------------ 4. per-model table
M[, `:=`(auroc_ci_lower = NA_real_, auroc_ci_upper = NA_real_)]
for (i in seq_len(nrow(M))) {
  tag <- paste(M$site[i], M$panel[i], sep = "_")
  if (M$kind[i] == "gate") next
  q <- ci6(draws[[tag]][, M$col[i]])
  set(M, i, c("auroc_ci_lower", "auroc_ci_upper"), list(q[1], q[2]))
}
M[, seed_group := fifelse(seed == LOCKED_SEED, "locked", "additional")]
models_out <- M[det == "fnn" & kind != "gate",
  .(site, panel, ratio_set = set, configuration, seed, seed_group, auroc, auroc_ci_lower, auroc_ci_upper,
    threshold, sensitivity, specificity, pauc_sp99_raw, pauc_sp99_normalised, validation_specificity,
    n_validation_controls, n_test_records, source)]
models_out[, `:=`(po = match(panel, PANELS), so = match(site, SITES), co = match(configuration, CFGS),
                  ro = match(ratio_set, c("locked_selection", "broad7", "narrow7")))]
setorder(models_out, po, so, ro, co, seed); models_out[, c("po", "so", "co", "ro") := NULL]

## ------------------------------------------------------------ 5. per-seed deltas (ratio - conventional)
mcol <- function(st_, pn_, set_, cf_, seed_) {
  r <- M[site == st_ & panel == pn_ & set == set_ & configuration == cf_ & seed == seed_ &
           kind %in% c("locked", "seed", "lftm_locked", "lftm")]
  stopifnot(nrow(r) == 1L); r
}
contrast <- function(st, pn, a, b) {   # a, b: one-row M tables
  tag <- paste(st, pn, sep = "_"); D <- draws[[tag]][, a$col] - draws[[tag]][, b$col]; q <- ci6(D)
  data.table(delta = a$auroc - b$auroc, ci_lower = q[1], ci_upper = q[2], sd_boot = sd(D),
             auroc_minuend = a$auroc, auroc_subtrahend = b$auroc,
             delta_sensitivity = a$sensitivity - b$sensitivity, delta_specificity = a$specificity - b$specificity,
             delta_pauc_sp99_normalised = a$pauc_sp99_normalised - b$pauc_sp99_normalised)
}
ALL_SEEDS <- c(LOCKED_SEED, SEEDS)
drows <- list()
for (pn in PANELS) for (st in SITES) for (s in ALL_SEEDS) {
  cv <- mcol(st, pn, "locked_selection", "conventional", s); ra <- mcol(st, pn, "locked_selection", "ratio_augmented", s)
  x <- contrast(st, pn, ra, cv)
  drows[[length(drows) + 1L]] <- cbind(data.table(site = st, panel = pn, seed = s,
    seed_group = if (s == LOCKED_SEED) "locked" else "additional",
    auroc_conventional = cv$auroc, auroc_ratio_augmented = ra$auroc),
    x[, .(delta_auroc = delta, ci_lower, ci_upper, sd_boot)],
    data.table(sens_conventional = cv$sensitivity, sens_ratio_augmented = ra$sensitivity,
               spec_conventional = cv$specificity, spec_ratio_augmented = ra$specificity),
    x[, .(delta_sensitivity, delta_specificity, delta_pauc_sp99_normalised)],
    data.table(source_conventional = cv$source, source_ratio_augmented = ra$source))
}
DL <- rbindlist(drows)
DL[, `:=`(ci_above_0 = ci_lower > 0, ci_below_0 = ci_upper < 0)]

## ------------------------------------------------------------ 6. per-site-panel summaries
sumfun <- function(x, seed_set) {
  data.table(seed_set = seed_set, n_seeds = nrow(x),
    auroc_conventional_mean = mean(x$auroc_conventional), auroc_conventional_sd = sd(x$auroc_conventional),
    auroc_ratio_mean = mean(x$auroc_ratio_augmented), auroc_ratio_sd = sd(x$auroc_ratio_augmented),
    delta_auroc_mean = mean(x$delta_auroc), delta_auroc_sd_seed = sd(x$delta_auroc),
    delta_auroc_min = min(x$delta_auroc), delta_auroc_max = max(x$delta_auroc),
    n_delta_gt_0 = sum(x$delta_auroc > 0), n_ci_above_0 = sum(x$ci_above_0), n_ci_below_0 = sum(x$ci_below_0),
    sens_conventional_mean = mean(x$sens_conventional), sens_conventional_sd = sd(x$sens_conventional),
    sens_ratio_mean = mean(x$sens_ratio_augmented), sens_ratio_sd = sd(x$sens_ratio_augmented),
    spec_conventional_mean = mean(x$spec_conventional), spec_conventional_sd = sd(x$spec_conventional),
    spec_ratio_mean = mean(x$spec_ratio_augmented), spec_ratio_sd = sd(x$spec_ratio_augmented),
    delta_sens_mean = mean(x$delta_sensitivity), delta_sens_sd = sd(x$delta_sensitivity),
    delta_spec_mean = mean(x$delta_specificity), delta_spec_sd = sd(x$delta_specificity),
    sd_boot_mean = mean(x$sd_boot))
}
srows <- list()
for (pn in PANELS) for (st in SITES) {
  x <- DL[site == st & panel == pn]; lk <- x[seed == LOCKED_SEED]
  for (ss in c("additional_10", "all_11")) {
    xs <- if (ss == "additional_10") x[seed != LOCKED_SEED] else x
    stopifnot(nrow(xs) == if (ss == "additional_10") 10L else 11L)
    srows[[length(srows) + 1L]] <- cbind(data.table(site = st, panel = pn), sumfun(xs, ss),
      data.table(locked_delta_auroc = lk$delta_auroc, locked_ci_lower = lk$ci_lower, locked_ci_upper = lk$ci_upper,
                 sd_boot_locked = lk$sd_boot))
  }
}
SM <- rbindlist(srows)
SM[, `:=`(sd_seed_over_sd_boot = delta_auroc_sd_seed / sd_boot_mean,
          approx_sd_single_seed_estimate = sqrt(delta_auroc_sd_seed^2 + sd_boot_mean^2),
          seed_sd_small_relative_to_effect = delta_auroc_sd_seed < 0.25 * abs(delta_auroc_mean))]
## interpretation (decided in the plan; applied to the 10 additional seeds)
SM[, interpretation := NA_character_]
for (i in which(SM$seed_set == "additional_10")) {
  r <- SM[i]
  txt <- if (r$panel == "CBC") {
    if (r$n_delta_gt_0 >= 9L) "a consistent but small gain (>= 9 of 10 seeds with delta AUROC > 0)"
    else "not distinguishable from training variability (< 9 of 10 seeds with delta AUROC > 0)"
  } else {
    if (r$n_delta_gt_0 == 10L) "all 10 additional seeds delta AUROC > 0"
    else sprintf("%d of 10 additional seeds with delta AUROC <= 0", 10L - r$n_delta_gt_0)
  }
  txt <- paste0(txt, "; seed variability ", if (r$seed_sd_small_relative_to_effect) "small" else "not small",
                " relative to the effect (SD_seed ", if (r$seed_sd_small_relative_to_effect) "<" else ">=", " 0.25 x |mean delta|)")
  set(SM, i, "interpretation", txt)
}
panel_rule <- rbindlist(lapply(c("LFT", "TFT"), function(pn) {
  x <- SM[panel == pn & seed_set == "additional_10"]
  data.table(panel = pn, rule = "all 10 additional seeds delta AUROC > 0 at both sites",
             met = all(x$n_delta_gt_0 == 10L),
             statement = if (all(x$n_delta_gt_0 == 10L)) "Training-seed variability does not change the conclusions"
                         else paste(sprintf("%s: %d of 10 seeds with delta AUROC <= 0", x$site, 10L - x$n_delta_gt_0), collapse = "; "))
}))

## ------------------------------------------------------------ 7. LFTM broad vs narrow
lrows <- list()
for (st in SITES) for (s in ALL_SEEDS) {
  cv <- mcol(st, "LFT", "locked_selection", "conventional", s)
  br <- mcol(st, "LFT", "broad7", "ratio_augmented", s); nr <- mcol(st, "LFT", "narrow7", "ratio_augmented", s)
  for (cc in list(list("broad7 - conventional", br, cv), list("narrow7 - conventional", nr, cv), list("broad7 - narrow7", br, nr))) {
    x <- contrast(st, "LFT", cc[[2]], cc[[3]])
    lrows[[length(lrows) + 1L]] <- cbind(data.table(site = st, panel = "LFT", seed = s,
      seed_group = if (s == LOCKED_SEED) "locked" else "additional", contrast = cc[[1]]), x,
      data.table(source_minuend = cc[[2]]$source, source_subtrahend = cc[[3]]$source))
  }
}
LM <- rbindlist(lrows)
LM[, `:=`(ci_above_0 = ci_lower > 0, ci_below_0 = ci_upper < 0)]
lsrows <- list()
for (st in SITES) for (ctr in unique(LM$contrast)) {
  x <- LM[site == st & contrast == ctr]; lk <- x[seed == LOCKED_SEED]
  for (ss in c("additional_10", "all_11")) {
    xs <- if (ss == "additional_10") x[seed != LOCKED_SEED] else x
    lsrows[[length(lsrows) + 1L]] <- data.table(site = st, panel = "LFT", contrast = ctr, seed_set = ss, n_seeds = nrow(xs),
      delta_mean = mean(xs$delta), delta_sd_seed = sd(xs$delta), delta_min = min(xs$delta), delta_max = max(xs$delta),
      n_delta_gt_0 = sum(xs$delta > 0), n_ci_above_0 = sum(xs$ci_above_0), n_ci_below_0 = sum(xs$ci_below_0),
      delta_sens_mean = mean(xs$delta_sensitivity), delta_sens_sd = sd(xs$delta_sensitivity),
      delta_spec_mean = mean(xs$delta_specificity), delta_spec_sd = sd(xs$delta_specificity),
      sd_boot_mean = mean(xs$sd_boot), locked_delta = lk$delta, locked_ci_lower = lk$ci_lower,
      locked_ci_upper = lk$ci_upper, sd_boot_locked = lk$sd_boot)
  }
}
LS <- rbindlist(lsrows)
LS[, `:=`(sd_seed_over_sd_boot = delta_sd_seed / sd_boot_mean,
          approx_sd_single_seed_estimate = sqrt(delta_sd_seed^2 + sd_boot_mean^2))]
LS[, interpretation := NA_character_]
for (i in which(LS$contrast == "broad7 - narrow7" & LS$seed_set == "additional_10")) {
  r <- LS[i]
  robust <- r$n_delta_gt_0 >= 9L && r$delta_mean > 2 * r$delta_sd_seed
  set(LS, i, "interpretation", paste0(
    if (robust) "broad > narrow is robust to the training seed" else "not distinguishable from training variability",
    sprintf(" (%d of 10 seeds > 0; mean %s %s 2 x SD_seed %s); small difference, to be interpreted cautiously",
            r$n_delta_gt_0, format(signif(r$delta_mean, 3)), if (r$delta_mean > 2 * r$delta_sd_seed) ">" else "<=",
            format(signif(2 * r$delta_sd_seed, 3)))))
}

## ------------------------------------------------------------ 8. write
fwrite(models_out, file.path(RES, "seeds_models.csv"))
fwrite(DL, file.path(RES, "seeds_deltas.csv"))
fwrite(SM, file.path(RES, "seeds_summary.csv"))
fwrite(panel_rule, file.path(RES, "seeds_panel_rules.csv"))
fwrite(LM, file.path(RES, "seeds_lftm.csv"))
fwrite(LS, file.path(RES, "seeds_lftm_summary.csv"))
saveRDS(list(draws = draws, columns = src[, .(site, panel, kind, set, configuration, seed, col, source)],
             note = "per-draw AUROC; regenerated locked common draws (seed 20260901, strata Ilsan CBC/LFT/TFT then Samsung CBC/LFT/TFT)"),
        file.path(RES, "seeds_bootstrap_draws.rds"), compress = TRUE)

f4 <- function(x) ifelse(round(x, 4) == 0, sprintf("%+.5f", x), sprintf("%+.4f", x))
say("\n--- Neural network, ratio-augmented minus conventional: 10 additional seeds (locked seed separately) ---")
for (i in which(SM$seed_set == "additional_10")) {
  r <- SM[i]
  say(sprintf("%s %-7s mean %s (SD %.4f; range %s to %s); >0 in %d/10; CI>0 %d; CI<0 %d | locked %s (%s to %s) | SD_boot locked %.4f, mean %.4f; ratio %.2f",
              r$panel, r$site, f4(r$delta_auroc_mean), r$delta_auroc_sd_seed, f4(r$delta_auroc_min), f4(r$delta_auroc_max),
              r$n_delta_gt_0, r$n_ci_above_0, r$n_ci_below_0, f4(r$locked_delta_auroc), f4(r$locked_ci_lower), f4(r$locked_ci_upper),
              r$sd_boot_locked, r$sd_boot_mean, r$sd_seed_over_sd_boot))
}
say("\n--- LFTM ---")
for (i in which(LS$seed_set == "additional_10")) {
  r <- LS[i]
  say(sprintf("%-7s %-22s mean %s (SD %.4f; range %s to %s); >0 %d/10; CI>0 %d; locked %s (%s to %s)", r$site, r$contrast,
              f4(r$delta_mean), r$delta_sd_seed, f4(r$delta_min), f4(r$delta_max), r$n_delta_gt_0, r$n_ci_above_0,
              f4(r$locked_delta), f4(r$locked_ci_lower), f4(r$locked_ci_upper)))
}
say(sprintf("\nA6 evaluation complete in %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
