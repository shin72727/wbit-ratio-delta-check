# Memory-bounded evaluation of the rule-based and network predictions on the
# locked test partition: test metrics, validation-threshold audit, and
# pair-block bootstrap intervals of the AUROC.
#
# Prediction files are discovered recursively below outputs/predictions.  Both
# detectors must use the exact configurations conventional and ratio_augmented
# and must contain validation plus locked-test rows.  Thresholds are
# independently reproduced from validation controls before any test
# performance is calculated.
#
# The 2000-replicate bootstrap resamples non-overlapping pair_id blocks; every
# detector and configuration is evaluated on the same draws.
# For large CBC strata, resampled blocks are represented by integer
# multiplicities.  AUROC is then evaluated on score groups with multiplicity
# weights; this is algebraically identical to expanding every sampled block,
# avoids per-replicate sorting, and handles score ties with half credit.

# The analysis root is WBIT_ANALYSIS_ROOT or, when that is not set, the default
# path below.  common.R is read from the folder of this script; when the script
# is not run through Rscript, from <analysis root>/scripts.
analysis_dir <- Sys.getenv("WBIT_ANALYSIS_ROOT", unset = "")
if (!nzchar(analysis_dir)) {
  analysis_dir <- "<analysis root>"
}
.libPaths(c(file.path(analysis_dir, "r_lib"), .libPaths()))
script_dir <- local({
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
    dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
  } else {
    file.path(analysis_dir, "scripts")
  }
})
source(file.path(script_dir, "common.R"))

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

required_detectors <- c("fnn", "rule")
required_configurations <- c("conventional", "ratio_augmented")
required_splits <- c("validation", "test")
canonical_columns <- c(
  "site", "panel", "split", "pair_id", "record_id",
  "recipient_event_id", "donor_event_id", "label", "patient_key",
  "collection_date", "coarse_location", "age", "sex", "department"
)
required_prediction_columns <- c(
  "detector", "configuration", canonical_columns, "score", "threshold"
)

scalar_query <- function(con, sql) {
  answer <- dbGetQuery(con, sql)
  if (nrow(answer) != 1L || ncol(answer) != 1L) {
    stop("Expected a scalar SQL result")
  }
  answer[[1L]][[1L]]
}

write_csv_atomic <- function(x, path) {
  if (file.exists(path)) stop("Refusing to overwrite ", path)
  partial <- paste0(path, ".partial")
  if (file.exists(partial)) stop("Stale partial output: ", partial)
  fwrite(x, partial)
  if (!file.rename(partial, path)) {
    stop("Could not atomically rename ", partial, " to ", path)
  }
  invisible(path)
}

auc_rank <- function(label, score) {
  label <- as.integer(label)
  score <- as.numeric(score)
  keep <- !is.na(label) & is.finite(score)
  label <- label[keep]
  score <- score[keep]
  n1 <- sum(label == 1L)
  n0 <- sum(label == 0L)
  if (!n1 || !n0) return(NA_real_)
  ranks <- rank(score, ties.method = "average")
  value <- (sum(ranks[label == 1L]) - n1 * (n1 + 1) / 2) /
    (n1 * n0)
  min(1, max(0, value))
}

average_precision <- function(label, score) {
  d <- data.table(label = as.integer(label), score = as.numeric(score))
  d <- d[!is.na(label) & is.finite(score)]
  n_positive <- sum(d$label == 1L)
  n_negative <- sum(d$label == 0L)
  if (!n_positive || !n_negative) return(NA_real_)
  grouped <- d[, .(
    positive = sum(label == 1L), negative = sum(label == 0L)
  ), by = score]
  setorder(grouped, -score)
  grouped[, `:=`(
    cumulative_positive = cumsum(positive),
    cumulative_negative = cumsum(negative)
  )]
  grouped[, `:=`(
    recall = cumulative_positive / n_positive,
    precision = cumulative_positive /
      (cumulative_positive + cumulative_negative)
  )]
  sum(diff(c(0, grouped$recall)) * grouped$precision)
}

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

metric_bundle <- function(label, score, threshold, pair_index) {
  if (length(unique(threshold)) != 1L || !is.finite(threshold[1L])) {
    stop("Metric threshold must be one finite scalar")
  }
  threshold <- threshold[1L]
  n_positive <- sum(label == 1L)
  n_control <- sum(label == 0L)
  if (!n_positive || !n_control) stop("Both outcome classes are required")
  predicted <- score > threshold
  sensitivity <- mean(predicted[label == 1L])
  specificity <- mean(!predicted[label == 0L])
  p95 <- partial_auc(label, score, 0.95)
  p99 <- partial_auc(label, score, 0.99)
  list(
    pair_blocks = uniqueN(pair_index), records = length(label),
    controls = n_control, wbit = n_positive,
    simulated_prevalence = mean(label),
    auroc = auc_rank(label, score),
    auprc_average_precision = average_precision(label, score),
    pauc_sp95_raw = unname(p95[["raw"]]),
    pauc_sp95_normalised = unname(p95[["normalised"]]),
    pauc_sp99_raw = unname(p99[["raw"]]),
    pauc_sp99_normalised = unname(p99[["normalised"]]),
    threshold = threshold, sensitivity = sensitivity,
    specificity = specificity,
    balanced_accuracy = (sensitivity + specificity) / 2,
    false_positives_per_10000 = (1 - specificity) * 10000
  )
}

prepare_weighted_auc <- function(label, score, block_index) {
  label <- as.integer(label)
  score <- as.numeric(score)
  block_index <- as.integer(block_index)
  if (length(label) != length(score) || length(label) != length(block_index) ||
      !length(label) || any(!label %in% c(0L, 1L)) ||
      any(!is.finite(score)) || anyNA(block_index) || any(block_index < 1L)) {
    stop("Invalid weighted-AUROC preparation input")
  }
  order_index <- order(score, method = "radix")
  ordered_score <- score[order_index]
  new_group <- c(
    TRUE,
    if (length(ordered_score) > 1L) {
      ordered_score[-1L] != ordered_score[-length(ordered_score)]
    } else logical()
  )
  score_group <- cumsum(new_group)
  ordered_label <- label[order_index]
  ordered_block <- block_index[order_index]
  group_starts <- which(new_group)
  group_start_by_row <- rep.int(
    group_starts, diff(c(group_starts, length(label) + 1L))
  )
  group_class_counts <- rowsum(
    cbind(
      positive = as.numeric(ordered_label == 1L),
      negative = as.numeric(ordered_label == 0L)
    ),
    score_group, reorder = FALSE
  )
  mixed_groups <- which(
    group_class_counts[, "positive"] > 0 &
      group_class_counts[, "negative"] > 0
  )
  mixed_group_by_row <- match(score_group, mixed_groups, nomatch = 0L)
  list(
    ordered_block = ordered_block,
    positive_rows = which(ordered_label == 1L),
    negative_rows = which(ordered_label == 0L),
    group_start_by_row = group_start_by_row,
    mixed_group_by_row = mixed_group_by_row,
    mixed_groups = length(mixed_groups),
    blocks = max(block_index)
  )
}

weighted_auc_prepared <- function(prepared, block_weights) {
  block_weights <- as.numeric(block_weights)
  if (length(block_weights) != prepared$blocks ||
      any(!is.finite(block_weights)) || any(block_weights < 0)) {
    stop("Invalid pair-block multiplicities")
  }
  row_weights <- block_weights[prepared$ordered_block]
  negative_weights <- row_weights
  negative_weights[prepared$positive_rows] <- 0
  negative_before <- cumsum(negative_weights) - negative_weights
  positive_weights <- row_weights[prepared$positive_rows]
  total_positive <- sum(positive_weights)
  total_negative <- sum(row_weights[prepared$negative_rows])
  if (total_positive <= 0 || total_negative <= 0) return(NA_real_)
  numerator <- sum(
    positive_weights * negative_before[prepared$positive_rows]
  )
  if (prepared$mixed_groups > 0L) {
    positive_mixed_rows <- prepared$positive_rows[
      prepared$mixed_group_by_row[prepared$positive_rows] > 0L
    ]
    negative_mixed_rows <- prepared$negative_rows[
      prepared$mixed_group_by_row[prepared$negative_rows] > 0L
    ]
    weighted_bins <- function(group, weight, groups) {
      summed <- rowsum(weight, group, reorder = FALSE, na.rm = FALSE)
      out <- numeric(groups)
      out[as.integer(rownames(summed))] <- summed[, 1L]
      out
    }
    positive_by_mixed_group <- weighted_bins(
      prepared$mixed_group_by_row[positive_mixed_rows],
      row_weights[positive_mixed_rows], prepared$mixed_groups
    )
    negative_by_mixed_group <- weighted_bins(
      prepared$mixed_group_by_row[negative_mixed_rows],
      row_weights[negative_mixed_rows], prepared$mixed_groups
    )
    within_group_strict <- sum(
      row_weights[positive_mixed_rows] *
        (negative_before[positive_mixed_rows] -
           negative_before[
             prepared$group_start_by_row[positive_mixed_rows]
           ])
    )
    numerator <- numerator - within_group_strict +
      0.5 * sum(positive_by_mixed_group * negative_by_mixed_group)
  }
  value <- numerator / (total_positive * total_negative)
  min(1, max(0, value))
}
bootstrap_stratum_weighted <- function(d, score_specs, replicates,
                                       site, panel, log_file = NULL) {
  score_columns <- as.character(score_specs$alias)
  block_count <- max(d$pair_index)
  if (block_count < 1L || any(tabulate(d$pair_index, nbins = block_count) != 4L)) {
    stop(site, "-", panel, " does not contain four-row bootstrap blocks")
  }
  prepared <- lapply(score_columns, function(column) {
    prepare_weighted_auc(d$label, d[[column]], d$pair_index)
  })
  names(prepared) <- score_columns
  bootstrap_auc <- matrix(
    NA_real_, nrow = replicates, ncol = nrow(score_specs),
    dimnames = list(NULL, score_columns)
  )
  for (replicate_id in seq_len(replicates)) {
    weights <- tabulate(
      sample.int(block_count, size = block_count, replace = TRUE),
      nbins = block_count
    )
    for (score_i in seq_along(score_columns)) {
      bootstrap_auc[replicate_id, score_i] <- weighted_auc_prepared(
        prepared[[score_columns[score_i]]], weights
      )
    }
    if (!is.null(log_file) && replicate_id %% 100L == 0L) {
      log_line("Bootstrap ", site, "-", panel, ": ", replicate_id,
               "/", replicates, log_file = log_file)
    }
  }
  output <- rbindlist(lapply(seq_len(nrow(score_specs)), function(i) {
    data.table(
      replicate = seq_len(replicates), site = site, panel = panel,
      detector = score_specs$detector[i],
      configuration = score_specs$configuration[i],
      auroc = bootstrap_auc[, i]
    )
  }))
  if (any(!is.finite(output$auroc))) {
    stop(site, "-", panel, " bootstrap produced a non-finite AUROC")
  }
  output
}
percentile_ci <- function(x) {
  as.numeric(quantile(x, c(0.025, 0.975), names = FALSE,
                      type = 6, na.rm = FALSE))
}

run_evaluation <- function() {
  cfg <- load_config()
  root <- analysis_root()
  prediction_dir <- file.path(root, "outputs", "predictions")
  evaluation_dir <- file.path(root, "outputs", "evaluation")
  log_dir <- file.path(root, "logs")
  ensure_dirs(evaluation_dir, log_dir)

  log_file <- file.path(log_dir, "06_evaluate.log")
  marker_file <- file.path(log_dir, "06_evaluate.incomplete")
  work_db <- file.path(evaluation_dir, "06_evaluate_work.duckdb.partial")
  metrics_file <- file.path(evaluation_dir, "test_metrics.csv")
  bootstrap_all_stratum_file <- file.path(
    evaluation_dir, "bootstrap_auroc_site_panel.csv"
  )
  bootstrap_all_macro_file <- file.path(
    evaluation_dir, "bootstrap_auroc_macro.csv"
  )
  macro_metrics_file <- file.path(
    evaluation_dir, "macro_auroc.csv"
  )
  alignment_file <- file.path(
    evaluation_dir, "prediction_alignment_audit.csv"
  )
  threshold_audit_file <- file.path(
    evaluation_dir, "threshold_validation_audit.csv"
  )
  input_manifest_file <- file.path(
    evaluation_dir, "prediction_input_manifest.csv"
  )
  output_files <- c(
    metrics_file, bootstrap_all_stratum_file,
    bootstrap_all_macro_file, macro_metrics_file, alignment_file,
    threshold_audit_file, input_manifest_file
  )
  protected <- c(
    log_file, marker_file, work_db, output_files, paste0(output_files, ".partial")
  )
  existing <- protected[file.exists(protected)]
  if (length(existing)) {
    stop("Evaluation run is not clean; refusing to mix/overwrite outputs: ",
         paste(existing, collapse = "; "))
  }

  prediction_files <- sort(list.files(
    prediction_dir, pattern = "_predictions[.]parquet$", recursive = TRUE,
    full.names = TRUE, ignore.case = FALSE
  ))
  if (!length(prediction_files)) {
    stop("No prediction Parquets found recursively in ", prediction_dir)
  }
  prediction_files <- normalizePath(
    prediction_files, winslash = "/", mustWork = TRUE
  )
  if (anyDuplicated(prediction_files)) stop("Duplicate prediction file paths")
  input_manifest <- data.table(
    path = prediction_files,
    bytes = as.numeric(file.info(prediction_files)$size),
    modified_utc = format(
      file.info(prediction_files)$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"
    )
  )

  target_specificity <- as.numeric(cfg$operating_threshold$target_specificity)
  bootstrap_replicates <- as.integer(cfg$bootstrap_replicates)
  if (length(target_specificity) != 1L ||
      abs(target_specificity - 0.99) > .Machine$double.eps^0.5) {
    stop("Locked evaluation requires validation specificity 0.99")
  }
  if (bootstrap_replicates != 2000L) {
    stop("Locked evaluation requires exactly 2000 bootstrap replicates")
  }
  if (!file.create(marker_file)) stop("Could not create evaluation marker")

  con <- dbConnect(duckdb(), dbdir = work_db, read_only = FALSE)
  on.exit({
    try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    if (file.exists(work_db)) try(unlink(work_db), silent = TRUE)
  }, add = TRUE)
  path_sql <- paste(sql_string(prediction_files), collapse = ",")
  parquet_expr <- paste0(
    "read_parquet([", path_sql, "], union_by_name=true)"
  )
  schema <- as.character(dbGetQuery(
    con, paste0("DESCRIBE SELECT * FROM ", parquet_expr)
  )$column_name)
  absent <- setdiff(required_prediction_columns, schema)
  if (length(absent)) {
    stop("Prediction union lacks canonical columns: ",
         paste(absent, collapse = ", "))
  }

  dbExecute(con, paste0(
    "CREATE VIEW predictions AS SELECT ",
    "CAST(detector AS VARCHAR) detector,",
    "CAST(\"configuration\" AS VARCHAR) AS \"configuration\",",
    "CAST(site AS VARCHAR) site,CAST(panel AS VARCHAR) panel,",
    "CAST(split AS VARCHAR) split,CAST(pair_id AS VARCHAR) pair_id,",
    "CAST(record_id AS VARCHAR) record_id,",
    "CAST(recipient_event_id AS VARCHAR) recipient_event_id,",
    "CAST(donor_event_id AS VARCHAR) donor_event_id,",
    "CAST(\"label\" AS INTEGER) AS \"label\",CAST(patient_key AS VARCHAR) patient_key,",
    "CAST(collection_date AS VARCHAR) collection_date,",
    "CAST(coarse_location AS VARCHAR) coarse_location,",
    "CAST(age AS DOUBLE) age,CAST(sex AS VARCHAR) sex,",
    "CAST(department AS VARCHAR) department,",
    "CAST(score AS DOUBLE) score,CAST(threshold AS DOUBLE) threshold ",
    "FROM ", parquet_expr
  ))

  null_or_invalid <- scalar_query(con, paste0(
    "SELECT count(*) FROM predictions WHERE ",
    paste(paste0(
      c(
        "detector", "\"configuration\"",
        ifelse(
          canonical_columns[canonical_columns != "age"] == "label",
          "\"label\"", canonical_columns[canonical_columns != "age"]
        )
      ),
      " IS NULL"
    ), collapse = " OR "),
    " OR trim(detector)='' OR trim(\"configuration\")='' OR trim(site)='' ",
    "OR trim(panel)='' OR trim(split)='' OR trim(pair_id)='' ",
    "OR trim(record_id)='' OR trim(recipient_event_id)='' ",
    "OR trim(donor_event_id)='' OR trim(patient_key)='' ",
    "OR \"label\" NOT IN (0,1) OR \"label\" IS NULL ",
    "OR NOT coalesce(isfinite(age),false) ",
    "OR NOT coalesce(isfinite(score),false) ",
    "OR NOT coalesce(isfinite(threshold),false)"
  ))
  if (null_or_invalid != 0) {
    stop(null_or_invalid, " predictions contain null/invalid canonical values")
  }
  range_errors <- scalar_query(con, paste0(
    "SELECT count(*) FROM predictions WHERE ",
    "(detector='fnn' AND (score<0 OR score>1 OR threshold<0 OR threshold>1)) ",
    "OR (detector='rule' AND (score<0 OR threshold<0))"
  ))
  if (range_errors != 0) stop("Prediction score/threshold range violation")

  labels <- as.data.table(dbGetQuery(con, paste0(
    "SELECT DISTINCT detector,\"configuration\",site,panel,split FROM predictions"
  )))
  expected_grid <- CJ(
    detector = required_detectors,
    configuration = required_configurations,
    site = names(cfg$sites), panel = names(cfg$panels),
    split = required_splits, unique = TRUE
  )
  setcolorder(labels, names(expected_grid))
  if (nrow(fsetdiff(labels, expected_grid)) ||
      nrow(fsetdiff(expected_grid, labels))) {
    stop("Prediction grid must contain exact detector/configuration labels, ",
         "six strata, and validation plus test")
  }
  duplicates <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,panel,split,detector,\"configuration\",",
    "record_id,count(*) n FROM predictions GROUP BY ALL HAVING n<>1)"
  ))
  if (duplicates != 0) stop("Duplicate detector-configuration-record predictions")
  threshold_versions <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,panel,detector,\"configuration\",",
    "count(DISTINCT threshold) n FROM predictions GROUP BY ALL HAVING n<>1)"
  ))
  if (threshold_versions != 0) {
    stop("A detector/configuration threshold differs across validation/test")
  }

  expected_versions <- length(required_detectors) *
    length(required_configurations)
  identity_errors <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,panel,split,record_id,count(*) versions,",
    "count(DISTINCT \"label\") labels,count(DISTINCT pair_id) pairs,",
    "count(DISTINCT recipient_event_id) recipients,",
    "count(DISTINCT donor_event_id) donors,count(DISTINCT patient_key) patients,",
    "count(DISTINCT collection_date) dates,",
    "count(DISTINCT coarse_location) locations,count(DISTINCT age) ages,",
    "count(DISTINCT sex) sexes,count(DISTINCT department) departments ",
    "FROM predictions GROUP BY site,panel,split,record_id ",
    "HAVING versions<>", expected_versions,
    " OR labels<>1 OR pairs<>1 OR recipients<>1 OR donors<>1 OR patients<>1 ",
    "OR dates<>1 OR locations<>1 OR ages<>1 OR sexes<>1 OR departments<>1)"
  ))
  if (identity_errors != 0) {
    stop(identity_errors,
         " records are not identically aligned across models")
  }

  dbExecute(con, paste0(
    "CREATE VIEW canonical_records AS SELECT site,panel,split,pair_id,record_id,",
    "recipient_event_id,donor_event_id,\"label\",patient_key,collection_date,",
    "coarse_location FROM predictions WHERE detector='rule' ",
    "AND \"configuration\"='conventional'"
  ))
  malformed_pairs <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,panel,split,pair_id,count(*) records,",
    "sum(\"label\"=0) controls,sum(\"label\"=1) wbit,",
    "count(DISTINCT recipient_event_id) recipients,",
    "count(DISTINCT patient_key) patients,",
    "count(DISTINCT collection_date) dates,",
    "count(DISTINCT coarse_location) locations FROM canonical_records ",
    "GROUP BY ALL HAVING records<>4 OR controls<>2 OR wbit<>2 ",
    "OR recipients<>2 OR patients<>2 OR dates<>1 OR locations<>1)"
  ))
  if (malformed_pairs != 0) stop("Malformed reciprocal pair blocks")
  malformed_recipients <- scalar_query(con, paste0(
    "SELECT count(*) FROM (SELECT site,panel,split,pair_id,recipient_event_id,",
    "count(*) records,sum(\"label\"=0) controls,sum(\"label\"=1) wbit ",
    "FROM canonical_records GROUP BY ALL ",
    "HAVING records<>2 OR controls<>1 OR wbit<>1)"
  ))
  if (malformed_recipients != 0) {
    stop("A recipient lacks one control and one reciprocal WBIT record")
  }
  donor_errors <- scalar_query(con, paste0(
    "SELECT count(*) FROM canonical_records c WHERE ",
    "(\"label\"=0 AND donor_event_id<>recipient_event_id) OR ",
    "(\"label\"=1 AND donor_event_id=recipient_event_id) OR ",
    "(\"label\"=1 AND NOT EXISTS (SELECT 1 FROM canonical_records r WHERE ",
    "r.site=c.site AND r.panel=c.panel AND r.split=c.split ",
    "AND r.pair_id=c.pair_id AND r.recipient_event_id=c.donor_event_id))"
  ))
  if (donor_errors != 0) stop("Control/WBIT donor-map contract violation")

  alignment_audit <- as.data.table(dbGetQuery(con, paste0(
    "SELECT site,panel,split,count(DISTINCT pair_id) pair_blocks,",
    "count(*) records,sum(\"label\"=0) controls,sum(\"label\"=1) wbit,",
    "count(DISTINCT recipient_event_id) recipient_events,avg(\"label\") exact_class_fraction ",
    "FROM canonical_records GROUP BY ALL ORDER BY site,panel,split"
  )))
  if (any(abs(alignment_audit$exact_class_fraction - 0.5) >
          .Machine$double.eps^0.5)) {
    stop("A prediction stratum does not have exact 50% WBIT prevalence")
  }

  probability_sql <- format(target_specificity, digits = 17,
                            scientific = FALSE, trim = TRUE)
  threshold_audit <- as.data.table(dbGetQuery(con, paste0(
    "WITH vc AS (SELECT site,panel,detector,\"configuration\",record_id,score ",
    "FROM predictions WHERE split='validation' AND \"label\"=0),",
    "ranked AS (SELECT *,row_number() OVER (PARTITION BY site,panel,detector,",
    "\"configuration\" ORDER BY score,record_id) rn,count(*) OVER (PARTITION BY ",
    "site,panel,detector,\"configuration\") n FROM vc),",
    "selected AS (SELECT site,panel,detector,\"configuration\",max(n) n,",
    "max(score) FILTER (WHERE rn=greatest(1,CAST(ceil(", probability_sql,
    "*n) AS BIGINT))) expected_threshold FROM ranked GROUP BY ALL),",
    "actual AS (SELECT site,panel,detector,\"configuration\",min(threshold) threshold,",
    "count(*) FILTER (WHERE split='validation' AND \"label\"=0) validation_controls,",
    "avg(CASE WHEN split='validation' AND \"label\"=0 THEN ",
    "CAST(score<=threshold AS INTEGER) END) ",
    "validation_specificity,sum(CASE WHEN split='validation' AND \"label\"=0 ",
    "AND score>threshold THEN 1 ELSE 0 END) validation_false_positives ",
    "FROM predictions GROUP BY ALL) SELECT a.*,s.expected_threshold,",
    "greatest(1,CAST(ceil(", probability_sql,
    "*a.validation_controls) AS BIGINT)) validation_order_index ",
    "FROM actual a JOIN selected s USING(site,panel,detector,\"configuration\") ",
    "ORDER BY site,panel,detector,\"configuration\""
  )))
  expected_threshold_rows <- length(cfg$sites) * length(cfg$panels) *
    length(required_detectors) * length(required_configurations)
  if (nrow(threshold_audit) != expected_threshold_rows ||
      any(threshold_audit$validation_controls < 1L) ||
      any(!is.finite(threshold_audit$expected_threshold))) {
    stop("Incomplete validation threshold audit")
  }
  threshold_tolerance <- 64 * .Machine$double.eps * pmax(
    1, abs(threshold_audit$expected_threshold)
  )
  threshold_audit[, `:=`(
    target_specificity = target_specificity,
    threshold_matches_validation =
      abs(threshold - expected_threshold) <= threshold_tolerance,
    specificity_target_met =
      validation_specificity + .Machine$double.eps^0.5 >= target_specificity
  )]
  if (any(!threshold_audit$threshold_matches_validation) ||
      any(!threshold_audit$specificity_target_met)) {
    stop("A threshold was not reproducible from validation controls")
  }
  log_line("Validated recursive prediction grid, identity, donor map, and ",
           "validation-locked thresholds", log_file = log_file)

  score_specs <- CJ(
    detector = required_detectors,
    configuration = required_configurations,
    unique = TRUE
  )
  score_specs[, alias := paste(detector, configuration, sep = "__")]
  score_cases <- paste(vapply(seq_len(nrow(score_specs)), function(i) {
    paste0(
      "max(CASE WHEN detector=", sql_string(score_specs$detector[i]),
      " AND \"configuration\"=", sql_string(score_specs$configuration[i]),
      " THEN score END) AS ",
      as.character(dbQuoteIdentifier(con, score_specs$alias[i]))
    )
  }, character(1)), collapse = ",")

  metrics_rows <- list()
  bootstrap_rows <- list()
  row_counter <- 0L
  bootstrap_counter <- 0L
  set.seed(as.integer(cfg$seeds$bootstrap))
  jobs <- CJ(site = names(cfg$sites), panel = names(cfg$panels), unique = TRUE)
  setorder(jobs, site, panel)
  for (job_i in seq_len(nrow(jobs))) {
    site_value <- jobs$site[job_i]
    panel_value <- jobs$panel[job_i]
    d <- as.data.table(dbGetQuery(con, paste0(
      "SELECT pair_id,record_id,\"label\",", score_cases,
      " FROM predictions WHERE site=", sql_string(site_value),
      " AND panel=", sql_string(panel_value), " AND split='test' ",
      "GROUP BY pair_id,record_id,\"label\" ORDER BY pair_id,record_id"
    )))
    if (!nrow(d) || anyNA(d)) {
      stop(site_value, "-", panel_value,
           " test scores could not be pivoted without missing values")
    }
    d[, label := as.integer(label)]
    d[, pair_index := cumsum(c(
      TRUE, if (.N > 1L) pair_id[-1L] != pair_id[-.N] else logical()
    ))]
    if (any(tabulate(d$pair_index, nbins = max(d$pair_index)) != 4L)) {
      stop(site_value, "-", panel_value, " pivot changed pair membership")
    }

    for (spec_i in seq_len(nrow(score_specs))) {
      detector_value <- score_specs$detector[spec_i]
      configuration_value <- score_specs$configuration[spec_i]
      alias <- score_specs$alias[spec_i]
      locked_threshold <- threshold_audit[
        site == site_value & panel == panel_value &
          detector == detector_value & configuration == configuration_value,
        threshold
      ]
      if (length(locked_threshold) != 1L) stop("Threshold lookup failed")
      metric <- as.data.table(metric_bundle(
        d$label, d[[alias]], locked_threshold, d$pair_index
      ))
      metric[, `:=`(
        site = site_value, panel = panel_value,
        detector = detector_value, configuration = configuration_value
      )]
      setcolorder(metric, c(
        "site", "panel", "detector", "configuration",
        setdiff(names(metric), c("site", "panel", "detector", "configuration"))
      ))
      row_counter <- row_counter + 1L
      metrics_rows[[row_counter]] <- metric
    }

    bootstrap_counter <- bootstrap_counter + 1L
    bootstrap_rows[[bootstrap_counter]] <- bootstrap_stratum_weighted(
      d, score_specs, bootstrap_replicates,
      site_value, panel_value, log_file
    )
    rm(d)
    gc(verbose = FALSE)
  }

  metrics <- rbindlist(metrics_rows, use.names = TRUE)
  bootstrap_all <- rbindlist(bootstrap_rows, use.names = TRUE)
  bootstrap_all[, configuration_order := match(
    configuration, required_configurations
  )]
  setorder(bootstrap_all, replicate, detector, configuration_order, site, panel)
  bootstrap_all[, configuration_order := NULL]

  stratum_auroc_ci <- bootstrap_all[, {
    ci <- percentile_ci(auroc)
    .(
      auroc_bootstrap_mean = mean(auroc),
      auroc_ci_lower_95 = ci[1L],
      auroc_ci_upper_95 = ci[2L]
    )
  }, by = .(site, panel, detector, configuration)]
  metrics <- merge(
    metrics, stratum_auroc_ci,
    by = c("site", "panel", "detector", "configuration"),
    all.x = TRUE, sort = FALSE
  )
  if (nrow(metrics) != 24L ||
      any(!is.finite(metrics$auroc_ci_lower_95)) ||
      any(!is.finite(metrics$auroc_ci_upper_95))) {
    stop("Site-panel AUROC intervals are incomplete")
  }
  metrics[, configuration_order := match(configuration,
                                          required_configurations)]
  setorder(metrics, detector, site, panel, configuration_order)
  metrics[, configuration_order := NULL]

  bootstrap_macro_all <- bootstrap_all[, .(
    strata = .N, auroc = mean(auroc)
  ), by = .(replicate, detector, configuration)]
  if (any(bootstrap_macro_all$strata != 6L)) {
    stop("Macro bootstrap must equally weight exactly six strata")
  }
  macro_point_all <- metrics[, .(
    strata = .N, auroc = mean(auroc)
  ), by = .(detector, configuration)]
  if (any(macro_point_all$strata != 6L)) {
    stop("Macro point estimates must contain six strata")
  }
  macro_ci_all <- bootstrap_macro_all[, {
    ci <- percentile_ci(auroc)
    .(
      auroc_bootstrap_mean = mean(auroc),
      auroc_ci_lower_95 = ci[1L],
      auroc_ci_upper_95 = ci[2L]
    )
  }, by = .(detector, configuration)]
  macro_metrics <- merge(
    macro_point_all, macro_ci_all,
    by = c("detector", "configuration"), all = FALSE
  )
  macro_metrics[, `:=`(
    estimand = "equally weighted six-stratum macro AUROC",
    bootstrap_unit = "within-stratum non-overlapping two-patient pair_id",
    bootstrap_replicates = bootstrap_replicates,
    configuration_order = match(configuration, required_configurations)
  )]
  setorder(macro_metrics, detector, configuration_order)
  macro_metrics[, configuration_order := NULL]

  threshold_audit[, configuration_order := match(
    configuration, required_configurations
  )]
  setorder(threshold_audit, detector, site, panel, configuration_order)
  threshold_audit[, configuration_order := NULL]
  write_csv_atomic(metrics, metrics_file)
  write_csv_atomic(bootstrap_all, bootstrap_all_stratum_file)
  write_csv_atomic(bootstrap_macro_all, bootstrap_all_macro_file)
  write_csv_atomic(macro_metrics, macro_metrics_file)
  write_csv_atomic(alignment_audit, alignment_file)
  write_csv_atomic(threshold_audit, threshold_audit_file)
  write_csv_atomic(input_manifest, input_manifest_file)
  log_line("Evaluation complete: AUROC intervals of every detector and ",
           "configuration use 2000 common pair-block draws",
           log_file = log_file)
  if (unlink(marker_file) != 0L) {
    stop("Evaluation completed, but marker removal failed: ", marker_file)
  }
  invisible(TRUE)
}

run_evaluation_synthetic_smoke <- function() {
  pair_index <- rep(1:3, each = 4L)
  label <- rep(c(0L, 1L, 0L, 1L), 3L)
  score <- c(
    0.1, 0.8, 0.4, 0.8,
    0.2, 0.2, 0.7, 0.9,
    0.3, 0.6, 0.6, 1.0
  )
  block_weights <- c(2L, 0L, 1L)
  prepared <- prepare_weighted_auc(label, score, pair_index)
  weighted <- weighted_auc_prepared(prepared, block_weights)
  expanded_rows <- rep(
    seq_along(label), times = block_weights[pair_index]
  )
  expanded <- auc_rank(label[expanded_rows], score[expanded_rows])
  smoke_specs <- CJ(
    detector = required_detectors,
    configuration = required_configurations,
    unique = TRUE
  )
  smoke_specs[, alias := paste(detector, configuration, sep = "__")]
  smoke_data <- data.table(label = label, pair_index = pair_index)
  for (score_i in seq_len(nrow(smoke_specs))) {
    smoke_data[[smoke_specs$alias[score_i]]] <-
      score + score_i / 1000
  }
  set.seed(20260901)
  all_configuration_bootstrap <- bootstrap_stratum_weighted(
    smoke_data, smoke_specs, replicates = 5L,
    site = "Synthetic", panel = "CBC"
  )
  stopifnot(
    isTRUE(all.equal(weighted, expanded, tolerance = 1e-14)),
    isTRUE(all.equal(
      weighted_auc_prepared(prepared, rep(1, 3)),
      auc_rank(label, score), tolerance = 1e-14
    )),
    is.finite(average_precision(label, score)),
    all(is.finite(partial_auc(label, score, 0.95))),
    all(names(configuration_prefixes <- setNames(
      vector("list", 2L), required_configurations
    )) == required_configurations),
    nrow(all_configuration_bootstrap) == 5L * 2L * 2L,
    uniqueN(all_configuration_bootstrap$replicate) == 5L,
    setequal(all_configuration_bootstrap$detector, required_detectors),
    setequal(all_configuration_bootstrap$configuration,
             required_configurations),
    all(is.finite(all_configuration_bootstrap$auroc))
  )
  cat("06_evaluate.R synthetic smoke: PASS\n")
  invisible(TRUE)
}

if ("--synthetic-smoke" %in% commandArgs(trailingOnly = TRUE)) {
  run_evaluation_synthetic_smoke()
} else {
  run_evaluation()
}
