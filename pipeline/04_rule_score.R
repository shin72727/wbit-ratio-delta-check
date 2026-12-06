# Rule-based detector: robust z scores of the delta features, maximum absolute
# score per record, and a validation-control threshold, for the conventional
# and ratio-augmented input configurations.
#
# Input: exactly one derived/modeling/*_paired.parquet per site-panel.  The
# producer contract is a four-record reciprocal WBIT pair block with canonical
# configuration feature prefixes.  Output predictions contain validation and
# test rows so the evaluator can independently reproduce the validation-control
# threshold.  No test outcome contributes to fitting or calibration.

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

required_splits <- c("train", "validation", "test")
required_configurations <- c("conventional", "ratio_augmented")
configuration_prefixes <- list(
  conventional = "conv__",
  ratio_augmented = c("conv__", "ratio_conv__")
)
core_columns <- c(
  "site", "panel", "split", "pair_id", "record_id",
  "recipient_event_id", "donor_event_id", "label", "patient_key",
  "collection_date", "coarse_location", "age", "sex", "department"
)
prediction_columns <- core_columns

features_for_configuration <- function(all_columns, configuration) {
  if (!configuration %chin% required_configurations) {
    stop("Unknown configuration: ", configuration)
  }
  unique(unlist(lapply(configuration_prefixes[[configuration]], function(prefix) {
    grep(paste0("^", prefix), all_columns, value = TRUE)
  }), use.names = FALSE))
}

assert_feature_contract <- function(all_columns, site, panel, cfg) {
  expected_analytes <- length(unlist(cfg$panels[[panel]]$analytes,
                                     use.names = FALSE))
  expected_ratios <- as.integer(cfg$selected_ratio_counts[[panel]])
  observed <- c(
    conv = length(grep("^conv__", all_columns)),
    ratio_conv = length(grep("^ratio_conv__", all_columns))
  )
  expected <- c(
    conv = expected_analytes, ratio_conv = expected_ratios
  )
  if (!identical(unname(observed), unname(expected))) {
    stop(site, "-", panel, " feature-prefix counts are ",
         paste(names(observed), observed, sep = "=", collapse = ", "),
         "; expected ",
         paste(names(expected), expected, sep = "=", collapse = ", "))
  }
  invisible(TRUE)
}

assert_complete_pairing <- function(d, source_name) {
  required_nonmissing <- c(
    "site", "panel", "split", "pair_id", "record_id",
    "recipient_event_id", "donor_event_id", "label", "patient_key",
    "collection_date", "coarse_location"
  )
  missing_values <- vapply(required_nonmissing, function(column) {
    anyNA(d[[column]]) || any(trimws(as.character(d[[column]])) == "")
  }, logical(1))
  if (any(missing_values)) {
    stop(source_name, " has missing canonical fields: ",
         paste(names(missing_values)[missing_values], collapse = ", "))
  }

  d[, `:=`(
    split = as.character(split),
    label = as.integer(label),
    recipient_event_id = as.character(recipient_event_id),
    donor_event_id = as.character(donor_event_id)
  )]
  if (!all(d$label %in% c(0L, 1L))) {
    stop(source_name, " has labels outside {0,1}")
  }
  if (!identical(sort(unique(d$split)), sort(required_splits))) {
    stop(source_name, " must contain train, validation, and test")
  }
  duplicate_ids <- d[, .N, by = .(site, panel, split, record_id)][N != 1L]
  if (nrow(duplicate_ids)) {
    stop(source_name, " has duplicate record_id keys")
  }
  if (d[label == 0L & donor_event_id != recipient_event_id, .N]) {
    stop(source_name, " has a control whose donor is not its recipient")
  }
  if (d[label == 1L & donor_event_id == recipient_event_id, .N]) {
    stop(source_name, " has a simulated WBIT self-donor")
  }

  block_audit <- d[, .(
    records = .N,
    controls = sum(label == 0L),
    wbit = sum(label == 1L),
    recipients = uniqueN(recipient_event_id),
    patients = uniqueN(patient_key),
    dates = uniqueN(collection_date),
    locations = uniqueN(coarse_location)
  ), by = .(site, panel, split, pair_id)]
  bad_blocks <- block_audit[
    records != 4L | controls != 2L | wbit != 2L |
      recipients != 2L | patients != 2L | dates != 1L | locations != 1L
  ]
  if (nrow(bad_blocks)) {
    stop(source_name, " has ", nrow(bad_blocks),
         " malformed reciprocal four-record pair blocks")
  }

  recipient_audit <- d[, .(
    records = .N,
    controls = sum(label == 0L),
    wbit = sum(label == 1L),
    labels = uniqueN(label)
  ), by = .(site, panel, split, pair_id, recipient_event_id)]
  if (recipient_audit[
    records != 2L | controls != 1L | wbit != 1L | labels != 2L, .N
  ]) {
    stop(source_name,
         " has a recipient without one authentic and one simulated record")
  }

  pair_recipients <- unique(d[, .(
    site, panel, split, pair_id,
    donor_event_id = recipient_event_id
  )])
  positive_donors <- unique(d[label == 1L, .(
    site, panel, split, pair_id, donor_event_id
  )])
  orphan_positive_donors <- positive_donors[
    !pair_recipients,
    on = .(site, panel, split, pair_id, donor_event_id)
  ]
  if (nrow(orphan_positive_donors)) {
    stop(source_name, " has a WBIT donor outside its reciprocal pair")
  }

  split_audit <- d[, .(records = .N, prevalence = mean(label)),
                   by = .(site, panel, split)]
  tolerance <- .Machine$double.eps^0.5
  if (any(split_audit$records %% 4L != 0L) ||
      any(abs(split_audit$prevalence - 0.5) > tolerance)) {
    stop(source_name, " does not have exact 50% WBIT prevalence per split")
  }
  invisible(TRUE)
}

fit_robust_rule <- function(d, feature_columns, site, panel, configuration) {
  train_controls <- d$split == "train" & d$label == 0L
  if (!any(train_controls)) {
    stop(site, "-", panel, "-", configuration,
         " has no authentic training controls")
  }
  X <- as.matrix(d[, ..feature_columns])
  storage.mode(X) <- "double"
  nonfinite <- !is.finite(X)
  if (any(nonfinite)) {
    bad <- colSums(nonfinite)
    bad <- bad[bad > 0L]
    stop(site, "-", panel, "-", configuration,
         " has non-finite values; imputation was not prespecified: ",
         paste(names(bad), bad, sep = "=", collapse = ", "))
  }

  X0 <- X[train_controls, , drop = FALSE]
  centres <- apply(X0, 2L, median)
  raw_mad <- vapply(seq_len(ncol(X0)), function(j) {
    median(abs(X0[, j] - centres[j]))
  }, numeric(1))
  mad_scale <- 1.4826 * raw_mad
  iqr_scale <- apply(X0, 2L, IQR, type = 7) / 1.349
  use_iqr <- !is.finite(mad_scale) | mad_scale <= 0
  scales <- mad_scale
  scales[use_iqr] <- iqr_scale[use_iqr]
  methods <- ifelse(use_iqr, "IQR/1.349 fallback", "1.4826*MAD")
  bad_scale <- !is.finite(scales) | scales <= 0
  if (any(bad_scale)) {
    stop(site, "-", panel, "-", configuration,
         " has zero/non-finite robust scale: ",
         paste(feature_columns[bad_scale], collapse = ", "))
  }

  Z <- sweep(sweep(X, 2L, centres, "-"), 2L, scales, "/")
  scores <- apply(abs(Z), 1L, max)
  if (any(!is.finite(scores)) || any(scores < 0)) {
    stop(site, "-", panel, "-", configuration,
         " produced invalid rule scores")
  }
  scaler <- data.table(
    site = site, panel = panel, detector = "rule",
    configuration = configuration, feature = feature_columns,
    centre = unname(centres), scale = unname(scales),
    scale_method = unname(methods), training_controls = sum(train_controls)
  )
  list(score = scores, scaler = scaler)
}

select_validation_threshold <- function(scores, split, label,
                                        target_specificity) {
  keep <- split == "validation" & label == 0L
  control_scores <- scores[keep]
  if (!length(control_scores) || any(!is.finite(control_scores))) {
    stop("Validation-control scores are absent or non-finite")
  }
  ordered <- sort(control_scores, method = "radix")
  order_index <- max(1L, ceiling(target_specificity * length(ordered)))
  threshold <- ordered[order_index]
  specificity <- mean(control_scores <= threshold)
  tolerance <- .Machine$double.eps^0.5
  if (!is.finite(threshold) ||
      specificity + tolerance < target_specificity) {
    stop("Validation threshold failed the locked specificity target")
  }
  list(
    threshold = unname(threshold), order_index = order_index,
    validation_controls = length(control_scores),
    empirical_specificity = specificity,
    validation_false_positives = sum(control_scores > threshold)
  )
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

write_parquet_atomic <- function(con, x, path) {
  if (file.exists(path)) stop("Refusing to overwrite ", path)
  partial <- paste0(path, ".partial")
  if (file.exists(partial)) stop("Stale partial output: ", partial)
  table_name <- paste0(
    "rule_write_", Sys.getpid(), "_",
    gsub("[^0-9]", "", format(Sys.time(), "%OS6"))
  )
  dbWriteTable(con, table_name, as.data.frame(x), overwrite = FALSE)
  on.exit(try(dbRemoveTable(con, table_name), silent = TRUE), add = TRUE)
  dbExecute(con, paste0(
    "COPY ", as.character(dbQuoteIdentifier(con, table_name)),
    " TO ", sql_string(normalizePath(partial, winslash = "/",
                                      mustWork = FALSE)),
    " (FORMAT PARQUET, COMPRESSION ZSTD)"
  ))
  dbRemoveTable(con, table_name)
  if (!file.rename(partial, path)) {
    stop("Could not atomically rename ", partial, " to ", path)
  }
  invisible(path)
}

run_rule_scoring <- function() {
  cfg <- load_config()
  root <- analysis_root()
  modeling_dir <- file.path(root, "derived", "modeling")
  prediction_dir <- file.path(root, "outputs", "predictions", "rule")
  rule_model_dir <- file.path(root, "models", "rule")
  manifest_dir <- file.path(root, "outputs", "manifests")
  log_dir <- file.path(root, "logs")
  ensure_dirs(prediction_dir, rule_model_dir, manifest_dir, log_dir)

  log_file <- file.path(log_dir, "04_rule_score.log")
  marker_file <- file.path(log_dir, "04_rule_score.incomplete")
  scaler_file <- file.path(rule_model_dir, "rule_feature_scalers.csv")
  threshold_file <- file.path(rule_model_dir,
                              "rule_validation_thresholds.csv")
  prediction_manifest_file <- file.path(
    manifest_dir, "rule_prediction_files.csv"
  )
  jobs <- CJ(site = names(cfg$sites), panel = names(cfg$panels), unique = TRUE)
  jobs[, tag := paste(site, panel, sep = "_")]
  jobs[, input_path := file.path(modeling_dir, paste0(tag, "_paired.parquet"))]
  expected_prediction_paths <- unlist(lapply(seq_len(nrow(jobs)), function(i) {
    file.path(prediction_dir, paste0(
      jobs$site[i], "_", jobs$panel[i], "_",
      required_configurations, "_predictions.parquet"
    ))
  }), use.names = FALSE)
  protected_outputs <- c(
    log_file, marker_file, scaler_file, threshold_file,
    prediction_manifest_file, expected_prediction_paths,
    paste0(c(scaler_file, threshold_file, prediction_manifest_file,
             expected_prediction_paths), ".partial")
  )
  existing <- protected_outputs[file.exists(protected_outputs)]
  if (length(existing)) {
    stop("Rule run is not clean; refusing to mix/overwrite outputs: ",
         paste(existing, collapse = "; "))
  }
  missing_inputs <- jobs$input_path[!file.exists(jobs$input_path)]
  if (length(missing_inputs)) {
    stop("Missing canonical paired inputs: ",
         paste(missing_inputs, collapse = "; "))
  }
  discovered <- sort(Sys.glob(file.path(modeling_dir, "*_paired.parquet")))
  if (length(discovered) != nrow(jobs) ||
      !setequal(normalizePath(discovered, winslash = "/"),
                normalizePath(jobs$input_path, winslash = "/"))) {
    stop("Modeling directory does not contain exactly the six canonical inputs")
  }

  target_specificity <- as.numeric(cfg$operating_threshold$target_specificity)
  if (length(target_specificity) != 1L || !is.finite(target_specificity) ||
      abs(target_specificity - 0.99) > .Machine$double.eps^0.5) {
    stop("Locked rule calibration requires target specificity 0.99")
  }
  if (!file.create(marker_file)) stop("Could not create run marker")

  con <- dbConnect(duckdb(), dbdir = ":memory:", read_only = FALSE)
  on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  sql_ident <- function(x) as.character(dbQuoteIdentifier(con, x))
  parquet_columns <- function(path) {
    as.character(dbGetQuery(con, paste0(
      "DESCRIBE SELECT * FROM read_parquet(",
      sql_string(normalizePath(path, winslash = "/")), ")"
    ))$column_name)
  }
  read_columns <- function(path, columns) {
    projection <- paste(sql_ident(columns), collapse = ",")
    as.data.table(dbGetQuery(con, paste0(
      "SELECT ", projection, " FROM read_parquet(",
      sql_string(normalizePath(path, winslash = "/")), ")"
    )))
  }

  scaler_rows <- list()
  threshold_rows <- list()
  manifest_rows <- list()
  seen <- character()

  for (job_i in seq_len(nrow(jobs))) {
    path <- jobs$input_path[job_i]
    source_name <- basename(path)
    all_columns <- parquet_columns(path)
    absent <- setdiff(core_columns, all_columns)
    if (length(absent)) {
      stop(source_name, " lacks canonical columns: ",
           paste(absent, collapse = ", "))
    }
    core <- read_columns(path, core_columns)
    site_values <- unique(as.character(core$site))
    panel_values <- unique(as.character(core$panel))
    if (length(site_values) != 1L || length(panel_values) != 1L) {
      stop(source_name, " must contain exactly one site-panel")
    }
    site <- site_values[[1L]]
    panel <- panel_values[[1L]]
    site_panel <- paste(site, panel, sep = "_")
    if (site_panel != jobs$tag[job_i] || site_panel %chin% seen) {
      stop(source_name, " does not match its canonical site-panel path")
    }
    seen <- c(seen, site_panel)
    assert_complete_pairing(core, source_name)
    assert_feature_contract(all_columns, site, panel, cfg)
    log_line("Validated ", source_name, " (", nrow(core), " rows)",
             log_file = log_file)
    rm(core)
    gc(verbose = FALSE)

    for (configuration in required_configurations) {
      feature_columns <- features_for_configuration(all_columns, configuration)
      if (!length(feature_columns)) {
        stop(site_panel, " has no features for ", configuration)
      }
      d <- read_columns(path, unique(c(prediction_columns, feature_columns)))
      d[, `:=`(split = as.character(split), label = as.integer(label))]
      fitted <- fit_robust_rule(
        d, feature_columns, site, panel, configuration
      )
      calibrated <- select_validation_threshold(
        fitted$score, d$split, d$label, target_specificity
      )
      threshold_rows[[paste(site_panel, configuration, sep = "__")]] <-
        data.table(
          site = site, panel = panel, detector = "rule",
          configuration = configuration,
          target_specificity = target_specificity,
          threshold = calibrated$threshold,
          alert_rule = "score > threshold",
          validation_controls = calibrated$validation_controls,
          validation_order_index = calibrated$order_index,
          validation_specificity = calibrated$empirical_specificity,
          validation_false_positives = calibrated$validation_false_positives
        )
      scaler_rows[[paste(site_panel, configuration, sep = "__")]] <-
        fitted$scaler

      output_rows <- d$split %chin% c("validation", "test")
      if (!any(d$split == "validation") || !any(d$split == "test")) {
        stop(site_panel, " is missing validation or locked-test records")
      }
      predictions <- d[output_rows, ..prediction_columns]
      output_scores <- fitted$score[output_rows]
      predictions[, `:=`(
        detector = "rule", configuration = configuration,
        score = output_scores, threshold = calibrated$threshold,
        predicted_positive = as.integer(output_scores > calibrated$threshold)
      )]
      setcolorder(predictions, c(
        "detector", "configuration", prediction_columns,
        "score", "threshold", "predicted_positive"
      ))
      if (predictions[split == "validation" & label == 0L,
                      mean(predicted_positive == 0L)] +
          .Machine$double.eps^0.5 < target_specificity) {
        stop(site_panel, " ", configuration,
             " serialized threshold misses validation specificity")
      }
      output_path <- file.path(prediction_dir, paste0(
        site, "_", panel, "_", configuration, "_predictions.parquet"
      ))
      write_parquet_atomic(con, predictions, output_path)
      manifest_rows[[paste(site_panel, configuration, sep = "__")]] <-
        data.table(
          detector = "rule", site = site, panel = panel,
          configuration = configuration,
          path = normalizePath(output_path, winslash = "/", mustWork = TRUE),
          validation_records = sum(predictions$split == "validation"),
          test_records = sum(predictions$split == "test"),
          test_pair_blocks = uniqueN(predictions[split == "test"]$pair_id),
          features = length(feature_columns)
        )
      log_line("Scored ", site_panel, " ", configuration,
               "; threshold=", format(calibrated$threshold, digits = 10),
               "; validation+test rows=", nrow(predictions),
               log_file = log_file)
      rm(d, fitted, calibrated, predictions, output_scores)
      gc(verbose = FALSE)
    }
  }

  if (!setequal(seen, jobs$tag)) stop("Not all configured strata were scored")
  scalers <- rbindlist(scaler_rows, use.names = TRUE)
  thresholds <- rbindlist(threshold_rows, use.names = TRUE)
  manifest <- rbindlist(manifest_rows, use.names = TRUE)
  scalers[, configuration_order := match(configuration,
                                          required_configurations)]
  thresholds[, configuration_order := match(configuration,
                                             required_configurations)]
  manifest[, configuration_order := match(configuration,
                                           required_configurations)]
  setorder(scalers, site, panel, configuration_order, feature)
  setorder(thresholds, site, panel, configuration_order)
  setorder(manifest, site, panel, configuration_order)
  scalers[, configuration_order := NULL]
  thresholds[, configuration_order := NULL]
  manifest[, configuration_order := NULL]
  write_csv_atomic(scalers, scaler_file)
  write_csv_atomic(thresholds, threshold_file)
  write_csv_atomic(manifest, prediction_manifest_file)
  log_line("Rule scoring complete for all six site-panel strata",
           log_file = log_file)
  if (unlink(marker_file) != 0L) {
    stop("Run completed, but the incomplete marker could not be removed: ",
         marker_file)
  }
  invisible(TRUE)
}

run_rule_synthetic_smoke <- function() {
  d <- data.table(
    split = rep(c("train", "validation", "test"), each = 8L),
    label = rep(rep(c(0L, 0L, 0L, 0L, 1L, 1L, 1L, 1L), 3L)),
    conv__a01 = rep(c(1, 2, 4, 8, 3, 5, 7, 9), 3L),
    conv__a02 = rep(c(2, 3, 6, 11, 4, 8, 9, 12), 3L)
  )
  fitted <- fit_robust_rule(
    d, c("conv__a01", "conv__a02"), "Synthetic", "CBC",
    "conventional"
  )
  calibrated <- select_validation_threshold(
    fitted$score, d$split, d$label, 0.75
  )
  stopifnot(
    length(fitted$score) == nrow(d), all(is.finite(fitted$score)),
    calibrated$empirical_specificity >= 0.75,
    all(names(configuration_prefixes) == required_configurations),
    identical(features_for_configuration(
      c("conv__a01", "ratio_conv__lr__a01__a02", "age",
        "other__lr__a01__a02"), "ratio_augmented"
    ), c("conv__a01", "ratio_conv__lr__a01__a02"))
  )
  cat("04_rule_score.R synthetic smoke: PASS\n")
  invisible(TRUE)
}

if ("--synthetic-smoke" %in% commandArgs(trailingOnly = TRUE)) {
  run_rule_synthetic_smoke()
} else {
  run_rule_scoring()
}
