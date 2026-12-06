# A2. Learning curves (no retraining): Supplemental Table 14C.
# Additional analysis.
#
# Data: models/fnn/{site}_{panel}/{conventional,ratio_augmented}/history.json of the 12 locked models
# (keras_history: loss, val_loss, auroc, val_auroc, accuracy, val_accuracy, auprc, val_auprc; 20 epochs).
# val_auroc is Keras' approximate AUC (200 thresholds) on validation records including simulated records;
# it is labelled as such and is not compared with test AUROC.
# Gates: A2-1 (20 values per metric, model_seed 20260822, fixed_epochs 20, batch_size 512),
#        A2-2 (history.json sha256 equals artifact_manifest.json when listed).
# Reads the locked workspace READ-ONLY; writes only under additional_analyses. No figure.

LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(digest) })
source(file.path(AW, "scripts", "common_draws.R"))
RES <- file.path(AW, "results")
out_files <- file.path(RES, c("a2_learning_curves_long.csv", "a2_learning_curve_summary.csv", "a2_gates.csv"))
existing <- out_files[file.exists(out_files)]
if (length(existing)) stop("A2 outputs already exist: ", paste(existing, collapse = "; "))
gl <- new_gate_log(file.path(RES, "a2_gates.csv"))

METRICS <- c("loss", "val_loss", "auroc", "val_auroc", "accuracy", "val_accuracy", "auprc", "val_auprc")
long <- list(); summ <- list()
for (st in c("Samsung", "Ilsan")) for (pn in c("CBC", "LFT", "TFT")) for (cf in c("conventional", "ratio_augmented")) {
  d <- file.path(LOCKED, "models", "fnn", paste0(st, "_", pn), cf)
  hp <- file.path(d, "history.json")
  h <- fromJSON(hp, simplifyVector = TRUE)
  kh <- h$keras_history
  n_ok <- all(METRICS %in% names(kh)) && all(vapply(METRICS, function(m) length(kh[[m]]) == 20L, logical(1)))
  gl$gate("A2-1", st, pn, as.numeric(!(n_ok && identical(as.integer(h$model_seed), 20260822L) &&
                                           identical(as.integer(h$fixed_epochs), 20L) &&
                                           identical(as.integer(h$batch_size), 512L) &&
                                           identical(h$configuration, cf) && identical(h$site, st) &&
                                           identical(h$panel, pn))), 0,
          sprintf("%s: 20 values per metric, model_seed 20260822, fixed_epochs 20, batch_size 512 (checkpoint_selection: %s)",
                  cf, h$checkpoint_selection))
  am <- fromJSON(file.path(d, "artifact_manifest.json"), simplifyVector = FALSE)
  listed <- am$artefacts$history$sha256
  if (!is.null(listed)) {
    actual <- digest(hp, algo = "sha256", file = TRUE)
    gl$gate("A2-2", st, pn, as.numeric(!identical(actual, listed)), 0,
            sprintf("%s: history.json sha256 equals artifact_manifest.json", cf))
  } else {
    gl$gate("A2-2", st, pn, 0, 0, sprintf("%s: no sha256 listed for history.json (gate not applicable)", cf))
  }
  L <- as.data.table(lapply(kh[METRICS], as.numeric))
  L[, epoch := seq_len(.N)]
  L[, `:=`(site = st, panel = pn, configuration = cf)]
  setcolorder(L, c("site", "panel", "configuration", "epoch"))
  long[[length(long) + 1L]] <- L
  vl <- L$val_loss; va <- L$val_auroc
  summ[[length(summ) + 1L]] <- data.table(
    site = st, panel = pn, configuration = cf, epochs = nrow(L),
    model_seed = h$model_seed, batch_size = h$batch_size, checkpoint_selection = h$checkpoint_selection,
    train_records = h$train_counts$records, validation_records = h$validation_counts$records,
    input_dimension = h$input_dimension,
    epoch_min_val_loss = which.min(vl), min_val_loss = min(vl),
    epoch_max_val_auroc = which.max(va), max_val_auroc = max(va),
    val_loss_epoch15 = vl[15], val_loss_epoch20 = vl[20], val_loss_change_20_minus_15 = vl[20] - vl[15],
    val_auroc_epoch15 = va[15], val_auroc_epoch20 = va[20], val_auroc_change_20_minus_15 = va[20] - va[15],
    val_loss20_over_min_minus_1 = vl[20] / min(vl) - 1,
    train_minus_val_loss_epoch20 = L$loss[20] - vl[20],
    no_evidence_of_overfitting_at_20 = vl[20] <= 1.01 * min(vl),
    still_improving_at_20 = (va[20] - va[15]) > 0.001,
    val_auroc_note = "Keras approximate AUC (200 thresholds) on validation records incl. simulated; not comparable with test AUROC")
}
gl$write()
fwrite(rbindlist(long), file.path(RES, "a2_learning_curves_long.csv"))
fwrite(rbindlist(summ), file.path(RES, "a2_learning_curve_summary.csv"))
message("A2 complete")
