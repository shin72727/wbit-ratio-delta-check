# A7 gate A7-1 (run after the DEPT roots, before the NODEPT analysis roots are trained).
# In every DEPT run (locked settings including department; B's validation and test rows added to split
# test), the A_test scores must equal the locked A predictions (max |diff| <= 1e-6, expected 0) for both
# configurations, both panels, both sites. The gate also requires the locked model_seed and a stored
# threshold bit-identical to the order statistic over A's validation controls only (A7-4). Recorded
# only: whether the threshold is bit-identical to the locked one, and the largest difference from the
# locked validation scores. No test outcome is used for anything other than this identity check.
LOCKED <- "<analysis root>"
AW <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table) })
source(file.path(AW, "scripts", "rule_functions.R"))  # select_validation_threshold (locked threshold rule)
con <- dbConnect(duckdb()); on.exit(try(dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
sqlq <- function(x) paste0("'", gsub("'", "''", x), "'")
read_pred <- function(path) as.data.table(dbGetQuery(con, paste0(
  "SELECT CAST(split AS VARCHAR) split, CAST(record_id AS VARCHAR) record_id, CAST(\"label\" AS INTEGER) AS \"label\", ",
  "CAST(score AS DOUBLE) score, CAST(threshold AS DOUBLE) thr, CAST(model_seed AS BIGINT) model_seed, ",
  "CAST(site AS VARCHAR) site FROM read_parquet(", sqlq(normalizePath(path, winslash = "/")), ")")))
man <- fread(file.path(AW, "roots_transport", "manifest.csv"))[run_group == "DEPT"]
rows <- list()
for (i in seq_len(nrow(man))) {
  A <- man$train_site[i]; pn <- man$panel[i]
  org <- fread(file.path(AW, "features", "a7", paste0(A, "_", pn, "_origin.csv")))
  for (cf in c("conventional", "ratio_augmented")) {
    mine <- read_pred(file.path(man$root_path[i], "outputs", "predictions", "fnn",
                                sprintf("%s_%s_%s_predictions.parquet", A, pn, cf)))
    lk <- read_pred(file.path(LOCKED, "outputs", "predictions", "fnn", sprintf("%s_%s_%s_predictions.parquet", A, pn, cf)))
    mine <- merge(mine, org[, .(record_id, origin)], by = "record_id", all.x = TRUE)
    stopifnot(!anyNA(mine$origin))
    m_te <- mine[origin == "A_test"]; m_va <- mine[origin == "A_val"]
    j_te <- merge(m_te, lk[split == "test"], by = "record_id", suffixes = c("", ".lk"))
    j_va <- merge(m_va, lk[split == "validation"], by = "record_id", suffixes = c("", ".lk"))
    thr_os <- select_validation_threshold(mine$score, ifelse(mine$origin == "A_val", "validation", "other"),
                                          mine$label, 0.99)
    rows[[length(rows) + 1L]] <- data.table(
      root_name = man$root_name[i], site = A, panel = pn, configuration = cf,
      n_A_test = nrow(m_te), n_locked_test = nrow(lk[split == "test"]), n_joined_test = nrow(j_te),
      max_abs_diff_A_test = max(abs(j_te$score - j_te$score.lk)),
      max_abs_diff_A_val = max(abs(j_va$score - j_va$score.lk)),
      model_seed_ok = all(mine$model_seed == 20260822L),
      stored_threshold_equals_locked = identical(unique(mine$thr), unique(lk$thr)),
      stored_threshold_equals_A_val_order_statistic = identical(unique(mine$thr), thr_os$threshold),
      validation_rows_are_A_val_only = all(mine[split == "validation", origin] == "A_val") &&
        nrow(mine[split == "validation"]) == nrow(m_va))
  }
}
g <- rbindlist(rows)
g[, passed := n_A_test == n_locked_test & n_joined_test == n_locked_test & max_abs_diff_A_test <= 1e-6 &
     model_seed_ok & stored_threshold_equals_A_val_order_statistic & validation_rows_are_A_val_only]
fwrite(g, file.path(AW, "logs", "40e_dept_gate_A7-1.csv"))
print(as.data.frame(g), row.names = FALSE)
if (!all(g$passed)) stop("Gate A7-1 FAILED: adding B's rows to the test split changed A's scores. NODEPT runs must not start.")
cat("Gate A7-1 passed for", nrow(g), "DEPT models.\n")
