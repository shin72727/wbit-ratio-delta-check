# EXPLORATORY convergence diagnostic (Supplemental Table 15 footnote; not among the analyses specified in advance; written
# after the A8a/b results were seen).
# Purpose: Samsung LFT LR1 (A8b) stopped at the plan's glm.control(maxit = 100) without meeting glm's
# convergence criterion. This script does not change the A8b result (the plan's fit remains the reported
# one); it only describes the IRLS deviance path and whether a longer run changes the linear predictor or
# the test AUROC. Same inputs, standardisation and records as 20_a8ab_mahalanobis_lr.R.
# Output: results/comparators_lr1_convergence_diagnostic.csv (exploratory).
LOCKED <- "<analysis root>"
OUT <- "<additional-analysis folder>"
.libPaths(c(file.path(LOCKED, "r_lib"), .libPaths()))
suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table) })
source(file.path(OUT, "scripts", "rule_functions.R"))
source(file.path(OUT, "scripts", "auc_functions.R"))
tag <- "Samsung_LFT"
ff <- readRDS(file.path(OUT, "features", paste0(tag, "_repsel_features.rds")))
F <- ff$dt; a <- ff$analytes
lnc <- paste0("ln__", a)
lab_all <- as.integer(F$label); tc <- F$split == "train" & lab_all == 0L; tr <- F$split == "train"
X <- as.matrix(F[, ..lnc]); storage.mode(X) <- "double"
sc <- fit_robust_rule_scales(X, tc)
Z <- sweep(sweep(X, 2L, sc$centres, "-"), 2L, sc$scales, "/")
D1 <- cbind(Z, Z^2); colnames(D1) <- c(lnc, paste0(lnc, "_sq"))
df <- as.data.frame(D1[tr, ]); df$y <- lab_all[tr]
## test order as the locked evaluator
con <- dbConnect(duckdb()); on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
pp <- normalizePath(file.path(LOCKED, "outputs", "predictions", "rule",
                              paste0(tag, "_conventional_predictions.parquet")), winslash = "/")
ord <- as.data.table(dbGetQuery(con, paste0("SELECT pair_id, record_id, \"label\" FROM read_parquet('", pp,
                                            "') WHERE split='test' ORDER BY pair_id, record_id")))
pidx <- cumsum(c(TRUE, ord$pair_id[-1L] != ord$pair_id[-nrow(ord)]))
ti <- match(ord$record_id, F$record_id); stopifnot(!anyNA(ti))
fit_k <- function(maxit) {
  fit <- NULL
  dev_path <- withCallingHandlers(
    capture.output(fit <- glm(y ~ ., family = binomial, data = df,
                              control = glm.control(maxit = maxit, trace = TRUE))),
    warning = function(w) invokeRestart("muffleWarning"))
  stopifnot(!is.null(fit))
  dev <- as.numeric(sub("^Deviance = ([^ ]+) Iterations - .*$", "\\1", grep("^Deviance", dev_path, value = TRUE)))
  lp <- unname(predict(fit, newdata = as.data.frame(D1), type = "link"))
  cal <- select_validation_threshold(lp, F$split, lab_all, 0.99)
  list(fit = fit, dev = dev, lp = lp, auc = point_auc(ord$label, lp[ti], pidx), thr = cal$threshold,
       sens = mean(lp[ti][ord$label == 1L] > cal$threshold))
}
f100 <- fit_k(100L); f1000 <- fit_k(1000L)
d <- f100$dev; n <- length(d)   # trace deviances (printed by glm to 7 significant digits)
## exact deviances at the end of the plan's run: separate fits with maxit = 95..100
dev_exact <- vapply(95:100, function(k) suppressWarnings(
  glm(y ~ ., family = binomial, data = df, control = glm.control(maxit = k))$deviance), numeric(1))
rel <- abs(diff(dev_exact)) / (abs(dev_exact[-1L]) + 0.1)
res <- data.table(
  label = "EXPLORATORY convergence diagnostic (not among the analyses specified in advance)", site = "Samsung", panel = "LFT",
  model = "LR1", maxit_plan = 100L, converged_plan = f100$fit$converged, iterations_plan = f100$fit$iter,
  deviance_iter1 = d[1L], deviance_iter10 = d[min(10L, n)], deviance_final_plan = d[n],
  deviance_exact_maxit95_100 = paste(sprintf("%.6f", dev_exact), collapse = ";"),
  deviance_exact_range_maxit95_100 = diff(range(dev_exact)),
  rel_change_max_maxit95_100 = max(rel), glm_epsilon = 1e-8,
  maxit_long = 1000L, converged_long = f1000$fit$converged, iterations_long = f1000$fit$iter,
  deviance_final_long = tail(f1000$dev, 1L),
  max_abs_coef_diff_plan_vs_long = max(abs(coef(f100$fit) - coef(f1000$fit))),
  max_abs_lp_diff_test_plan_vs_long = max(abs(f100$lp[ti] - f1000$lp[ti])),
  test_auroc_plan = f100$auc, test_auroc_long = f1000$auc,
  test_sensitivity_plan = f100$sens, test_sensitivity_long = f1000$sens)
fwrite(res, file.path(OUT, "results", "comparators_lr1_convergence_diagnostic.csv"))
print(t(res))
cat("\nlast 12 deviances (plan fit):\n"); print(sprintf("%.10f", tail(d, 12L)))
