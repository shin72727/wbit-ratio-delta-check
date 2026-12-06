# Verbatim copy of icc_from_vector() from the locked
# <analysis root>/scripts/02_split_and_rank.R, lines 72-97.
# Not edited. 13_a4_icc_summary_capped.R checks that the deparsed function is identical to the locked one.
icc_from_vector <- function(x, group_id) {
  ok <- is.finite(x)
  if (!any(ok)) return(list(icc = NA_real_, observations = 0L, repeated_patients = 0L,
                            total_patients = 0L))
  dt <- data.table(g = group_id[ok], x = x[ok])
  agg <- dt[, .(n = .N, s = sum(x), ss = sum(x * x)), by = g]
  total_patients <- nrow(agg)
  agg <- agg[n >= 2]
  m <- nrow(agg)
  if (m < 2L) return(list(icc = NA_real_, observations = sum(agg$n),
                          repeated_patients = m, total_patients = total_patients))
  N <- sum(agg$n)
  grand <- sum(agg$s) / N
  group_mean <- agg$s / agg$n
  ss_between <- sum(agg$n * (group_mean - grand)^2)
  ss_within <- sum(pmax(agg$ss - (agg$s^2 / agg$n), 0))
  ms_between <- ss_between / (m - 1)
  ms_within <- ss_within / (N - m)
  k0 <- (N - sum(agg$n^2) / N) / (m - 1)
  denominator <- ms_between + (k0 - 1) * ms_within
  icc <- if (is.finite(denominator) && denominator != 0) {
    (ms_between - ms_within) / denominator
  } else NA_real_
  list(icc = icc, observations = N, repeated_patients = m,
       total_patients = total_patients)
}
