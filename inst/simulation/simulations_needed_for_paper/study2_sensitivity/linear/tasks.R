## Study 2 (sensitivity to SNR, n, p and s): task definitions for
## common/linear/run_linear.R. See README.md in this folder.
##
## Six scenarios (B4-B6 coefficient patterns x clean / correlated nulls), each
## with the baseline n = 200, p = 500, s = 12, SNR 3 and one-at-a-time sweeps
##   SNR 0.75, 1.5, 6, 12;  n 100, 150, 300, 500;  p 100, 250, 1000, 2000;
##   s 4, 8, 20, 32 (1, 2, 5, 8 active blocks of four)
## = 17 settings per scenario, 102 in all. The s = 12 settings are the
## archived matched-study settings (same ids, data, noise and folds); the
## clean baselines are B4-B6 of Study 1. Every replicate fits the whole core
## panel (CORE_METHODS) on the same folds.

STUDY2_REPS <- 1:200

study_settings <- function() {
  sweeps <- list(snr = c(0.75, 1.5, 6, 12), n = c(100L, 150L, 300L, 500L),
    p = c(100L, 250L, 1000L, 2000L), k = c(1L, 2L, 5L, 8L))
  base <- list(n = 200L, p = 500L, snr = 3, k = 3L)
  rows <- list()
  for (covariance in c("clean", "correlated")) {
    for (pattern in c("positive", "aligned", "conflict")) {
      add <- function(sweep, v) {
        data.frame(covariance = covariance, pattern = pattern, sweep = sweep,
          n = v$n, p = v$p, snr = v$snr, k = v$k, stringsAsFactors = FALSE)
      }
      rows[[length(rows) + 1L]] <- add("base", base)
      for (sw in names(sweeps)) {
        for (val in sweeps[[sw]]) {
          v <- base
          v[[sw]] <- val
          rows[[length(rows) + 1L]] <- add(if (sw == "k") "s" else sw, v)
        }
      }
    }
  }
  st <- do.call(rbind, rows)
  st$s <- MATCHED_BLOCK * st$k
  st$scenario <- paste(st$covariance, st$pattern, sep = "_")
  st$setting <- matched_id(st$covariance, st$pattern, st$n, st$p, st$snr, st$k)
  ## relative cost (seconds per replicate, rough)
  st$cost <- 60 * (st$n / 200) * (st$p / 500)^0.9 + 30
  st
}

study_reps <- function(row) STUDY2_REPS

run_task <- function(row, rep) {
  d <- matched_data(row, rep)
  panel <- fit_panel(d$x, d$y, d$foldid)
  c(panel_result(panel, d$truth), list(truth = truth_summary(d$truth)))
}
