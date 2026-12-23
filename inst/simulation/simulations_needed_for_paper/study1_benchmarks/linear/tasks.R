## Study 1 (benchmarks): task definitions for common/linear/run_linear.R.
## See README.md in this folder.
##
##   B1   independent Gaussian predictors, n = 200, p = 500, s = 12, SNR 3,
##        magnitudes U(0.5, 1.5) and random signs redrawn in every replicate
##   B2   modified linear_tuned model 1: n = 100, p = 200, s = 15, SNR 3,
##        AR(1) signal and null blocks (rho 0.5), coefficients 5 x 2.5,
##        5 x 1.5, 5 x 0.5, x redrawn in every replicate
##   M1-M10  the original linear_tuned models 1-10 with their data, folds and
##        test sets (supplementary benchmarks). M5 is B3 and M10 is B7.
##   B4-B6 are the clean baselines of Study 2 (clean_positive / aligned /
##        conflict, n = 200, p = 500, SNR 3), fitted there.
## Every replicate fits the core panel (CORE_METHODS).

STUDY1_REPS <- 1:200

study_settings <- function() {
  st <- data.frame(
    setting = c("B1_indep_n200_p500_s12_snr3", "B2_ar1blocks_n100_p200_s15_snr3",
      paste0("M", 1:10)),
    gen = c("b1", "b2", rep("lt", 10)),
    model = c(NA, NA, 1:10),
    n = c(200L, 100L, 100L, 100L, 100L, 300L, 100L, 200L, 400L, 400L, 400L, 400L),
    p = c(500L, 200L, 200L, 200L, 200L, 1000L, 30L, 500L, 1000L, 1000L, 1000L, 1000L),
    s = c(12L, 15L, 15L, 15L, 15L, 30L, 6L, 12L, 12L, 12L, 9L, 12L),
    snr = c(3, 3, NA, NA, NA, NA, NA, 3, 3, 3, 3, 3),
    label = c("B1", "B2", "M1", "M2", "M3", "M4", "M5 = B3", "M6", "M7", "M8", "M9",
      "M10 = B7"),
    stringsAsFactors = FALSE
  )
  ## seconds per replicate of the archived linear_tuned run (models), scaled
  st$cost <- c(120, 60, 30, 36, 64, 181, 22, 126, 622, 860, 903, 944) * 1.5
  st
}

study_reps <- function(row) STUDY1_REPS

run_task <- function(row, rep) {
  d <- switch(row$gen,
    b1 = b1_data(row, rep),
    b2 = b2_data(row, rep),
    lt = lt_data(row, rep))
  panel <- fit_panel(d$x, d$y, d$foldid)
  c(panel_result(panel, d$truth), list(truth = truth_summary(d$truth)))
}
