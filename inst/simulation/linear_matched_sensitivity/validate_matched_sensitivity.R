## Validate the design invariants and optionally reproduce one saved Argon task.
## Usage: Rscript validate_matched_sensitivity.R [reference_result.rds]

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "matched_sensitivity_lib.R"))

settings <- matched_setting_table()
unique_settings <- settings[!duplicated(settings$id), ]
stopifnot(nrow(unique_settings) == 240L)
stopifnot(all(table(unique_settings$scenario) == 40L))

for (covariance in covariance_designs) {
  small <- draw_design(covariance, 17L, 100L, 100L)
  large <- draw_design(covariance, 17L, 200L, 250L)
  stopifnot(identical(small, large[1:100, 1:100, drop = FALSE]))
  for (pattern in names(coefficient_patterns)) {
    beta <- population_beta(covariance, pattern, 500L)
    marginal <- population_marginal(covariance, beta)
    active <- beta != 0
    stopifnot(abs(population_quadratic(beta, covariance) - 1) < 1e-12)
    wrong <- sum(sign(marginal[active]) != sign(beta[active]))
    expected <- if (pattern == "conflict") N_ACTIVE_BLOCKS else 0L
    stopifnot(wrong == expected)
  }
}
stopifnot(identical(draw_noise(9L, 75L), draw_noise(9L, 200L)[1:75]))
message("design validation passed: 6 scenarios, 40 settings each")

if (length(args) && nzchar(args[1L])) {
  suppressPackageStartupMessages({
    library(sulnet)
    library(glmnet)
    library(uniLasso)
  })
  reference <- readRDS(args[1L])
  setting <- as.data.frame(reference$setting, stringsAsFactors = FALSE)
  d <- matched_setting_data(setting, reference$b)
  fit <- matched_fit_methods(d$x, d$y, d$foldid, d$sigma, s = "min")
  criteria <- matched_evaluate(fit$coef, d)
  difference <- criteria - reference$criteria
  cat("maximum absolute criterion difference:",
    max(abs(difference), na.rm = TRUE), "\n")
  print(round(apply(abs(difference), 2L, max, na.rm = TRUE), 8))
  if (max(abs(difference), na.rm = TRUE) > 5e-4) {
    stop("reference does not reproduce to four decimal places")
  }
  message("reference result reproduced to four decimal places")
}

