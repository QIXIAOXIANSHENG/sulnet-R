## Build compact, reproducible tables used to interpret the final simulation.
## Usage: Rscript analyze_matched_sensitivity.R [results_dir]

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
results_dir <- if (length(args) && nzchar(args[1L])) {
  args[1L]
} else {
  file.path(script_dir, "results", "main")
}
analysis_dir <- file.path(results_dir, "analysis")
dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)

summary <- read.csv(file.path(results_dir, "matched_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
paired <- read.csv(file.path(results_dir, "paired_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
tau <- read.csv(file.path(results_dir, "tau_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
audit <- read.csv(file.path(results_dir, "run_audit.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)

method_order <- c(
  "suni2D", "uniLasso", "uniLasso_loo", "lasso",
  "adalasso_uni", "adalasso_lasso"
)
scenario_order <- c(
  "clean_positive", "clean_aligned", "clean_conflict",
  "correlated_positive", "correlated_aligned", "correlated_conflict"
)

## The SNR sweep contains the common baseline exactly once per scenario.
baseline <- summary[
  summary$sweep == "snr" & summary$n == 200L & summary$p == 500L &
    summary$snr == 3,
]
baseline_criteria <- c(
  "rpe", "rr", "rel_sse", "tpr", "fp", "fdp", "active_sign", "neg",
  "conflict_recovery", "support", "seconds"
)
baseline <- baseline[baseline$criterion %in% baseline_criteria, ]
baseline$scenario <- factor(baseline$scenario, scenario_order)
baseline$method <- factor(baseline$method, method_order)
baseline <- baseline[order(baseline$scenario, baseline$criterion, baseline$method), ]
baseline$scenario <- as.character(baseline$scenario)
baseline$method <- as.character(baseline$method)
write.csv(baseline, file.path(analysis_dir, "baseline_metrics.csv"),
  row.names = FALSE)

## Count the pointwise winner over the 21 one-factor settings in each scenario.
one_factor <- summary[
  summary$sweep %in% c("snr", "n", "p") &
    summary$criterion %in% c("rpe", "rel_sse"),
]
setting_key <- interaction(
  one_factor$scenario, one_factor$sweep, one_factor$n, one_factor$p,
  one_factor$snr, one_factor$criterion, drop = TRUE
)
winner_rows <- lapply(split(seq_len(nrow(one_factor)), setting_key), function(ii) {
  z <- one_factor[ii, ]
  best <- min(z$mean, na.rm = TRUE)
  z <- z[abs(z$mean - best) < 1e-12, ]
  z[, c(
    "scenario", "covariance", "pattern", "sweep", "n", "p", "snr",
    "criterion", "method", "mean", "se"
  )]
})
winners <- do.call(rbind, winner_rows)
winner_counts <- aggregate(
  rep(1L, nrow(winners)),
  winners[c("scenario", "criterion", "method")], sum
)
names(winner_counts)[4L] <- "pointwise_wins"
winner_counts$scenario <- factor(winner_counts$scenario, scenario_order)
winner_counts$method <- factor(winner_counts$method, method_order)
winner_counts <- winner_counts[order(
  winner_counts$scenario, winner_counts$criterion,
  -winner_counts$pointwise_wins, winner_counts$method
), ]
winner_counts$scenario <- as.character(winner_counts$scenario)
winner_counts$method <- as.character(winner_counts$method)
write.csv(winner_counts, file.path(analysis_dir, "one_factor_wins.csv"),
  row.names = FALSE)

## Repeat the win count over the 3 x 3 x 3 interaction grid.
factorial <- summary[
  summary$sweep == "factorial" &
    summary$criterion %in% c("rpe", "rel_sse"),
]
factorial_key <- interaction(
  factorial$scenario, factorial$n, factorial$p, factorial$snr,
  factorial$criterion, drop = TRUE
)
factorial_winner_rows <- lapply(
  split(seq_len(nrow(factorial)), factorial_key),
  function(ii) {
    z <- factorial[ii, ]
    z[which.min(z$mean), c(
      "scenario", "covariance", "pattern", "n", "p", "snr",
      "criterion", "method", "mean", "se"
    )]
  }
)
factorial_winners <- do.call(rbind, factorial_winner_rows)
factorial_winner_counts <- aggregate(
  rep(1L, nrow(factorial_winners)),
  factorial_winners[c("scenario", "criterion", "method")], sum
)
names(factorial_winner_counts)[4L] <- "pointwise_wins"
factorial_winner_counts$scenario <- factor(
  factorial_winner_counts$scenario, scenario_order
)
factorial_winner_counts$method <- factor(
  factorial_winner_counts$method, method_order
)
factorial_winner_counts <- factorial_winner_counts[order(
  factorial_winner_counts$scenario, factorial_winner_counts$criterion,
  -factorial_winner_counts$pointwise_wins, factorial_winner_counts$method
), ]
factorial_winner_counts$scenario <- as.character(
  factorial_winner_counts$scenario
)
factorial_winner_counts$method <- as.character(factorial_winner_counts$method)
write.csv(factorial_winner_counts,
  file.path(analysis_dir, "factorial_wins.csv"), row.names = FALSE)
write.csv(factorial_winners,
  file.path(analysis_dir, "factorial_winners.csv"), row.names = FALSE)

## Retain the low and high endpoint of each one-factor sweep.
endpoint_rows <- lapply(
  split(seq_len(nrow(one_factor)), interaction(
    one_factor$scenario, one_factor$sweep, one_factor$criterion, drop = TRUE
  )),
  function(ii) {
    z <- one_factor[ii, ]
    x <- z[[unique(z$sweep)]]
    z[x %in% range(x), ]
  }
)
endpoints <- do.call(rbind, endpoint_rows)
endpoints$scenario <- factor(endpoints$scenario, scenario_order)
endpoints$method <- factor(endpoints$method, method_order)
endpoints <- endpoints[order(
  endpoints$scenario, endpoints$criterion, endpoints$sweep,
  endpoints$snr, endpoints$n, endpoints$p, endpoints$method
), ]
endpoints$scenario <- as.character(endpoints$scenario)
endpoints$method <- as.character(endpoints$method)
write.csv(endpoints, file.path(analysis_dir, "one_factor_endpoints.csv"),
  row.names = FALSE)

## Paired comparisons give a much more precise answer than comparing two
## independent Monte Carlo standard errors because every method saw the same
## generated data and CV folds.
paired_baseline <- paired[
  paired$n == 200L & paired$p == 500L & paired$snr == 3 &
    paired$criterion %in% c("rpe", "rel_sse", "fp", "tpr", "active_sign",
      "conflict_recovery"),
]
paired_baseline$scenario <- factor(paired_baseline$scenario, scenario_order)
paired_baseline <- paired_baseline[order(
  paired_baseline$scenario, paired_baseline$criterion,
  paired_baseline$comparison
), ]
paired_baseline$scenario <- as.character(paired_baseline$scenario)
write.csv(paired_baseline,
  file.path(analysis_dir, "baseline_paired_suni.csv"), row.names = FALSE)

tau_keep <- c(
  "scenario", "covariance", "pattern", "n", "p", "snr",
  "tau_strength_mean", "tau_strength_se",
  "log10_tau_over_zeta_mean", "log10_tau_over_zeta_se",
  "negative_to_positive_penalty_mean", "negative_to_positive_penalty_se",
  "tau_at_weakest_mean", "tau_at_strongest_mean",
  "weak_tau_within_1se_mean", "strong_tau_within_1se_mean",
  "weak_tau_excess_mean", "strong_tau_excess_mean",
  "prior_wrong_active_mean", "prior_wrong_conflict_mean",
  "theta_negative_active_mean", "theta_negative_conflict_mean"
)
tau_baseline <- tau[
  tau$sweep == "snr" & tau$n == 200L & tau$p == 500L & tau$snr == 3,
  tau_keep
]
tau_baseline$scenario <- factor(tau_baseline$scenario, scenario_order)
tau_baseline <- tau_baseline[order(tau_baseline$scenario), ]
tau_baseline$scenario <- as.character(tau_baseline$scenario)
write.csv(tau_baseline, file.path(analysis_dir, "baseline_tau.csv"),
  row.names = FALSE)

tau_sweeps <- tau[
  tau$sweep %in% c("snr", "n", "p"),
  c("scenario", "covariance", "pattern", "sweep", "n", "p", "snr",
    setdiff(tau_keep, c("scenario", "covariance", "pattern", "n", "p", "snr")))
]
write.csv(tau_sweeps, file.path(analysis_dir, "tau_one_factor.csv"),
  row.names = FALSE)

## Record the lasso first-stage transition that drives the behavior of the
## lasso-weighted adaptive lasso around the baseline SNR.
first_lasso <- read.csv(file.path(results_dir, "first_lasso_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
first_lasso_transition <- first_lasso[
  first_lasso$n == 200L & first_lasso$p == 500L &
    first_lasso$diagnostic %in% c("tpr", "neg", "conflict_sign"),
]
first_lasso_transition <- first_lasso_transition[order(
  factor(first_lasso_transition$scenario, scenario_order),
  first_lasso_transition$snr, first_lasso_transition$diagnostic
), ]
write.csv(first_lasso_transition,
  file.path(analysis_dir, "first_lasso_snr_transition.csv"), row.names = FALSE)

## A short machine-readable audit used by the README and handoff.
audit_summary <- data.frame(
  settings = nrow(audit),
  min_reps = min(audit$n_reps),
  max_reps = max(audit$n_reps),
  missing_reps = sum(audit$missing_reps),
  warning_count = sum(audit$warning_count),
  failed_method_fits = sum(audit$failed_method_fits),
  mean_task_seconds = mean(audit$mean_task_seconds),
  max_mean_task_seconds = max(audit$mean_task_seconds)
)
write.csv(audit_summary, file.path(analysis_dir, "audit_summary.csv"),
  row.names = FALSE)

message("wrote interpretation tables to ", normalizePath(analysis_dir))
