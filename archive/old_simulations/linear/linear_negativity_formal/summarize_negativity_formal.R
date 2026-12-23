## Summarize per-replicate results of the negativity-penalty study.
##
## Usage:
##   Rscript summarize_negativity_formal.R results_dir [expected_reps]
##
## Reads results_dir/reps/*.rds and writes, into results_dir:
##   audit_summary.csv      files, replicate ids, errors, warnings, boundaries
##   method_summary.csv     mean, se and median of every criterion by method
##   paired_summary.csv     suni2D minus every other method, paired by replicate
##   tau_summary.csv        CV and oracle tau classes, penalty ratios, oracle RPE
##   tau_profile.csv        per-tau-row CV and population RPE profiles
##   gamma_summary.csv      adaptive-lasso weight-exponent choices
##   summary.rds            all of the above plus the setting memberships

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "negativity_formal_lib.R"))
results_dir <- if (length(args) >= 1L) args[1L] else
  file.path(script_dir, "results", "formal")
expected_reps <- if (length(args) >= 2L) as.integer(args[2L]) else NA_integer_

files <- list.files(file.path(results_dir, "reps"), pattern = "[.]rds$",
  full.names = TRUE)
if (!length(files)) stop("no result files in ", results_dir)
saved <- lapply(files, readRDS)
ids <- vapply(saved, function(z) z$setting$id, "")
message(length(files), " result files, ", length(unique(ids)), " settings")

mean_se <- function(x) {
  ok <- is.finite(x)
  n <- sum(ok)
  c(
    mean = if (n) mean(x[ok]) else NA_real_,
    se = if (n > 1L) sd(x[ok]) / sqrt(n) else NA_real_,
    median = if (n) stats::median(x[ok]) else NA_real_,
    n = n
  )
}

memberships <- nf_setting_table()
setting_info <- do.call(rbind, lapply(split(saved, ids), function(z) {
  s <- z[[1L]]$setting
  data.frame(id = s$id, n = s$n, p = s$p, snr = s$snr, s = s$s)
}))

audit <- list()
method_rows <- list()
paired_rows <- list()
tau_rows <- list()
profile_rows <- list()
gamma_rows <- list()
for (id in unique(ids)) {
  z <- saved[ids == id]
  b <- vapply(z, `[[`, 0L, "b")
  z <- z[order(b)]
  b <- sort(b)
  methods <- rownames(z[[1L]]$criteria)
  criteria <- colnames(z[[1L]]$criteria)
  get_crit <- function(method, criterion) {
    vapply(z, function(x) x$criteria[method, criterion], 0.0)
  }
  suni_vec <- function(name) {
    vapply(z, function(x) {
      v <- x$details$suni$vector
      if (is.null(v) || !name %in% names(v)) NA_real_ else unname(v[[name]])
    }, 0.0)
  }
  ada_at_end <- vapply(z, function(x) {
    g <- x$details$adalasso_gamma
    if (is.null(g)) NA_real_ else mean(g[, "index"] == g[, "nlambda"])
  }, 0.0)
  glm_at_end <- function(m) {
    vapply(z, function(x) {
      v <- x$details[[m]]
      if (is.null(v)) NA_real_ else as.numeric(v$index == v$nlambda)
    }, 0.0)
  }
  audit[[id]] <- data.frame(
    id = id, n_files = length(z), n_unique_reps = length(unique(b)),
    min_rep = min(b), max_rep = max(b),
    expected_reps = expected_reps,
    missing_reps = if (is.na(expected_reps)) NA_integer_ else
      expected_reps - length(unique(b)),
    method_error_reps = sum(vapply(z, function(x) any(!is.na(x$errors)),
      FALSE)),
    ## glmnet >= 5 warns that thresh/maxit should go through control=; the
    ## values are still used, so those notices are not counted here.
    warning_reps = sum(vapply(z, function(x) {
      any(!grepl("is deprecated", x$warnings, fixed = TRUE))
    }, FALSE)),
    incomplete_grid_reps = sum(suni_vec("computed_fraction") < 1, na.rm = TRUE),
    suni_jerr_reps = sum(suni_vec("jerr") != 0, na.rm = TRUE),
    suni_zeta_at_end = mean(suni_vec("zeta_at_end"), na.rm = TRUE),
    suni_tau0_zeta_at_end = mean(suni_vec("tau0_zeta_at_end"), na.rm = TRUE),
    suni_oracle_zeta_at_end = mean(suni_vec("oracle_zeta_at_end"),
      na.rm = TRUE),
    strict_row_max_neg_theta = max(suni_vec("strict_row_max_neg_theta"),
      na.rm = TRUE),
    adalasso_gamma_lambda_at_end = mean(ada_at_end, na.rm = TRUE),
    lasso_lambda_at_end = mean(glm_at_end("lasso"), na.rm = TRUE),
    unilasso_lambda_at_end = mean(glm_at_end("uniLasso"), na.rm = TRUE),
    median_seconds = stats::median(vapply(z, `[[`, 0.0, "seconds")),
    max_seconds = max(vapply(z, `[[`, 0.0, "seconds")),
    median_suni_seconds = stats::median(vapply(z, function(x) {
      x$method_seconds[["suni2D"]]
    }, 0.0))
  )
  for (m in methods) for (cr in criteria) {
    s <- mean_se(get_crit(m, cr))
    method_rows[[length(method_rows) + 1L]] <- data.frame(
      id = id, method = m, criterion = cr, mean = s[["mean"]],
      se = s[["se"]], median = s[["median"]], n_reps = s[["n"]]
    )
  }
  for (m in setdiff(methods, "suni2D")) for (cr in criteria) {
    v <- get_crit("suni2D", cr) - get_crit(m, cr)
    s <- mean_se(v)
    crit <- if (s[["n"]] > 1L) stats::qt(0.975, s[["n"]] - 1L) else NA_real_
    paired_rows[[length(paired_rows) + 1L]] <- data.frame(
      id = id, comparator = m, criterion = cr,
      mean_difference = s[["mean"]], se_difference = s[["se"]],
      ci_low = s[["mean"]] - crit * s[["se"]],
      ci_high = s[["mean"]] + crit * s[["se"]],
      p_value = if (s[["n"]] > 1L && isTRUE(s[["se"]] > 0)) {
        2 * stats::pt(-abs(s[["mean"]] / s[["se"]]), s[["n"]] - 1L)
      } else NA_real_,
      win_rate = mean(v < 0, na.rm = TRUE),
      tie_rate = mean(v == 0, na.rm = TRUE), n_reps = s[["n"]]
    )
  }
  ## Tau classes, ratios and oracle gains.
  ratio <- suni_vec("tau_over_zeta")
  interior <- suni_vec("tau_interior") == 1
  o_tau0 <- suni_vec("rpe_oracle_tau0")
  o_strict <- suni_vec("rpe_oracle_strict")
  o_int <- suni_vec("rpe_oracle_interior")
  o_all <- suni_vec("rpe_oracle")
  gain0 <- mean_se(o_all - o_tau0)
  gain_int <- mean_se(o_int - pmin(o_tau0, o_strict))
  tau_rows[[id]] <- data.frame(
    id = id, n_reps = length(z),
    cv_tau_zero = mean(suni_vec("tau_zero"), na.rm = TRUE),
    cv_tau_interior = mean(interior, na.rm = TRUE),
    cv_tau_strict = mean(suni_vec("tau_strict"), na.rm = TRUE),
    cv_ratio_median_interior = if (any(interior, na.rm = TRUE)) {
      stats::median(ratio[interior & is.finite(ratio)])
    } else NA_real_,
    cv_ratio_q25_interior = if (any(interior, na.rm = TRUE)) {
      unname(stats::quantile(ratio[interior & is.finite(ratio)], 0.25))
    } else NA_real_,
    cv_ratio_q75_interior = if (any(interior, na.rm = TRUE)) {
      unname(stats::quantile(ratio[interior & is.finite(ratio)], 0.75))
    } else NA_real_,
    cv_neg_theta_mean = mean(suni_vec("neg_theta"), na.rm = TRUE),
    cv_zeta_at_end = mean(suni_vec("zeta_at_end"), na.rm = TRUE),
    oracle_tau_zero = mean(suni_vec("oracle_tau_zero"), na.rm = TRUE),
    oracle_tau_interior = mean(suni_vec("oracle_tau_interior"), na.rm = TRUE),
    oracle_tau_strict = mean(suni_vec("oracle_tau_strict"), na.rm = TRUE),
    oracle_ratio_median = stats::median(suni_vec("oracle_tau_over_zeta"),
      na.rm = TRUE),
    oracle_rpe = mean(o_all, na.rm = TRUE),
    oracle_rpe_tau0 = mean(o_tau0, na.rm = TRUE),
    oracle_rpe_strict = mean(o_strict, na.rm = TRUE),
    oracle_rpe_interior = mean(o_int, na.rm = TRUE),
    oracle_gain_vs_tau0 = gain0[["mean"]],
    oracle_gain_vs_tau0_se = gain0[["se"]],
    oracle_interior_vs_best_endpoint = gain_int[["mean"]],
    oracle_interior_vs_best_endpoint_se = gain_int[["se"]],
    oracle_interior_beats_endpoints = mean(o_int < pmin(o_tau0, o_strict),
      na.rm = TRUE)
  )
  ## Per-tau-row profiles, averaged over replicates.
  prof <- lapply(z, function(x) x$details$suni$profile)
  prof <- prof[!vapply(prof, is.null, FALSE)]
  if (length(prof)) {
    ntau <- nrow(prof[[1L]])
    cvm_rel <- sapply(prof, function(pr) pr$cvm_row_min - min(pr$cvm_row_min,
      na.rm = TRUE))
    for (it in seq_len(ntau)) {
      take <- function(col) vapply(prof, function(pr) pr[[col]][it], 0.0)
      profile_rows[[length(profile_rows) + 1L]] <- data.frame(
        id = id, tau_rank = it,
        tau_rel_median = stats::median(take("tau_rel")),
        cvm_excess_mean = mean(cvm_rel[it, ]),
        rpe_row_cv_mean = mean(take("rpe_row_cv")),
        rpe_row_oracle_mean = mean(take("rpe_row_oracle")),
        neg_theta_row_cv_mean = mean(take("neg_theta_row_cv")),
        selected_rate = mean(suni_vec("tau_rank") == it)
      )
    }
  }
  ## Adaptive-lasso gamma choices.
  gam <- lapply(z, function(x) x$details$adalasso_gamma)
  gam <- gam[!vapply(gam, is.null, FALSE)]
  if (length(gam)) {
    chosen <- vapply(gam, function(g) g[which.min(g[, "cvm"]), "gamma"], 0.0)
    for (g in gam[[1L]][, "gamma"]) {
      row <- function(col) vapply(gam, function(x) {
        x[x[, "gamma"] == g, col]
      }, 0.0)
      gamma_rows[[length(gamma_rows) + 1L]] <- data.frame(
        id = id, gamma = g, selected_rate = mean(chosen == g),
        rpe_cv_mean = mean(row("rpe_cv")),
        rpe_oracle_mean = mean(row("rpe_oracle")),
        lambda_at_end = mean(row("index") == row("nlambda"))
      )
    }
  }
}

bind <- function(x) {
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  merge(setting_info, out, by = "id", sort = FALSE)
}
audit <- bind(audit)
method <- bind(method_rows)
paired <- bind(paired_rows)
tau <- bind(tau_rows)
profile <- bind(profile_rows)
gamma <- bind(gamma_rows)
write.csv(audit, file.path(results_dir, "audit_summary.csv"), row.names = FALSE)
write.csv(method, file.path(results_dir, "method_summary.csv"),
  row.names = FALSE)
write.csv(paired, file.path(results_dir, "paired_summary.csv"),
  row.names = FALSE)
write.csv(tau, file.path(results_dir, "tau_summary.csv"), row.names = FALSE)
write.csv(profile, file.path(results_dir, "tau_profile.csv"), row.names = FALSE)
write.csv(gamma, file.path(results_dir, "gamma_summary.csv"), row.names = FALSE)
saveRDS(list(
  audit = audit, method = method, paired = paired, tau = tau,
  profile = profile, gamma = gamma, memberships = memberships,
  settings = setting_info
), file.path(results_dir, "summary.rds"))

## Compact console view.
rpe <- method[method$criterion == "rpe", c("id", "method", "mean", "se")]
wide <- reshape(rpe, idvar = "id", timevar = "method", direction = "wide")
print(wide, digits = 4, row.names = FALSE)
print(tau[, c("id", "cv_tau_zero", "cv_tau_interior", "cv_tau_strict",
  "oracle_tau_interior", "oracle_rpe", "oracle_rpe_tau0",
  "oracle_rpe_strict")], digits = 4, row.names = FALSE)
print(audit, digits = 4, row.names = FALSE)
