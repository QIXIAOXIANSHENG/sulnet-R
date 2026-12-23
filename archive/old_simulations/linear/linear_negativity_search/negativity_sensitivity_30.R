## Thirty-replicate one-factor sensitivity check around the confirmed dense
## sign-conflict setting. This script is local/PSOCK only and does not contain
## any Argon submission code.
##
## From the package root:
##   Rscript inst/simulation/linear_negativity_search/negativity_sensitivity_30.R \
##     301:330 8

SEARCH_SCRIPT <- file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_penalty_search.R"
)
source(SEARCH_SCRIPT)

SENSITIVITY_DIR <- file.path(
  "inst", "simulation", "linear_negativity_search", "results",
  "sensitivity_30"
)
SENSITIVITY_WORKER_SCRIPT <- file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_sensitivity_30.R"
)
SENSITIVITY_N_MAX <- 600L

sensitivity_dense_row <- function(n = 300L, p = 1000L, snr = 10000,
                                  support = 30L) {
  data.frame(
    id = sprintf(
      "dense_a%d_c1_m1_n%d_p%d_snr%s", support, n, p,
      format_snr_id(snr)
    ),
    family = "dense", n = as.integer(n), p = as.integer(p), snr = snr,
    rho = 0.5, block_size = as.integer(p), active_blocks = 1L,
    active_per_block = as.integer(support), conflict_blocks = 1L,
    negative_magnitude = 1, beta_magnitude = NA_real_, sigma = NA_real_,
    stringsAsFactors = FALSE
  )
}

sensitivity_settings <- function() {
  settings <- do.call(rbind, c(
    list(sensitivity_dense_row()),
    lapply(c(100, 1000), function(value) {
      sensitivity_dense_row(snr = value)
    }),
    lapply(c(150L, 600L), function(value) {
      sensitivity_dense_row(n = value)
    }),
    lapply(c(200L, 500L, 2000L), function(value) {
      sensitivity_dense_row(p = value)
    }),
    lapply(c(10L, 60L, 100L), function(value) {
      sensitivity_dense_row(support = value)
    })
  ))
  settings[!duplicated(settings$id), , drop = FALSE]
}

sensitivity_memberships <- function(settings = sensitivity_settings()) {
  member <- function(sweep, values, column) {
    z <- do.call(rbind, lapply(values, function(value) {
      args <- list()
      args[[column]] <- value
      do.call(sensitivity_dense_row, args)
    }))
    data.frame(
      id = z$id, sweep = sweep, value = values,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, list(
    member("snr", c(100, 1000, 10000), "snr"),
    member("n", c(150, 300, 600), "n"),
    member("p", c(200, 500, 1000, 2000), "p"),
    member("support", c(10, 30, 60, 100), "support")
  ))
  stopifnot(all(out$id %in% settings$id))
  rownames(out) <- NULL
  out
}

## Prefix-paired design: changing n takes a row prefix, changing p takes a
## column prefix, and all settings of a replicate share the same latent factor,
## idiosyncratic entries, noise prefix, and folds whenever n agrees.
sensitivity_draw_data <- function(candidate, b) {
  pop <- search_population(candidate)
  n <- as.integer(candidate$n)
  p <- as.integer(candidate$p)
  rho <- as.numeric(candidate$rho)
  stopifnot(n <= SENSITIVITY_N_MAX)

  set.seed(31000000L + as.integer(b))
  shared <- rnorm(SENSITIVITY_N_MAX)
  z <- matrix(rnorm(SENSITIVITY_N_MAX * p), SENSITIVITY_N_MAX, p)
  x <- sqrt(rho) * shared[seq_len(n)] +
    sqrt(1 - rho) * z[seq_len(n), , drop = FALSE]

  set.seed(32000000L + as.integer(b))
  noise <- rnorm(SENSITIVITY_N_MAX)[seq_len(n)]
  y <- drop(x %*% pop$beta) + pop$sigma * noise

  set.seed(33000000L + 1000L * as.integer(b) + n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  c(pop, list(x = x, y = y, foldid = foldid))
}

sensitivity_rep_file <- function(out_dir, id, b) {
  file.path(out_dir, "reps", sprintf("%s_b%04d.rds", id, b))
}

sensitivity_run_task <- function(task) {
  if (file.exists(task$file)) return("skipped")
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    d <- sensitivity_draw_data(task$candidate, task$b)
    warnings <- character()
    fit <- withCallingHandlers(
      search_fit_methods(d),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    criteria <- search_evaluate(fit$coef, task$candidate, d)
    suni_post <- matched_suni_post_diagnostics(
      fit$details$suni2D, fit$coef[-1L, "suni2D"], d$beta, d$conflict
    )
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      candidate = as.list(task$candidate), b = task$b,
      criteria = criteria, coef = fit$coef,
      marginal = d$marginal, beta = d$beta,
      suni = list(
        diagnostics = c(fit$details$suni2D$vector, suni_post),
        tau_profile = fit$details$suni2D$profile
      ),
      method_seconds = fit$seconds, errors = fit$errors,
      warnings = unique(warnings),
      seconds = proc.time()[["elapsed"]] - t0
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$candidate$id, task$b,
      conditionMessage(e))
  })
}

sensitivity_write_views <- function(summary, memberships, out_dir) {
  key_criteria <- c(
    "rpe", "rel_sse", "support", "fp", "tpr",
    "conflict_recovery", "opposing_nulls"
  )
  key <- summary$method[summary$method$criterion %in% key_criteria, ]
  key <- merge(memberships, key, by = "id", all.x = TRUE, sort = FALSE)
  key <- key[order(
    match(key$sweep, c("snr", "n", "p", "support")),
    key$value, key$criterion, key$method
  ), ]
  write.csv(key, file.path(out_dir, "one_factor_method_summary.csv"),
    row.names = FALSE)

  paired <- summary$paired[
    summary$paired$criterion %in% c("rpe", "rel_sse", "fp"),
  ]
  critical <- stats::qt(0.975, pmax(paired$n_reps - 1, 1))
  paired$ci_low <- paired$mean_difference - critical * paired$se_difference
  paired$ci_high <- paired$mean_difference + critical * paired$se_difference
  paired$p_value <- ifelse(
    paired$se_difference > 0,
    2 * stats::pt(
      -abs(paired$mean_difference / paired$se_difference),
      pmax(paired$n_reps - 1, 1)
    ),
    ifelse(paired$mean_difference == 0, 1, 0)
  )
  paired_physical <- paired
  paired <- merge(memberships, paired, by = "id", all.x = TRUE,
    sort = FALSE)
  paired <- paired[order(
    match(paired$sweep, c("snr", "n", "p", "support")),
    paired$value, paired$criterion, paired$endpoint
  ), ]
  write.csv(paired, file.path(out_dir, "one_factor_paired_summary.csv"),
    row.names = FALSE)

  tau_keep <- c(
    "tau_strength", "negative_to_positive_penalty", "tau_at_weakest",
    "tau_at_strongest", "weak_tau_excess", "strong_tau_excess",
    "theta_negative_support", "theta_negative_conflict",
    "tau_grid_size", "tau_has_exact_zero",
    "large_tau_opposing_path_count", "tau_auto_max", "tau_large"
  )
  tau <- summary$tau[summary$tau$diagnostic %in% tau_keep, ]
  tau <- merge(memberships, tau, by = "id", all.x = TRUE, sort = FALSE)
  tau <- tau[order(
    match(tau$sweep, c("snr", "n", "p", "support")),
    tau$value, tau$diagnostic
  ), ]
  write.csv(tau, file.path(out_dir, "one_factor_tau_summary.csv"),
    row.names = FALSE)

  rpe_method <- summary$method[
    summary$method$criterion == "rpe",
    c("id", "method", "mean", "se")
  ]
  rpe_method <- reshape(
    rpe_method, idvar = "id", timevar = "method", direction = "wide"
  )
  rpe_paired <- paired_physical[paired_physical$criterion == "rpe",
    c(
      "id", "endpoint", "mean_difference", "se_difference",
      "ci_low", "ci_high", "p_value", "win_rate"
    )]
  rpe_paired <- reshape(
    rpe_paired, idvar = "id", timevar = "endpoint", direction = "wide"
  )
  rpe <- merge(memberships, rpe_method, by = "id", all.x = TRUE,
    sort = FALSE)
  rpe <- merge(rpe, rpe_paired, by = "id", all.x = TRUE, sort = FALSE)
  rpe <- rpe[order(
    match(rpe$sweep, c("snr", "n", "p", "support")), rpe$value
  ), ]
  write.csv(rpe, file.path(out_dir, "one_factor_rpe_summary.csv"),
    row.names = FALSE)
}

sensitivity_main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  reps <- eval(parse(text = if (length(args) >= 1L) args[1L] else "301:330"))
  ncores <- as.integer(if (length(args) >= 2L) args[2L] else "8")
  out_dir <- if (length(args) >= 3L) args[3L] else SENSITIVITY_DIR
  settings <- sensitivity_settings()
  memberships <- sensitivity_memberships(settings)

  dir.create(file.path(out_dir, "reps"), recursive = TRUE,
    showWarnings = FALSE)
  write.csv(settings, file.path(out_dir, "settings.csv"), row.names = FALSE)
  write.csv(memberships, file.path(out_dir, "memberships.csv"),
    row.names = FALSE)
  versions <- data.frame(
    component = c("R", "sulnet", "glmnet", "uniLasso"),
    version = c(
      paste(R.version$major, R.version$minor, sep = "."),
      as.character(utils::packageVersion("sulnet")),
      as.character(utils::packageVersion("glmnet")),
      as.character(utils::packageVersion("uniLasso"))
    )
  )
  write.csv(versions, file.path(out_dir, "versions.csv"), row.names = FALSE)

  tasks <- unlist(lapply(seq_len(nrow(settings)), function(i) {
    lapply(reps, function(b) list(
      candidate = settings[i, , drop = FALSE], b = as.integer(b),
      file = sensitivity_rep_file(out_dir, settings$id[i], b)
    ))
  }), recursive = FALSE)
  tasks <- Filter(function(task) !file.exists(task$file), tasks)
  message(sprintf(
    "sensitivity: %d settings, %d replicates, %d tasks to run",
    nrow(settings), length(reps), length(tasks)
  ))
  if (length(tasks)) {
    if (ncores <= 1L) {
      status <- lapply(tasks, sensitivity_run_task)
    } else {
      cl <- parallel::makeCluster(ncores,
        outfile = file.path(out_dir, "workers.log"))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      root <- normalizePath(getwd(), winslash = "/")
      script <- normalizePath(SENSITIVITY_WORKER_SCRIPT, winslash = "/")
      parallel::clusterCall(cl, function(root, script) {
        setwd(root)
        source(script)
        NULL
      }, root, script)
      status <- parallel::parLapplyLB(cl, tasks, sensitivity_run_task)
    }
    status <- unlist(status)
    bad <- status[!status %in% c("ok", "skipped")]
    message(sprintf("finished: %d ok, %d skipped, %d failed",
      sum(status == "ok"), sum(status == "skipped"), length(bad)))
    if (length(bad)) message(paste(bad, collapse = "\n"))
  }
  summary <- search_summarize(out_dir, settings)
  sensitivity_write_views(summary, memberships, out_dir)
  print(summary$rank, row.names = FALSE)
}

if (sys.nframe() == 0L) sensitivity_main()
