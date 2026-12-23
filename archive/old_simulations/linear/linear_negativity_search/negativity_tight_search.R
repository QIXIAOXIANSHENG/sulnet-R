## Solver-controlled search for designs where an interior suni2D negativity
## penalty improves on exact tau = 0 and on tightly fitted standalone
## adaptive-lasso and non-LOO uniLasso benchmarks.
##
## Usage from the package root:
##   Rscript inst/simulation/linear_negativity_search/negativity_tight_search.R \
##     tight_screen 1:4 8
##   Rscript inst/simulation/linear_negativity_search/negativity_tight_search.R \
##     tight_confirm 101:130 8 candidate_id

source(file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_penalty_search.R"
))

TIGHT_EPS <- 1e-12
TIGHT_MAXIT <- 100000000L
TIGHT_NTAU_AUTO <- 10L
TIGHT_WORKER_SCRIPT <- file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_tight_search.R"
)

search_candidates <- function() {
  dense <- function(support, negative_magnitude, n = 300L, p = 1000L,
                    snr = 10000, rho = 0.5, conflicts = 1L) {
    id <- sprintf(
      "tight_dense_s%d_c%d_m%s_n%d_p%d_snr%s_r%s",
      support, conflicts, format_snr_id(negative_magnitude), n, p,
      format_snr_id(snr), gsub("[.]", "p", format(rho, trim = TRUE))
    )
    data.frame(
      id = id, family = "dense", n = as.integer(n), p = as.integer(p),
      snr = snr, rho = rho, block_size = as.integer(p),
      active_blocks = 1L, active_per_block = as.integer(support),
      conflict_blocks = as.integer(conflicts),
      negative_magnitude = negative_magnitude,
      beta_magnitude = NA_real_, sigma = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, list(
    ## Faster medium-dimensional anchors.
    dense(40L, 2, n = 200L, p = 500L, snr = 1000),
    dense(60L, 1, n = 200L, p = 500L, snr = 3000),
    dense(60L, 2, n = 200L, p = 500L, snr = 3000),
    dense(80L, 2, n = 200L, p = 500L, snr = 10000),

    ## Support and negative-magnitude scans around the earlier s=60/s=100
    ## findings at model-4-level SNR.
    dense(60L, 1),
    dense(60L, 2),
    dense(80L, 1),
    dense(80L, 2),
    dense(100L, 1),
    dense(100L, 2),
    dense(100L, 3),
    dense(120L, 2),

    ## Lower-SNR, correlation, sample-size, and multiple-conflict checks.
    dense(80L, 2, snr = 3000),
    dense(100L, 2, rho = 0.3),
    dense(100L, 2, rho = 0.7),
    dense(100L, 2, conflicts = 2L),
    dense(100L, 2, n = 400L)
  ))
}

tight_ada_path <- function(x, y, b, lambda = NULL) {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet::glmnet(
      xs, y, standardize = FALSE,
      lambda.min.ratio = ADA_LMR_MATCHED,
      nlambda = ADA_NLAMBDA_MATCHED,
      thresh = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
  } else {
    glmnet::glmnet(
      xs, y, standardize = FALSE, lambda = lambda,
      thresh = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
  }
  list(fit = fit, keep = keep, scale = scale)
}

tight_ada_predict <- function(fit, newx, s) {
  xs <- newx[, fit$keep, drop = FALSE] *
    rep(fit$scale, each = nrow(newx))
  if (length(fit$keep) < 2L) xs <- cbind(xs, 0)
  predict(fit$fit, xs, s = s)
}

tight_ada_coef <- function(fit, s, p) {
  value <- as.numeric(coef(fit$fit, s = s))
  beta <- double(p)
  if (length(fit$keep)) {
    beta[fit$keep] <- value[1L + seq_along(fit$keep)] * fit$scale
  }
  c(value[1L], beta)
}

tight_ada_cv <- function(x, y, foldid, b, lambda = NULL) {
  p <- ncol(x)
  if (all(b == 0)) {
    return(list(
      coef = c(mean(y), double(p)), lambda = Inf,
      cvm = var(y), cvsd = NA_real_, cvm_path = var(y)
    ))
  }
  full <- tight_ada_path(x, y, b, lambda)
  lambda <- full$fit$lambda
  nfolds <- max(foldid)
  cvraw <- matrix(NA_real_, nfolds, length(lambda))
  for (k in seq_len(nfolds)) {
    training <- foldid != k
    bk <- search_first_uni(
      x[training, , drop = FALSE], y[training],
      as.integer(factor(foldid[training]))
    )
    prediction <- if (all(bk == 0)) {
      matrix(mean(y[training]), sum(!training), length(lambda))
    } else {
      tight_ada_predict(
        tight_ada_path(
          x[training, , drop = FALSE], y[training], bk, lambda
        ),
        x[!training, , drop = FALSE], lambda
      )
    }
    cvraw[k, ] <- colMeans((y[!training] - prediction)^2)
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(
    colSums(nk * sweep(cvraw, 2L, cvm)^2) /
      sum(nk) / (nfolds - 1L)
  )
  selected <- which.min(cvm)
  list(
    coef = tight_ada_coef(full, lambda[selected], p),
    lambda = lambda[selected], cvm = cvm[selected],
    cvsd = cvsd[selected], cvm_path = cvm
  )
}

tight_endpoint_row <- function(cvfit, tau_value) {
  it <- which.min(abs(cvfit$tau - tau_value))
  loss <- cvfit$cvm[it, ]
  if (all(is.na(loss))) stop("endpoint tau row has no computed cells")
  iz <- which.min(replace(loss, is.na(loss), Inf))
  list(
    coef = as.numeric(coef(
      cvfit$suni2D.fit,
      penalty1 = cvfit$zeta[iz], penalty2 = cvfit$tau[it]
    )[[1L]]),
    zeta = cvfit$zeta[iz], tau = cvfit$tau[it], cvm = loss[iz],
    zeta_rank = iz, tau_rank = it
  )
}

search_fit_methods <- function(d) {
  p <- ncol(d$x)
  method_names <- c(
    "suni2D", "suni_tau0", "uniLasso", "uniLasso_suni_grid",
    "adalasso_uni", "adalasso_uni_suni_grid"
  )
  seconds <- setNames(rep(NA_real_, length(method_names)), method_names)
  errors <- setNames(rep(NA_character_, length(method_names)), method_names)
  fits <- list()
  timed <- function(name, expr) {
    start <- proc.time()[["elapsed"]]
    answer <- tryCatch(force(expr), error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      list(coef = rep(NA_real_, p + 1L), detail = NULL)
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - start
    answer
  }
  control <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(
    fdev = control$fdev, devmax = control$devmax
  ), add = TRUE)

  suni <- timed("suni2D", {
    pilot <- sulnet::suni2D(
      d$x, d$y, method = "zeta_tau", standardize = FALSE,
      lambda.factor = SULNET_LMR, ntau = TIGHT_NTAU_AUTO,
      eps = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
    tau_grid <- unique(c(pilot$tau, 0))
    cvfit <- sulnet::cv.suni2D(
      d$x, d$y, foldid = d$foldid, method = "zeta_tau",
      standardize = FALSE, zeta = pilot$zeta, tau = tau_grid,
      eps = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
    tau0 <- tight_endpoint_row(cvfit, 0)
    diagnostic <- matched_suni_diagnostics(cvfit, d$sigma)
    diagnostic$vector <- c(
      diagnostic$vector,
      tau_grid_size = length(cvfit$tau),
      tau_has_exact_zero = as.numeric(any(cvfit$tau == 0)),
      tau0_selected_zeta = tau0$zeta,
      tau0_cvm = tau0$cvm / d$sigma^2
    )
    list(
      global = list(
        coef = as.numeric(coef(cvfit, s = "cv.min")[[1L]]),
        detail = c(
          diagnostic, list(univariate = cvfit$suni2D.fit$beta)
        )
      ),
      tau0 = tau0, zeta = cvfit$zeta, cvm = cvfit$cvm,
      tau0_index = which.min(abs(cvfit$tau))
    )
  })

  if (is.null(suni$global)) {
    fits$suni2D <- suni
    fits$suni_tau0 <- list(
      coef = rep(NA_real_, p + 1L), detail = NULL
    )
    errors[["suni_tau0"]] <- errors[["suni2D"]]
  } else {
    fits$suni2D <- suni$global
    fits$suni_tau0 <- list(
      coef = suni$tau0$coef,
      detail = suni$tau0[c("zeta", "tau", "cvm")]
    )
    seconds[["suni_tau0"]] <- 0
  }

  fits$uniLasso <- timed("uniLasso", {
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      standardize = FALSE, lambda.min.ratio = GLMNET_LMR_MATCHED,
      thresh = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")),
      detail = list(lambda = cvfit$lambda.min)
    )
  })
  fits$uniLasso_suni_grid <- timed("uniLasso_suni_grid", {
    if (is.null(suni$zeta)) stop("suni grid unavailable")
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      standardize = FALSE, lambda = suni$zeta,
      thresh = TIGHT_EPS, maxit = TIGHT_MAXIT
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")),
      detail = list(lambda = cvfit$lambda.min)
    )
  })

  first <- search_first_uni(d$x, d$y, d$foldid)
  fits$adalasso_uni <- timed("adalasso_uni", {
    fit <- tight_ada_cv(d$x, d$y, d$foldid, first)
    list(
      coef = fit$coef,
      detail = fit[c("lambda", "cvm", "cvsd")]
    )
  })
  fits$adalasso_uni_suni_grid <- timed("adalasso_uni_suni_grid", {
    if (is.null(suni$zeta)) stop("suni grid unavailable")
    fit <- tight_ada_cv(d$x, d$y, d$foldid, first, suni$zeta)
    list(
      coef = fit$coef,
      detail = fit[c("lambda", "cvm", "cvsd", "cvm_path")]
    )
  })

  if (!is.null(fits$suni2D$detail$vector)) {
    same <- fits$adalasso_uni_suni_grid$detail
    fits$suni2D$detail$vector <- c(
      fits$suni2D$detail$vector,
      tau0_same_grid_cvm_max_abs_diff = max(abs(
        suni$cvm[suni$tau0_index, ] - same$cvm_path
      ), na.rm = TRUE),
      tau0_same_grid_coef_max_abs_diff = max(abs(
        fits$suni_tau0$coef - fits$adalasso_uni_suni_grid$coef
      )),
      tau0_same_grid_selected_penalty_ratio =
        fits$suni_tau0$detail$zeta / same$lambda
    )
  }

  fits <- fits[method_names]
  coefficient <- do.call(cbind, lapply(fits, `[[`, "coef"))
  colnames(coefficient) <- method_names
  list(
    coef = coefficient, details = lapply(fits, `[[`, "detail"),
    seconds = seconds, errors = errors
  )
}

tight_write_comparisons <- function(out_dir, candidates) {
  files <- list.files(file.path(out_dir, "reps"), pattern = "[.]rds$",
    full.names = TRUE)
  saved <- lapply(files, readRDS)
  comparisons <- list(
    suni_vs_tau0 = c("suni2D", "suni_tau0"),
    suni_vs_adalasso = c("suni2D", "adalasso_uni"),
    suni_vs_unilasso = c("suni2D", "uniLasso"),
    tau0_vs_adalasso_same_grid = c(
      "suni_tau0", "adalasso_uni_suni_grid"
    )
  )
  rows <- list()
  rank_rows <- list()
  for (id in candidates$id) {
    result <- Filter(function(x) identical(x$candidate$id, id), saved)
    if (!length(result)) next
    for (comparison in names(comparisons)) {
      methods <- comparisons[[comparison]]
      for (criterion in colnames(result[[1L]]$criteria)) {
        value <- vapply(result, function(x) {
          x$criteria[methods[1L], criterion] -
            x$criteria[methods[2L], criterion]
        }, 0.0)
        summary <- search_mean_se(value)
        critical <- if (summary["n"] > 1L) {
          stats::qt(0.975, summary["n"] - 1L)
        } else {
          NA_real_
        }
        p_value <- if (summary["n"] > 1L && summary["se"] > 0) {
          2 * stats::pt(
            -abs(summary["mean"] / summary["se"]),
            summary["n"] - 1L
          )
        } else if (summary["mean"] == 0) {
          1
        } else {
          NA_real_
        }
        rows[[length(rows) + 1L]] <- data.frame(
          id = id, comparison = comparison, criterion = criterion,
          mean_difference = summary["mean"],
          se_difference = summary["se"], n_reps = summary["n"],
          ci_low = summary["mean"] - critical * summary["se"],
          ci_high = summary["mean"] + critical * summary["se"],
          p_value = p_value, win_rate = mean(value < 0, na.rm = TRUE)
        )
      }
    }
    difference <- function(name) {
      methods <- comparisons[[name]]
      value <- vapply(result, function(x) {
        x$criteria[methods[1L], "rpe"] -
          x$criteria[methods[2L], "rpe"]
      }, 0.0)
      search_mean_se(value)
    }
    d0 <- difference("suni_vs_tau0")
    da <- difference("suni_vs_adalasso")
    du <- difference("suni_vs_unilasso")
    diagnostic <- function(name) {
      mean(vapply(result, function(x) x$suni$diagnostics[[name]], 0.0))
    }
    p0 <- diagnostic("tau_at_weakest")
    ps <- diagnostic("tau_at_strongest")
    rank_rows[[length(rank_rows) + 1L]] <- data.frame(
      id = id,
      mean_difference_tau0 = d0["mean"], se_difference_tau0 = d0["se"],
      mean_difference_adalasso = da["mean"],
      se_difference_adalasso = da["se"],
      mean_difference_unilasso = du["mean"],
      se_difference_unilasso = du["se"],
      tau0_selection_rate = p0, strongest_tau_selection_rate = ps,
      interior_tau_selection_rate = 1 - p0 - ps,
      conformity_cvm_max_abs_diff = diagnostic(
        "tau0_same_grid_cvm_max_abs_diff"
      ),
      conformity_coef_max_abs_diff = diagnostic(
        "tau0_same_grid_coef_max_abs_diff"
      ),
      worst_rpe_difference = max(d0["mean"], da["mean"], du["mean"])
    )
  }
  pairwise <- merge(
    do.call(rbind, rows), candidates, by = "id", all.x = TRUE,
    sort = FALSE
  )
  rank <- merge(
    do.call(rbind, rank_rows), candidates, by = "id", all.x = TRUE,
    sort = FALSE
  )
  rank <- rank[order(rank$worst_rpe_difference), ]
  write.csv(pairwise, file.path(out_dir, "tight_pairwise_summary.csv"),
    row.names = FALSE)
  write.csv(rank, file.path(out_dir, "tight_candidate_rank.csv"),
    row.names = FALSE)
  invisible(rank)
}

tight_search_main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  phase <- if (length(args) >= 1L) args[1L] else "tight_screen"
  reps <- eval(parse(text = if (length(args) >= 2L) args[2L] else "1:4"))
  ncores <- as.integer(if (length(args) >= 3L) args[3L] else "1")
  requested <- if (length(args) >= 4L && nzchar(args[4L])) {
    strsplit(args[4L], ",", fixed = TRUE)[[1L]]
  } else {
    NULL
  }
  candidates <- search_candidates()
  if (!is.null(requested)) {
    missing <- setdiff(requested, candidates$id)
    if (length(missing)) stop(
      "unknown candidate ids: ", paste(missing, collapse = ", ")
    )
    candidates <- candidates[match(requested, candidates$id), , drop = FALSE]
  }
  out_dir <- file.path(SEARCH_DIR, "results", phase)
  dir.create(file.path(out_dir, "reps"), recursive = TRUE,
    showWarnings = FALSE)
  write.csv(candidates, file.path(out_dir, "candidates.csv"),
    row.names = FALSE)
  tasks <- unlist(lapply(seq_len(nrow(candidates)), function(i) {
    lapply(reps, function(b) list(
      candidate = candidates[i, , drop = FALSE], b = as.integer(b),
      file = search_rep_file(out_dir, candidates$id[i], b)
    ))
  }), recursive = FALSE)
  tasks <- Filter(function(task) !file.exists(task$file), tasks)
  message(sprintf(
    "%s: %d candidates, %d requested replicates, %d tasks to run",
    phase, nrow(candidates), length(reps), length(tasks)
  ))
  if (length(tasks)) {
    if (ncores <= 1L) {
      status <- lapply(tasks, search_run_task)
    } else {
      cluster <- parallel::makeCluster(ncores,
        outfile = file.path(out_dir, "workers.log"))
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      root <- normalizePath(getwd(), winslash = "/")
      script <- normalizePath(TIGHT_WORKER_SCRIPT, winslash = "/")
      parallel::clusterCall(cluster, function(root, script) {
        setwd(root)
        source(script)
        NULL
      }, root, script)
      status <- parallel::parLapplyLB(cluster, tasks, search_run_task)
    }
    status <- unlist(status)
    bad <- status[!status %in% c("ok", "skipped")]
    message(sprintf(
      "finished: %d ok, %d skipped, %d failed",
      sum(status == "ok"), sum(status == "skipped"), length(bad)
    ))
    if (length(bad)) message(paste(bad, collapse = "\n"))
  }
  summary <- search_summarize(out_dir, candidates)
  rank <- tight_write_comparisons(out_dir, candidates)
  print(rank, row.names = FALSE)
}

if (sys.nframe() == 0L) tight_search_main()
