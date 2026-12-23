## Three-tau endpoint audit on the exact seeds used by sensitivity_30.
##
## The suni2D grid contains only:
##   1. tau_large = 1e4 * automatic tau_max;
##   2. tau_mid   = the log midpoint of the automatic tau range;
##   3. tau = 0 exactly.
##
## In addition to the original standalone benchmarks, this script fits each
## benchmark on the exact suni zeta grid.  Those same-grid controls separate
## mathematical endpoint equivalence from differences caused by tuning grids.
##
## From the package root:
##   Rscript inst/simulation/linear_negativity_search/negativity_sensitivity_tau3_seed301_30.R \
##     301:330 8

source(file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_sensitivity_tau_endpoints_30.R"
))

TAU_LARGE_MULTIPLIER <- 1e4
SENSITIVITY_DIR <- file.path(
  "inst", "simulation", "linear_negativity_search", "results",
  "sensitivity_tau3_seed301_30"
)
SENSITIVITY_WORKER_SCRIPT <- file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_sensitivity_tau3_seed301_30.R"
)

endpoint_ada_cv_grid <- function(x, y, foldid, b, lambda, first) {
  p <- ncol(x)
  if (all(b == 0)) {
    return(list(
      coef = c(mean(y), double(p)), lambda = Inf,
      cvm = var(y), cvsd = NA_real_
    ))
  }
  full <- matched_ada_path(x, y, b, lambda = lambda)
  nfolds <- max(foldid)
  cvraw <- matrix(NA_real_, nfolds, length(lambda))
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    inner <- as.integer(factor(foldid[tr]))
    bk <- first(x[tr, , drop = FALSE], y[tr], inner)
    pred <- if (all(bk == 0)) {
      matrix(mean(y[tr]), sum(!tr), length(lambda))
    } else {
      matched_ada_predict(
        matched_ada_path(
          x[tr, , drop = FALSE], y[tr], bk, lambda = lambda
        ),
        x[!tr, , drop = FALSE], lambda
      )
    }
    cvraw[k, ] <- colMeans((y[!tr] - pred)^2)
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(
    colSums(nk * sweep(cvraw, 2L, cvm)^2) /
      sum(nk) / (nfolds - 1L)
  )
  id <- which.min(cvm)
  list(
    coef = matched_ada_coef(full, lambda[id], p),
    lambda = lambda[id], cvm = cvm[id], cvsd = cvsd[id],
    cvm_path = cvm
  )
}

search_fit_methods <- function(d) {
  p <- ncol(d$x)
  method_names <- c(
    "suni2D", "suni_tau0", "suni_tau_mid", "suni_tau_large",
    "uniLasso", "uniLasso_suni_grid",
    "adalasso_uni", "adalasso_uni_suni_grid"
  )
  seconds <- setNames(rep(NA_real_, length(method_names)), method_names)
  errors <- setNames(rep(NA_character_, length(method_names)), method_names)
  fits <- list()
  timed <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    ans <- tryCatch(force(expr), error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      list(coef = rep(NA_real_, p + 1L), detail = NULL)
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    ans
  }
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(
    fdev = ctrl$fdev, devmax = ctrl$devmax
  ), add = TRUE)

  suni_bundle <- timed("suni2D", {
    ## Requesting only three automatic tau values keeps even the grid-building
    ## pilot small.  Its middle value is retained for the final three-row CV.
    pilot <- sulnet::suni2D(
      d$x, d$y, method = "zeta_tau", standardize = FALSE,
      lambda.factor = SULNET_LMR, ntau = 3L
    )
    tau_auto_max <- max(pilot$tau)
    tau_mid <- pilot$tau[2L]
    tau_large <- TAU_LARGE_MULTIPLIER * tau_auto_max
    tau_grid <- c(tau_large, tau_mid, 0)
    cvfit <- sulnet::cv.suni2D(
      d$x, d$y, foldid = d$foldid, method = "zeta_tau",
      standardize = FALSE, zeta = pilot$zeta, tau = tau_grid
    )
    global_coef <- as.numeric(coef(cvfit, s = "cv.min")[[1L]])
    tau0 <- endpoint_row_fit(cvfit, 0)
    middle <- endpoint_row_fit(cvfit, tau_mid)
    strict <- endpoint_row_fit(cvfit, tau_large)

    large_path <- as.matrix(coef(
      cvfit$suni2D.fit, penalty1 = cvfit$zeta, penalty2 = tau_large
    )[[1L]])[-1L, , drop = FALSE]
    signed_path <- large_path * cvfit$suni2D.fit$beta
    scale <- max(1, abs(signed_path))
    large_opposing <- sum(
      signed_path < -sqrt(.Machine$double.eps) * scale
    )

    diagnostic <- matched_suni_diagnostics(cvfit, d$sigma)
    diagnostic$vector <- c(
      diagnostic$vector,
      tau_grid_size = length(cvfit$tau),
      tau_auto_max = tau_auto_max,
      tau_mid = tau_mid,
      tau_large = tau_large,
      tau_has_exact_zero = as.numeric(any(cvfit$tau == 0)),
      large_tau_opposing_path_count = large_opposing,
      tau0_selected_zeta = tau0$zeta,
      tau0_cvm = tau0$cvm / d$sigma^2,
      mid_selected_zeta = middle$zeta,
      mid_cvm = middle$cvm / d$sigma^2,
      large_tau_selected_zeta = strict$zeta,
      large_tau_cvm = strict$cvm / d$sigma^2
    )
    list(
      global = list(
        coef = global_coef,
        detail = c(diagnostic, list(univariate = cvfit$suni2D.fit$beta))
      ),
      tau0 = tau0, middle = middle, strict = strict,
      zeta = cvfit$zeta, cvm = cvfit$cvm
    )
  })

  if (is.null(suni_bundle$global)) {
    fits$suni2D <- suni_bundle
    empty <- list(coef = rep(NA_real_, p + 1L), detail = NULL)
    fits$suni_tau0 <- empty
    fits$suni_tau_mid <- empty
    fits$suni_tau_large <- empty
    errors[c("suni_tau0", "suni_tau_mid", "suni_tau_large")] <-
      errors[["suni2D"]]
  } else {
    fits$suni2D <- suni_bundle$global
    fits$suni_tau0 <- list(
      coef = suni_bundle$tau0$coef,
      detail = suni_bundle$tau0[c("zeta", "tau", "cvm")]
    )
    fits$suni_tau_mid <- list(
      coef = suni_bundle$middle$coef,
      detail = suni_bundle$middle[c("zeta", "tau", "cvm")]
    )
    fits$suni_tau_large <- list(
      coef = suni_bundle$strict$coef,
      detail = suni_bundle$strict[c("zeta", "tau", "cvm")]
    )
    seconds[c("suni_tau0", "suni_tau_mid", "suni_tau_large")] <- 0
  }

  fits$uniLasso <- timed("uniLasso", {
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")),
      detail = list(lambda = cvfit$lambda.min)
    )
  })
  fits$uniLasso_suni_grid <- timed("uniLasso_suni_grid", {
    if (is.null(suni_bundle$zeta)) stop("suni grid unavailable")
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      standardize = FALSE, lambda = suni_bundle$zeta
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")),
      detail = list(lambda = cvfit$lambda.min)
    )
  })

  first_uni <- search_first_uni(d$x, d$y, d$foldid)
  fits$adalasso_uni <- timed("adalasso_uni", {
    afit <- matched_ada_cv(
      d$x, d$y, d$foldid, first_uni, search_first_uni, s = "min"
    )
    list(
      coef = afit$coef,
      detail = afit[c("lambda", "cvm", "cvsd")]
    )
  })
  fits$adalasso_uni_suni_grid <- timed("adalasso_uni_suni_grid", {
    if (is.null(suni_bundle$zeta)) stop("suni grid unavailable")
    afit <- endpoint_ada_cv_grid(
      d$x, d$y, d$foldid, first_uni, suni_bundle$zeta,
      search_first_uni
    )
    list(
      coef = afit$coef,
      detail = afit[c("lambda", "cvm", "cvsd", "cvm_path")]
    )
  })

  if (!is.null(fits$suni2D$detail$vector)) {
    same_ada <- fits$adalasso_uni_suni_grid$detail
    same_uni <- fits$uniLasso_suni_grid$detail
    fits$suni2D$detail$vector <- c(
      fits$suni2D$detail$vector,
      adalasso_selected_lambda = fits$adalasso_uni$detail$lambda,
      adalasso_same_grid_selected_lambda = same_ada$lambda,
      unilasso_selected_lambda = fits$uniLasso$detail$lambda,
      unilasso_same_grid_selected_lambda = same_uni$lambda,
      tau0_same_grid_cvm_max_abs_diff = max(abs(
        suni_bundle$cvm[3L, ] - same_ada$cvm_path
      )),
      tau0_same_grid_coef_max_abs_diff = max(abs(
        fits$suni_tau0$coef - fits$adalasso_uni_suni_grid$coef
      )),
      large_same_grid_coef_max_abs_diff = max(abs(
        fits$suni_tau_large$coef - fits$uniLasso_suni_grid$coef
      ))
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

endpoint_write_linkage <- function(out_dir, settings) {
  files <- list.files(file.path(out_dir, "reps"), pattern = "[.]rds$",
    full.names = TRUE)
  saved <- lapply(files, readRDS)
  comparisons <- list(
    global_vs_tau0 = c("suni2D", "suni_tau0"),
    global_vs_mid = c("suni2D", "suni_tau_mid"),
    global_vs_large_tau = c("suni2D", "suni_tau_large"),
    tau0_vs_adalasso = c("suni_tau0", "adalasso_uni"),
    tau0_vs_adalasso_same_grid = c(
      "suni_tau0", "adalasso_uni_suni_grid"
    ),
    large_tau_vs_unilasso = c("suni_tau_large", "uniLasso"),
    large_tau_vs_unilasso_same_grid = c(
      "suni_tau_large", "uniLasso_suni_grid"
    )
  )
  rows <- list()
  coef_rows <- list()
  for (id in settings$id) {
    z <- Filter(function(x) identical(x$candidate$id, id), saved)
    if (!length(z)) next
    criteria <- colnames(z[[1L]]$criteria)
    for (comparison in names(comparisons)) {
      methods <- comparisons[[comparison]]
      for (criterion in criteria) {
        value <- vapply(z, function(x) {
          x$criteria[methods[1L], criterion] -
            x$criteria[methods[2L], criterion]
        }, 0.0)
        s <- endpoint_mean_se(value)
        rows[[length(rows) + 1L]] <- data.frame(
          id = id, comparison = comparison, criterion = criterion,
          mean_difference = s["mean"], se_difference = s["se"],
          max_abs_difference = s["max_abs"], n_reps = s["n"]
        )
      }
      value <- vapply(z, function(x) {
        max(abs(x$coef[, methods[1L]] - x$coef[, methods[2L]]))
      }, 0.0)
      s <- endpoint_mean_se(value)
      coef_rows[[length(coef_rows) + 1L]] <- data.frame(
        id = id, comparison = comparison,
        mean_max_abs_coef_difference = s["mean"],
        se_max_abs_coef_difference = s["se"],
        maximum_coef_difference = s["max_abs"], n_reps = s["n"]
      )
    }
  }
  linkage <- merge(
    do.call(rbind, rows), settings, by = "id", all.x = TRUE, sort = FALSE
  )
  coefficient <- merge(
    do.call(rbind, coef_rows), settings, by = "id", all.x = TRUE,
    sort = FALSE
  )
  write.csv(linkage, file.path(out_dir, "endpoint_linkage_summary.csv"),
    row.names = FALSE)
  write.csv(coefficient,
    file.path(out_dir, "endpoint_coefficient_linkage.csv"),
    row.names = FALSE)
}

endpoint_tight_fixed_audit <- function(out_dir) {
  candidate <- sensitivity_dense_row(n = 150L)
  b <- 301L
  saved_file <- sensitivity_rep_file(out_dir, candidate$id, b)
  if (!file.exists(saved_file)) return(invisible(NULL))
  saved <- readRDS(saved_file)
  diagnostic <- saved$suni$diagnostics
  d <- sensitivity_draw_data(candidate, b)
  first <- search_first_uni(d$x, d$y, d$foldid)
  keep <- which(first != 0)
  scale <- abs(first[keep])

  rebuild_adaptive <- function(fit, zeta) {
    value <- as.numeric(coef(fit, s = zeta))
    out <- double(ncol(d$x) + 1L)
    out[1L] <- value[1L]
    out[1L + keep] <- value[1L + seq_along(keep)] * scale
    out
  }

  zeta0 <- unname(diagnostic["tau0_selected_zeta"])
  suni0 <- sulnet::suni2D(
    d$x, d$y, method = "zeta_tau", standardize = FALSE,
    zeta = zeta0, tau = 0, eps = 1e-12, maxit = 100000000L
  )
  coef_suni0 <- as.numeric(coef(
    suni0, penalty1 = zeta0, penalty2 = 0
  )[[1L]])
  xs <- d$x[, keep, drop = FALSE] * rep(scale, each = nrow(d$x))
  ada0 <- glmnet::glmnet(
    xs, d$y, standardize = FALSE, lambda = zeta0,
    thresh = 1e-12, maxit = 100000000L
  )
  coef_ada0 <- rebuild_adaptive(ada0, zeta0)

  zeta_large <- unname(diagnostic["large_tau_selected_zeta"])
  tau_large <- unname(diagnostic["tau_large"])
  suni_large <- sulnet::suni2D(
    d$x, d$y, method = "zeta_tau", standardize = FALSE,
    zeta = zeta_large, tau = tau_large,
    eps = 1e-12, maxit = 100000000L
  )
  coef_suni_large <- as.numeric(coef(
    suni_large, penalty1 = zeta_large, penalty2 = tau_large
  )[[1L]])
  beta0 <- mean(d$y) - colMeans(d$x) * first
  transformed <- d$x * rep(first, each = nrow(d$x)) +
    rep(beta0, each = nrow(d$x))
  uni_large <- glmnet::glmnet(
    transformed, d$y, lower.limits = 0, standardize = FALSE,
    lambda = zeta_large, thresh = 1e-12, maxit = 100000000L
  )
  value <- as.numeric(coef(uni_large, s = zeta_large))
  coef_uni_large <- c(
    value[1L] + sum(beta0 * value[-1L]), first * value[-1L]
  )

  coefficient <- cbind(
    suni_tau0_tight = coef_suni0,
    adalasso_tight = coef_ada0,
    suni_large_tight = coef_suni_large,
    unilasso_tight = coef_uni_large
  )
  criterion <- search_evaluate(coefficient, candidate, d)
  audit <- rbind(
    data.frame(
      id = candidate$id, replicate = b,
      comparison = "tau0_vs_adalasso", zeta = zeta0, tau = 0,
      suni_rpe = criterion["suni_tau0_tight", "rpe"],
      benchmark_rpe = criterion["adalasso_tight", "rpe"],
      max_abs_coef_difference = max(abs(coef_suni0 - coef_ada0)),
      suni_support = criterion["suni_tau0_tight", "support"],
      benchmark_support = criterion["adalasso_tight", "support"]
    ),
    data.frame(
      id = candidate$id, replicate = b,
      comparison = "large_tau_vs_unilasso",
      zeta = zeta_large, tau = tau_large,
      suni_rpe = criterion["suni_large_tight", "rpe"],
      benchmark_rpe = criterion["unilasso_tight", "rpe"],
      max_abs_coef_difference = max(abs(
        coef_suni_large - coef_uni_large
      )),
      suni_support = criterion["suni_large_tight", "support"],
      benchmark_support = criterion["unilasso_tight", "support"]
    )
  )
  audit$rpe_difference <- audit$suni_rpe - audit$benchmark_rpe
  write.csv(audit, file.path(out_dir, "tight_fixed_lambda_audit.csv"),
    row.names = FALSE)
  invisible(audit)
}

endpoint_tau3_main <- function() {
  sensitivity_main()
  endpoint_write_linkage(SENSITIVITY_DIR, sensitivity_settings())
  endpoint_tight_fixed_audit(SENSITIVITY_DIR)
}

if (sys.nframe() == 0L) endpoint_tau3_main()
