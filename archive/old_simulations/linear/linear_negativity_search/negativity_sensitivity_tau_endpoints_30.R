## Repeat the 30-replicate one-factor sensitivity scan with explicit endpoints
## on the suni2D tau path: exact tau = 0 and a finite strict-sign approximation
## tau = TAU_LARGE_MULTIPLIER * automatic tau_max.
##
## From the package root:
##   Rscript inst/simulation/linear_negativity_search/negativity_sensitivity_tau_endpoints_30.R \
##     401:430 8

source(file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_sensitivity_30.R"
))

TAU_LARGE_MULTIPLIER <- 1e4
SENSITIVITY_DIR <- file.path(
  "inst", "simulation", "linear_negativity_search", "results",
  "sensitivity_tau_endpoints_30"
)
SENSITIVITY_WORKER_SCRIPT <- file.path(
  "inst", "simulation", "linear_negativity_search",
  "negativity_sensitivity_tau_endpoints_30.R"
)

endpoint_row_fit <- function(cvfit, tau_value) {
  it <- which.min(abs(cvfit$tau - tau_value))
  loss <- cvfit$cvm[it, ]
  if (all(is.na(loss))) stop("endpoint tau row has no computed cells")
  iz <- which.min(replace(loss, is.na(loss), Inf))
  coefficient <- as.numeric(coef(
    cvfit$suni2D.fit,
    penalty1 = cvfit$zeta[iz], penalty2 = cvfit$tau[it]
  )[[1L]])
  list(
    coef = coefficient,
    zeta = cvfit$zeta[iz], tau = cvfit$tau[it], cvm = loss[iz],
    zeta_rank = iz, tau_rank = it
  )
}

search_fit_methods <- function(d) {
  p <- ncol(d$x)
  method_names <- c(
    "suni2D", "suni_tau0", "suni_tau_large",
    "uniLasso", "adalasso_uni"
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
    ## The pilot obtains the automatic, data-scaled grids. The CV fit reuses
    ## its zeta grid and augments tau without changing the 20 interior values.
    pilot <- sulnet::suni2D(
      d$x, d$y, method = "zeta_tau", standardize = FALSE,
      lambda.factor = SULNET_LMR
    )
    tau_auto_max <- max(pilot$tau)
    tau_large <- TAU_LARGE_MULTIPLIER * tau_auto_max
    tau_grid <- unique(c(tau_large, pilot$tau, 0))
    cvfit <- sulnet::cv.suni2D(
      d$x, d$y, foldid = d$foldid, method = "zeta_tau",
      standardize = FALSE, zeta = pilot$zeta, tau = tau_grid
    )
    global_coef <- as.numeric(coef(cvfit, s = "cv.min")[[1L]])
    tau0 <- endpoint_row_fit(cvfit, 0)
    strict <- endpoint_row_fit(cvfit, tau_large)

    ## Check every zeta at the large-tau row, not only its CV-selected zeta.
    large_path <- as.matrix(coef(
      cvfit$suni2D.fit, penalty1 = cvfit$zeta, penalty2 = tau_large
    )[[1L]])[-1L, , drop = FALSE]
    signed_path <- large_path * cvfit$suni2D.fit$beta
    scale <- max(1, abs(signed_path))
    large_opposing <- sum(signed_path < -sqrt(.Machine$double.eps) * scale)

    diagnostic <- matched_suni_diagnostics(cvfit, d$sigma)
    diagnostic$vector <- c(
      diagnostic$vector,
      tau_grid_size = length(cvfit$tau),
      tau_auto_max = tau_auto_max,
      tau_large = tau_large,
      tau_has_exact_zero = as.numeric(any(cvfit$tau == 0)),
      large_tau_opposing_path_count = large_opposing,
      tau0_selected_zeta = tau0$zeta,
      tau0_cvm = tau0$cvm / d$sigma^2,
      large_tau_selected_zeta = strict$zeta,
      large_tau_cvm = strict$cvm / d$sigma^2
    )
    list(
      global = list(
        coef = global_coef,
        detail = c(
          diagnostic,
          list(univariate = cvfit$suni2D.fit$beta)
        )
      ),
      tau0 = tau0,
      strict = strict
    )
  })

  if (is.null(suni_bundle$global)) {
    ## timed() returned the generic failure object.
    fits$suni2D <- suni_bundle
    fits$suni_tau0 <- list(
      coef = rep(NA_real_, p + 1L), detail = NULL
    )
    fits$suni_tau_large <- fits$suni_tau0
    errors[c("suni_tau0", "suni_tau_large")] <- errors[["suni2D"]]
  } else {
    fits$suni2D <- suni_bundle$global
    fits$suni_tau0 <- list(
      coef = suni_bundle$tau0$coef,
      detail = suni_bundle$tau0[c("zeta", "tau", "cvm")]
    )
    fits$suni_tau_large <- list(
      coef = suni_bundle$strict$coef,
      detail = suni_bundle$strict[c("zeta", "tau", "cvm")]
    )
    seconds[c("suni_tau0", "suni_tau_large")] <- 0
  }

  fits$uniLasso <- timed("uniLasso", {
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")), detail = NULL
    )
  })
  fits$adalasso_uni <- timed("adalasso_uni", {
    b <- search_first_uni(d$x, d$y, d$foldid)
    afit <- matched_ada_cv(
      d$x, d$y, d$foldid, b, search_first_uni, s = "min"
    )
    list(
      coef = afit$coef, detail = afit[c("lambda", "cvm", "cvsd")]
    )
  })
  fits <- fits[method_names]
  coef <- do.call(cbind, lapply(fits, `[[`, "coef"))
  colnames(coef) <- method_names
  list(
    coef = coef, details = lapply(fits, `[[`, "detail"),
    seconds = seconds, errors = errors
  )
}

endpoint_mean_se <- function(x) {
  ok <- is.finite(x)
  n <- sum(ok)
  c(
    mean = if (n) mean(x[ok]) else NA_real_,
    se = if (n > 1L) stats::sd(x[ok]) / sqrt(n) else NA_real_,
    max_abs = if (n) max(abs(x[ok])) else NA_real_, n = n
  )
}

endpoint_write_linkage <- function(out_dir, settings) {
  files <- list.files(file.path(out_dir, "reps"), pattern = "[.]rds$",
    full.names = TRUE)
  saved <- lapply(files, readRDS)
  comparisons <- list(
    global_vs_tau0 = c("suni2D", "suni_tau0"),
    global_vs_large_tau = c("suni2D", "suni_tau_large"),
    tau0_vs_adalasso = c("suni_tau0", "adalasso_uni"),
    large_tau_vs_unilasso = c("suni_tau_large", "uniLasso")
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
        max(abs(
          x$coef[, methods[1L]] - x$coef[, methods[2L]]
        ))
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

endpoint_main <- function() {
  sensitivity_main()
  endpoint_write_linkage(SENSITIVITY_DIR, sensitivity_settings())
}

if (sys.nframe() == 0L) endpoint_main()
