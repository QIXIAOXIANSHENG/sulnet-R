## Designs, data and fitting for the SNR / n / p sensitivity study of the
## tuned linear simulation (inst/simulation/linear_tuned). See README.md.
##
## Sourced by sensitivity_simulation.R (master and workers) and
## summarize_sensitivity.R, after inst/simulation/compare_linear.R
## (eval_criteria, ada_cv, GLMNET_LMR) and
## inst/simulation/linear_tuned/fit_methods_tuned.R (method_names_tuned,
## SUNI_LMR).

NTEST <- 1000L

draw_foldid <- function(n, nfolds = 10L) {
  sample(rep(seq_len(nfolds), length.out = n))
}

## m x q matrix whose rows are AR(1) with correlation rho between neighbors
ar1_x <- function(m, q, rho) {
  z <- matrix(rnorm(m * q), m, q)
  if (q > 1L) {
    for (j in 2:q) z[, j] <- rho * z[, j - 1L] + sqrt(1 - rho^2) * z[, j]
  }
  z
}

## The two designs of linear_tuned that the study varies.
##   gamma0  nonzero coefficients at scale c = 1 (they are x_1, x_2, ...)
##   Sigma0  covariance of the signal covariates
##   gen     gen(m, p) draws an m x p design; the first p' < p columns of
##           gen(m, p) have the distribution of gen(m, p')
##   k_grid  SNR = 2^k SNR0, by coefficient scale c = 2^(k / 2)
designs <- list(
  ## linear_tuned model 1 (Huang, Ma & Zhang 2008): AR(1) rho = 0.5 among the
  ## 15 signals and among the noise covariates, signals independent of noise.
  ## All marginal slopes have the sign of the coefficient: no sign conflict.
  "1" = list(
    label = "Model 1: no sign conflict",
    n0 = 100L, p0 = 200L, sigma = 1.5,
    gamma0 = c(rep(2.5, 5), rep(1.5, 5), rep(0.5, 5)),
    Sigma0 = 0.5^abs(outer(1:15, 1:15, "-")),
    n_grid = c(50L, 75L, 100L, 150L, 200L, 300L, 400L),
    p_grid = c(50L, 100L, 200L, 400L, 800L, 1600L),
    k_grid = -6:1,
    gen = function(m, p) cbind(ar1_x(m, 15L, 0.5), ar1_x(m, p - 15L, 0.5))
  ),
  ## linear_tuned model 6: 3 blocks of 4 equicorrelated (rho = 0.5) signals
  ## with coefficients (1, 1, 1, -1); the other covariates are independent.
  ## The -1 has marginal slope -1 + 0.5 * 3 = +0.5: a sign conflict.
  "6" = list(
    label = "Model 6: sign conflict",
    n0 = 200L, p0 = 500L, sigma = 2,
    gamma0 = rep(c(1, 1, 1, -1), 3),
    Sigma0 = kronecker(diag(3), matrix(0.5, 4, 4) + diag(0.5, 4)),
    n_grid = c(100L, 150L, 200L, 300L, 400L, 600L, 800L),
    p_grid = c(50L, 100L, 250L, 500L, 1000L, 2000L),
    k_grid = -4:3,
    gen = function(m, p) {
      z <- matrix(rnorm(m * p), m, p)
      for (g in 0:2) {
        idx <- 4L * g + 1:4
        z[, idx] <- sqrt(0.5) * rnorm(m) + sqrt(0.5) * z[, idx]
      }
      z
    }
  )
)

snr0 <- function(model) {
  d <- designs[[as.character(model)]]
  drop(crossprod(d$gamma0, d$Sigma0 %*% d$gamma0)) / d$sigma^2
}

## One row per (sweep, setting). The baseline (n0, p0, k = 0) is a setting of
## every sweep; its id, and so its replicate files, are shared.
setting_table <- function(model) {
  d <- designs[[as.character(model)]]
  rows <- rbind(
    data.frame(sweep = "snr", n = d$n0, p = d$p0, k = d$k_grid),
    data.frame(sweep = "n", n = d$n_grid, p = d$p0, k = 0L),
    data.frame(sweep = "p", n = d$n0, p = d$p_grid, k = 0L)
  )
  rows$model <- as.integer(model)
  rows$scale <- 2^(rows$k / 2)
  rows$snr <- snr0(model) * 2^rows$k
  rows$id <- sprintf("m%d_n%d_p%d_k%d", rows$model, rows$n, rows$p, rows$k)
  rows[c("model", "sweep", "n", "p", "k", "scale", "snr", "id")]
}

## Replicate b of a model: one master data set, from seed b, at the largest n
## and p of the model's grids. Every setting takes the first n rows and first
## p columns, so the settings of a replicate share their random numbers.
master_data <- function(model, b) {
  d <- designs[[as.character(model)]]
  n_all <- sort(unique(c(d$n_grid, d$n0)))
  p_max <- max(d$p_grid, d$p0)
  set.seed(b)
  x <- d$gen(max(n_all), p_max)
  xtest <- d$gen(NTEST, p_max)
  eps <- rnorm(max(n_all))
  folds <- lapply(n_all, draw_foldid)
  names(folds) <- n_all
  list(x = x, xtest = xtest, eps = eps, folds = folds)
}

setting_data <- function(model, b, n, p, scale) {
  d <- designs[[as.character(model)]]
  m <- master_data(model, b)
  x <- m$x[seq_len(n), seq_len(p), drop = FALSE]
  gamma <- c(scale * d$gamma0, double(p - length(d$gamma0)))
  list(
    x = x, y = drop(x %*% gamma) + d$sigma * m$eps[seq_len(n)],
    xtest = m$xtest[, seq_len(p), drop = FALSE], gamma = gamma,
    sigma = d$sigma, foldid = m$folds[[as.character(n)]]
  )
}

## fit_methods_tuned() of linear_tuned/fit_methods_tuned.R, unchanged except
## that it also returns the elapsed seconds of each method. adalasso_lasso
## reuses the full-data lasso fit as its first stage, so its time leaves that
## fit out, as in fit_methods_tuned().
fit_methods_timed <- function(x, y, newx, foldid, s = c("min", "1se")) {
  s <- match.arg(s)
  s_glmnet <- paste0("lambda.", s)
  s_suni <- paste0("cv.", s)
  p <- ncol(x)
  ctrl <- glmnet.control()
  glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  na_fit <- list(coef = rep(NA_real_, p), pred = rep(NA_real_, nrow(newx)))
  seconds <- setNames(rep(NA_real_, length(method_names_tuned)),
    method_names_tuned)
  safely <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    out <- tryCatch(expr, error = function(e) {
      warning(name, " failed: ", conditionMessage(e), call. = FALSE)
      na_fit
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    out
  }
  suni_out <- function(method, std) {
    cvfit <- cv.suni2D(x, y, foldid = foldid, method = method,
      standardize = std, lambda.factor = SUNI_LMR)
    list(
      coef = as.numeric(coef(cvfit, s = s_suni)[[1]])[-1],
      pred = as.numeric(predict(cvfit, newx, s = s_suni)[[1]])
    )
  }
  glmnet_out <- function(cvfit) {
    list(
      coef = as.numeric(coef(cvfit, s = s_glmnet))[-1],
      pred = as.numeric(predict(cvfit, newx, s = s_glmnet))
    )
  }
  first_uni <- function(x, y, foldid) drop(cov(x, y)) / apply(x, 2, var)
  first_lasso <- function(x, y, foldid) {
    as.numeric(coef(
      cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR),
      s = s_glmnet
    ))[-1]
  }

  fits <- list()
  for (std in c(FALSE, TRUE)) {
    for (method in c("zeta_tau", "lambda_alpha", "sum_rate")) {
      name <- paste0("suni2D_", method, if (std) "_std")
      fits[[name]] <- safely(name, suni_out(method, std))
    }
  }
  fits$uniLasso <- safely("uniLasso", glmnet_out(cv.uniLasso(x, y,
    foldid = foldid, loo = FALSE, lambda.min.ratio = GLMNET_LMR)))
  fits$uniLasso_loo <- safely("uniLasso_loo", glmnet_out(cv.uniLasso(x, y,
    foldid = foldid, loo = TRUE, lambda.min.ratio = GLMNET_LMR)))
  fits$lasso <- safely("lasso", glmnet_out(
    cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR)
  ))
  fits$adalasso_uni <- safely("adalasso_uni", ada_cv(
    x, y, newx, foldid, first_uni(x, y, foldid), first_uni, s
  ))
  fits$adalasso_lasso <- safely("adalasso_lasso", if (anyNA(fits$lasso$coef)) {
    stop("the lasso fit failed")
  } else {
    ada_cv(x, y, newx, foldid, fits$lasso$coef, first_lasso, s)
  })

  fits <- fits[method_names_tuned]
  list(
    coef = do.call(cbind, lapply(fits, `[[`, "coef")),
    pred = do.call(cbind, lapply(fits, `[[`, "pred")),
    seconds = seconds
  )
}

## Criteria of eval_criteria() plus
##   neg  share of the negative coefficients estimated negative (the
##        sign-conflict coefficients of model 6; NA in model 1)
sens_criteria <- function(fit, d) {
  crit <- eval_criteria(fit$coef, fit$pred, d$gamma,
    drop(d$xtest %*% d$gamma), d$sigma)
  neg <- d$gamma < 0
  cbind(crit, neg = if (any(neg)) {
    colMeans(fit$coef[neg, , drop = FALSE] < 0)
  } else {
    NA_real_
  })
}

rep_file <- function(rep_dir, id, b) {
  file.path(rep_dir, sprintf("%s_b%03d.rds", id, b))
}

## Claims, so that several jobs (and jobs evicted from all.q and restarted) can
## share one reps directory. A task is claimed by creating the directory
## <file>.lock, which is atomic (also on NFS), with a file "owner" holding the
## run id "<JOB_ID>:<start time>-<pid>". An existing claim is taken over when
##   * it was made by an earlier run of the same job (an SGE job rescheduled
##     after an eviction keeps its JOB_ID but gets a new run id), or
##   * it is older than stale_hours (its job was probably killed).
## Returns TRUE if this run now owns the task.
claim_task <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id &&
      sub(":.*", "", owner) == run$job
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  }
  writeLines(run$id, owner_file)
  Sys.setFileTime(lock, Sys.time())
  TRUE
}

## One task = one setting and replicate: fit, score, save. With a run (see
## claim_task), the task is skipped unless this run can claim it. The result is
## written to a temporary file and renamed, so a killed job never leaves a
## truncated result. Returns "ok", "skipped" or the error message.
run_task <- function(task, run = NULL, stale_hours = Inf) {
  if (!is.null(run)) {
    if (!claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    d <- setting_data(task$model, task$b, task$n, task$p, task$scale)
    fit <- withCallingHandlers(
      fit_methods_timed(d$x, d$y, d$xtest, d$foldid, s = "min"),
      warning = function(w) {
        message(task$id, " replicate ", task$b, ": ", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      crit = sens_criteria(fit, d), method_seconds = fit$seconds,
      seconds = proc.time()[["elapsed"]] - t0,
      node = Sys.info()[["nodename"]]
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$id, task$b, conditionMessage(e))
  })
}
