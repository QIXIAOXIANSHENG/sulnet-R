## Designs, data and fitting for the signal / n / p sensitivity study of the
## binomial simulations (inst/simulation/binomial_tuned model 6 and
## inst/simulation/binomial_sign_conflict model 7). See README.md.
##
## Sourced by binom_sensitivity_simulation.R (master and workers) and
## summarize_binom_sensitivity.R, after inst/simulation/compare_binom.R
## (eval_criteria_binom, rpe_kl).

NTEST <- 1000L
NFOLDS <- 10L

## ---------------------------------------------------------------------------
## Designs. y ~ Bernoulli(plogis(x'gamma)), intercept 0, unit-variance Gaussian
## covariates. gamma0 are the nonzero coefficients at scale c = 1, at the
## columns `active`; Sigma0 is the covariance of those columns. gen(m, p)
## draws an m x p design whose first p' < p columns have the distribution of
## gen(m, p') when p' is a multiple of the block size. The signal is changed
## through the scale c of the coefficients: var(x'gamma) = 2^k var0, c = 2^(k/2).
## `conflict` are the active columns with a negative coefficient but a positive
## univariate slope.
## ---------------------------------------------------------------------------
block_x <- function(m, p, rho, block_size) {
  x <- matrix(rnorm(m * p), m, p)
  for (start in seq.int(1L, p, by = block_size)) {
    idx <- seq.int(start, min(start + block_size - 1L, p))
    x[, idx] <- sqrt(1 - rho) * x[, idx, drop = FALSE] + sqrt(rho) * rnorm(m)
  }
  x
}

designs <- list(
  ## binomial_tuned model 6 (Breheny & Huang 2011): independent covariates,
  ## (1, 1, -1, -1) at x1-x4. Independent, so no sign conflict.
  "6" = list(
    label = "Model 6: no sign conflict",
    n0 = 400L, p0 = 1000L,
    gamma0 = c(1, 1, -1, -1), active = 1:4,
    Sigma0 = diag(4), conflict = integer(),
    n_grid = c(100L, 150L, 200L, 300L, 400L, 600L, 800L),
    p_grid = c(50L, 100L, 250L, 500L, 1000L, 2000L),
    k_grid = -4:3,
    gen = function(m, p) matrix(rnorm(m * p), m, p)
  ),
  ## binomial_sign_conflict model 7: blocks of 10 equicorrelated (rho = 0.5)
  ## covariates; (1, 1, 1, -1) at x1-x4, x11-x14, x21-x24. The -1 has
  ## univariate slope -1 + 0.5 * 3 = +0.5: three sign conflicts.
  "7" = list(
    label = "Model 7: sign conflict",
    n0 = 400L, p0 = 1000L,
    gamma0 = rep(c(1, 1, 1, -1), 3), active = c(1:4, 11:14, 21:24),
    Sigma0 = kronecker(diag(3), matrix(0.5, 4, 4) + diag(0.5, 4)),
    conflict = c(4L, 14L, 24L),
    n_grid = c(100L, 150L, 200L, 300L, 400L, 600L, 800L),
    p_grid = c(50L, 100L, 250L, 500L, 1000L, 2000L),
    k_grid = -4:3,
    gen = function(m, p) block_x(m, p, 0.5, 10L)
  )
)

var0 <- function(model) {
  d <- designs[[as.character(model)]]
  drop(crossprod(d$gamma0, d$Sigma0 %*% d$gamma0))
}

## One row per (sweep, setting); the baseline (n0, p0, k = 0) is shared by the
## three sweeps. snr = var(x'gamma) on the logit scale, sd_eta its square root.
setting_table <- function(model) {
  d <- designs[[as.character(model)]]
  rows <- rbind(
    data.frame(sweep = "snr", n = d$n0, p = d$p0, k = d$k_grid),
    data.frame(sweep = "n", n = d$n_grid, p = d$p0, k = 0L),
    data.frame(sweep = "p", n = d$n0, p = d$p_grid, k = 0L)
  )
  rows$model <- as.integer(model)
  rows$scale <- 2^(rows$k / 2)
  rows$snr <- var0(model) * 2^rows$k
  rows$sd_eta <- sqrt(rows$snr)
  rows$id <- sprintf("m%d_n%d_p%d_k%d", rows$model, rows$n, rows$p, rows$k)
  rows[c("model", "sweep", "n", "p", "k", "scale", "snr", "sd_eta", "id")]
}

## Replicate b: one master data set from seed b at the largest n and p of the
## grids: x, a test x (NTEST rows), uniforms u for the responses and r for the
## fold order. A setting takes the first n rows and p columns;
## y_i = 1{u_i < plogis(x_i'gamma)}, so within a replicate the settings share
## their random numbers (the SNR sweep changes only c).
master_data <- function(model, b) {
  d <- designs[[as.character(model)]]
  n_max <- max(d$n_grid, d$n0)
  p_max <- max(d$p_grid, d$p0)
  set.seed(b)
  x <- d$gen(n_max, p_max)
  xtest <- d$gen(NTEST, p_max)
  list(x = x, xtest = xtest, u = runif(n_max), r = runif(n_max))
}

## Folds stratified by class as in run_simulation_binom() (compare_binom.R):
## observations sorted by class, in random order within class (here the fixed
## uniforms r), dealt to the folds in turn.
setting_data <- function(model, b, n, p, scale) {
  d <- designs[[as.character(model)]]
  m <- master_data(model, b)
  x <- m$x[seq_len(n), seq_len(p), drop = FALSE]
  storage.mode(x) <- "double"
  gamma <- double(p)
  gamma[d$active] <- scale * d$gamma0
  eta <- drop(x %*% gamma)
  y <- as.numeric(m$u[seq_len(n)] < plogis(eta))
  foldid <- integer(n)
  foldid[order(y, m$r[seq_len(n)])] <- rep_len(seq_len(NFOLDS), n)
  xtest <- m$xtest[, seq_len(p), drop = FALSE]
  list(x = x, y = y, xtest = xtest, gamma = gamma,
    eta_new = drop(xtest %*% gamma), foldid = foldid,
    conflict = d$conflict)
}

## ---------------------------------------------------------------------------
## Adaptive lasso with honest CV for the binomial model: the binomial
## counterpart of ada_path / ada_cv in compare_linear.R. Weights 1 / |b_j|
## through the rescaled columns x_j |b_j| (standardize = FALSE), a path of
## ADA_NLAMBDA values down to ADA_LMR * lambda_max (glmnet's binomial path
## still ends at saturation, devmax = 0.999), and a CV in which the first
## stage is refitted on the training folds. CV loss: binomial deviance.
## ---------------------------------------------------------------------------
ADA_LMR <- 1e-6
ADA_NLAMBDA <- 200L

ada_path_binom <- function(x, y, b, lambda = NULL) {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet(xs, y, family = "binomial", standardize = FALSE,
      lambda.min.ratio = ADA_LMR, nlambda = ADA_NLAMBDA)
  } else {
    glmnet(xs, y, family = "binomial", standardize = FALSE, lambda = lambda)
  }
  list(fit = fit, keep = keep, scale = scale)
}
ada_link_binom <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] * rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s, type = "link")
}
ada_coef_binom <- function(af, s, p) {
  out <- double(p)
  out[af$keep] <- as.numeric(coef(af$fit, s = s))[1L + seq_along(af$keep)] *
    af$scale
  out
}
## first(x, y, foldid) returns the first-stage slopes; b is the first stage
## on all the data.
ada_cv_binom <- function(x, y, newx, foldid, b, first) {
  p <- ncol(x)
  if (all(b == 0)) {
    return(list(coef = double(p), link = rep(qlogis(mean(y)), nrow(newx))))
  }
  full <- ada_path_binom(x, y, b)
  lambda <- full$fit$lambda
  nfolds <- max(foldid)
  cvraw <- matrix(NA_real_, nfolds, length(lambda))
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    inner <- as.integer(factor(foldid[tr]))
    bk <- first(x[tr, , drop = FALSE], y[tr], inner)
    link <- if (all(bk == 0)) {
      matrix(qlogis(mean(y[tr])), sum(!tr), length(lambda))
    } else {
      ada_link_binom(ada_path_binom(x[tr, , drop = FALSE], y[tr], bk, lambda),
        x[!tr, , drop = FALSE], lambda)
    }
    ## binomial deviance: -2 (y eta - log(1 + exp(eta)))
    cvraw[k, ] <- colMeans(-2 * (y[!tr] * link +
      plogis(-link, log.p = TRUE)))
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  lam <- lambda[which.min(cvm)]
  list(coef = ada_coef_binom(full, lam, p),
    link = as.numeric(ada_link_binom(full, newx, lam)))
}

## ---------------------------------------------------------------------------
## The methods. The first seven are fit_methods_binom() of
## binomial_sign_conflict/sign_conflict_simulation.R, the pipeline of the
## binomial tables (suni2D with standardize = FALSE and the tau grid
## zmax * TAU_REL, uniLasso without LOO, the adaptive lassos with weights from
## the full data reused in every CV fold). Added: uniLasso with LOO and the
## two adaptive lassos with honest CV (suffix _hcv). Returns slopes, linear
## predictors and the seconds of each method (adalasso_lasso and
## adalasso_lasso_hcv reuse the lasso fit as their full-data first stage).
## ---------------------------------------------------------------------------
TAU_REL <- c(1e3, 10^seq(0, -3, by = -0.25), 0)
method_names_bsens <- c(
  "suni2D_zeta_tau", "suni2D_lambda_alpha", "suni2D_sum_rate",
  "uniLasso", "uniLasso_loo", "lasso",
  "adalasso_uni", "adalasso_lasso", "adalasso_uni_hcv", "adalasso_lasso_hcv"
)

fit_methods_bsens <- function(x, y, newx, foldid) {
  p <- ncol(x)
  na_fit <- list(coef = rep(NA_real_, p), link = rep(NA_real_, nrow(newx)))
  seconds <- setNames(rep(NA_real_, length(method_names_bsens)),
    method_names_bsens)
  safely <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    out <- tryCatch(expr, error = function(e) {
      warning(name, " failed: ", conditionMessage(e), call. = FALSE)
      na_fit
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    out
  }
  suni_out <- function(method) {
    extra <- list()
    if (method == "zeta_tau") {
      ## zeta[1] is zmax * (1 + 1e-9) in the default zeta grid
      f3 <- suni2D(x, y, family = "binomial", nzeta = 3, ntau = 3,
        standardize = FALSE)
      extra$tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
    }
    cvfit <- do.call(cv.suni2D, c(
      list(x = x, y = y, foldid = foldid, method = method, family = "binomial"),
      extra, list(standardize = FALSE)
    ))
    list(
      coef = as.numeric(coef(cvfit, s = "cv.min")[[1]])[-1],
      link = as.numeric(predict(cvfit, newx, s = "cv.min", type = "link")[[1]])
    )
  }
  glmnet_out <- function(cvfit) {
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min"))[-1],
      link = as.numeric(predict(cvfit, newx, s = "lambda.min", type = "link"))
    )
  }
  ## naive adaptive lasso of the binomial tables
  adalasso_out <- function(b) {
    if (all(b == 0)) {
      return(list(coef = double(p), link = rep(qlogis(mean(y)), nrow(newx))))
    }
    glmnet_out(cv.glmnet(x, y, family = "binomial", foldid = foldid,
      penalty.factor = 1 / abs(b), standardize = FALSE))
  }
  first_uni <- function(x, y, foldid) {
    uniFit(x, y, loo = FALSE, family = "binomial")$beta
  }
  first_lasso <- function(x, y, foldid) {
    as.numeric(coef(cv.glmnet(x, y, family = "binomial", foldid = foldid),
      s = "lambda.min"))[-1]
  }

  fits <- list()
  for (method in c("zeta_tau", "lambda_alpha", "sum_rate")) {
    name <- paste0("suni2D_", method)
    fits[[name]] <- safely(name, suni_out(method))
  }
  fits$uniLasso <- safely("uniLasso", glmnet_out(cv.uniLasso(x, y,
    family = "binomial", foldid = foldid, loo = FALSE)))
  fits$uniLasso_loo <- safely("uniLasso_loo", glmnet_out(cv.uniLasso(x, y,
    family = "binomial", foldid = foldid, loo = TRUE)))
  fits$lasso <- safely("lasso", glmnet_out(
    cv.glmnet(x, y, family = "binomial", foldid = foldid)))
  b_uni <- NULL
  fits$adalasso_uni <- safely("adalasso_uni", {
    b_uni <- first_uni(x, y, foldid)
    adalasso_out(b_uni)
  })
  fits$adalasso_lasso <- safely("adalasso_lasso", if (anyNA(fits$lasso$coef)) {
    stop("the lasso fit failed")
  } else {
    adalasso_out(fits$lasso$coef)
  })
  fits$adalasso_uni_hcv <- safely("adalasso_uni_hcv", ada_cv_binom(x, y, newx,
    foldid, if (is.null(b_uni)) first_uni(x, y, foldid) else b_uni, first_uni))
  fits$adalasso_lasso_hcv <- safely("adalasso_lasso_hcv",
    if (anyNA(fits$lasso$coef)) {
      stop("the lasso fit failed")
    } else {
      ada_cv_binom(x, y, newx, foldid, fits$lasso$coef, first_lasso)
    })

  fits <- fits[method_names_bsens]
  list(
    coef = do.call(cbind, lapply(fits, `[[`, "coef")),
    link = do.call(cbind, lapply(fits, `[[`, "link")),
    seconds = seconds
  )
}

## Criteria of eval_criteria_binom() plus
##   conflict  share of the sign-conflict coefficients estimated negative (NA
##             without conflicts)
##   rr_kl     rpe_kl relative to that of the null predictor (the training
##             prevalence), on the same test set: 1 = no better than the null
sens_criteria_binom <- function(fit, d, y) {
  crit <- eval_criteria_binom(fit$coef, fit$link, d$gamma, d$eta_new)
  null_kl <- rpe_kl(d$eta_new, rep(qlogis(mean(y)), length(d$eta_new)))
  cbind(crit,
    conflict = if (length(d$conflict)) {
      colMeans(fit$coef[d$conflict, , drop = FALSE] < 0)
    } else {
      NA_real_
    },
    rr_kl = crit[, "rpe_kl"] / null_kl)
}

## ---------------------------------------------------------------------------
## Tasks, claims and saving: as in linear_sensitivity/sensitivity_lib.R.
## ---------------------------------------------------------------------------
rep_file <- function(rep_dir, id, b) {
  file.path(rep_dir, sprintf("%s_b%03d.rds", id, b))
}

## A task is claimed by creating <file>.lock (atomic, also on NFS) with a file
## "owner" holding the run id "<JOB_ID>:<start time>-<pid>". An existing claim
## is taken over when it was made by an earlier run of the same job (an SGE job
## rescheduled after an all.q eviction keeps its JOB_ID) or is older than
## stale_hours. Returns TRUE if this run now owns the task.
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

## One task = one setting and replicate: fit, score, save (temporary file,
## then rename). Warnings are muffled, logged and kept in the saved file.
## Returns "ok", "skipped" or the error message.
run_task <- function(task, run = NULL, stale_hours = Inf) {
  if (!is.null(run)) {
    if (!claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  t0 <- proc.time()[["elapsed"]]
  msgs <- character()
  tryCatch({
    d <- setting_data(task$model, task$b, task$n, task$p, task$scale)
    fit <- withCallingHandlers(
      fit_methods_bsens(d$x, d$y, d$xtest, d$foldid),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        message(task$id, " replicate ", task$b, ": ", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      crit = sens_criteria_binom(fit, d, d$y), method_seconds = fit$seconds,
      seconds = proc.time()[["elapsed"]] - t0, prevalence = mean(d$y),
      messages = unique(msgs), node = Sys.info()[["nodename"]]
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$id, task$b, conditionMessage(e))
  })
}
