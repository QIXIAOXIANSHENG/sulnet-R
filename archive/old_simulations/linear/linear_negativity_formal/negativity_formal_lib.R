## Shared code for the formal Gaussian negativity-penalty study.
##
## Design (baseline): n = 300, p = 1000, equicorrelation rho = 0.3 among all
## predictors, s = 100 active coefficients (s - 1 copies of +1 and one -2),
## rescaled to population signal variance one, sigma = 1 / sqrt(SNR) with
## SNR = 10,000.  Every population marginal slope is positive, so the single
## negative coefficient is a genuine marginal-sign conflict and every null
## predictor has a stable positive marginal slope.
##
## Every method is solved tightly (eps / thresh 1e-12, pass limit 1e8) on
## long penalty paths, because RPE divides by sigma^2 and the high-SNR
## settings magnify unconverged coefficients.  Prediction error is evaluated
## exactly from the known population covariance.
##
## This file is sourced by negativity_formal_simulation.R (fits) and by the
## summary and plotting scripts.

suppressPackageStartupMessages({
  library(glmnet)
  library(sulnet)
  library(uniLasso)
})

NF_FOLDS <- 10L
NF_EPS <- 1e-12
NF_MAXIT <- 100000000L
NF_RHO <- 0.3
NF_NEG <- 2
NF_N_MAX <- 2000L
NF_BLOCK <- 50L

NF_BASE <- list(n = 300L, p = 1000L, snr = 10000, s = 100L)

## suni2D grids.  zeta is suni2D's automatic geometric grid from the smallest
## all-zero value zeta_max down to zeta_lf * zeta_max.  tau is fixed relative
## to the same zeta_max: exact zero plus 10^tau_log10 * zeta_max.  The full-data
## grid is reused by every fold, as cv.suni2D does.
NF_GRIDS <- list(
  verify = list(
    zeta_lf = 1e-7, nzeta = 141L,
    tau_log10 = seq(3, -7, by = -0.25)
  ),
  formal = list(
    zeta_lf = 1e-7, nzeta = 141L,
    tau_log10 = seq(3, -7, by = -0.25)
  ),
  test = list(
    zeta_lf = 1e-3, nzeta = 15L,
    tau_log10 = c(1, -1, -2, -3, -4)
  )
)

## glmnet-based paths (lasso and uniLasso) and the adaptive-lasso paths.
## The verification scan (results/verify) used lasso/uniLasso paths to 1e-7
## with 141 values and gamma in 0.25, ..., 3; the formal run extends both
## because the verification CV often chose the end of each.  gamma = 0 is an
## unweighted lasso on the unstandardized predictors.
NF_GLMNET_LMR <- 1e-8
NF_GLMNET_NLAMBDA <- 161L
NF_ADA_LMR <- 1e-8
NF_ADA_NLAMBDA <- 161L
NF_GAMMA <- c(0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3)

nf_method_names <- c(
  "suni2D", "suni_tau0", "suni_strict",
  "uniLasso", "uniLasso_loo", "lasso",
  "adalasso_uni", "adalasso_uni_gamma", "adalasso_lasso"
)

nf_criteria_names <- c(
  "rpe", "rel_sse", "support", "tp", "fp", "tpr", "fpr", "fdp",
  "active_sign", "conflict_recovery", "conflict_ratio",
  "opposing_nulls", "neg_theta"
)

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------

nf_format_num <- function(x) {
  vapply(x, function(value) {
    out <- format(value, scientific = FALSE, trim = TRUE)
    gsub("[.]", "p", out)
  }, "")
}

nf_setting_id <- function(n, p, snr, s) {
  sprintf("n%d_p%d_snr%s_s%d", as.integer(n), as.integer(p),
    nf_format_num(snr), as.integer(s))
}

NF_SWEEPS <- list(
  snr = c(1, 10, 100, 1000, 3000, 10000, 30000, 100000),
  n = c(120L, 150L, 200L, 300L, 500L, 1000L, 2000L),
  p = c(150L, 200L, 300L, 500L, 1000L, 2000L, 5000L),
  s = c(10L, 20L, 50L, 100L, 150L, 200L, 250L, 300L)
)

## One row per sweep membership; the baseline appears in all four sweeps.
nf_setting_table <- function(sweeps = names(NF_SWEEPS)) {
  rows <- lapply(sweeps, function(sweep) {
    values <- NF_SWEEPS[[sweep]]
    z <- data.frame(
      sweep = sweep, n = NF_BASE$n, p = NF_BASE$p,
      snr = NF_BASE$snr, s = NF_BASE$s, stringsAsFactors = FALSE
    )[rep(1L, length(values)), ]
    z[[sweep]] <- values
    z
  })
  out <- do.call(rbind, rows)
  out$n <- as.integer(out$n)
  out$p <- as.integer(out$p)
  out$s <- as.integer(out$s)
  out$id <- nf_setting_id(out$n, out$p, out$snr, out$s)
  out$baseline <- out$id == nf_setting_id(
    NF_BASE$n, NF_BASE$p, NF_BASE$snr, NF_BASE$s
  )
  rownames(out) <- NULL
  out
}

nf_baseline_setting <- function() {
  z <- nf_setting_table("snr")
  z[z$baseline, , drop = FALSE]
}

## ---------------------------------------------------------------------------
## Population and data
## ---------------------------------------------------------------------------

nf_population <- function(setting, rho = NF_RHO, negative = NF_NEG) {
  p <- as.integer(setting$p)
  s <- as.integer(setting$s)
  if (s >= p) stop("the design needs null predictors: s must be < p")
  beta <- double(p)
  beta[seq_len(s)] <- 1
  beta[s] <- -negative
  raw_variance <- (1 - rho) * sum(beta^2) + rho * sum(beta)^2
  beta <- beta / sqrt(raw_variance)
  marginal <- (1 - rho) * beta + rho * sum(beta)
  conflict <- s
  ## The defining features of the design.  They hold for s > 1 + negative/rho
  ## (s >= 8 at rho = 0.3).
  if (!(marginal[conflict] > 0 && beta[conflict] < 0)) {
    stop("the negative coefficient is not a marginal-sign conflict")
  }
  if (!all(marginal > 0)) stop("some population marginal slope is not positive")
  list(
    beta = beta, marginal = marginal, conflict = conflict,
    sigma = 1 / sqrt(as.numeric(setting$snr)), rho = rho,
    raw_signal_variance = raw_variance
  )
}

## Prefix-consistent design: the shared factor and the noise are drawn at
## length NF_N_MAX, and every block of NF_BLOCK columns has its own seed and
## NF_N_MAX rows.  Within a replicate, settings that differ in n, p, s or SNR
## therefore reuse the same design entries, noise and (for equal n) folds.
nf_draw_data <- function(setting, b) {
  n <- as.integer(setting$n)
  p <- as.integer(setting$p)
  b <- as.integer(b)
  stopifnot(n <= NF_N_MAX, b >= 1L, b <= 9999L)
  pop <- nf_population(setting)
  set.seed(31000000L + b)
  factor <- rnorm(NF_N_MAX)[seq_len(n)]
  noise <- rnorm(NF_N_MAX)[seq_len(n)]
  nblock <- ceiling(p / NF_BLOCK)
  z <- matrix(0, n, nblock * NF_BLOCK)
  for (k in seq_len(nblock)) {
    set.seed(40000000L + 1000L * b + k)
    block <- matrix(rnorm(NF_N_MAX * NF_BLOCK), NF_N_MAX, NF_BLOCK)
    z[, (k - 1L) * NF_BLOCK + seq_len(NF_BLOCK)] <- block[seq_len(n), ]
  }
  x <- sqrt(pop$rho) * factor + sqrt(1 - pop$rho) * z[, seq_len(p)]
  set.seed(35000000L + 10000L * b + n)
  foldid <- sample(rep(seq_len(NF_FOLDS), length.out = n))
  c(pop, list(
    x = x, y = drop(x %*% pop$beta) + pop$sigma * noise, foldid = foldid
  ))
}

nf_quadratic <- function(delta, rho) {
  ## delta' Sigma delta for the equicorrelation matrix; columns of a matrix
  ## are treated as separate vectors.
  delta <- as.matrix(delta)
  (1 - rho) * colSums(delta^2) + rho * colSums(delta)^2
}

nf_rpe <- function(intercept, gamma, d) {
  (intercept^2 + nf_quadratic(gamma - d$beta, d$rho)) / d$sigma^2
}

nf_evaluate <- function(coef, d, prior) {
  out <- matrix(
    NA_real_, nrow = ncol(coef), ncol = length(nf_criteria_names),
    dimnames = list(colnames(coef), nf_criteria_names)
  )
  active <- d$beta != 0
  for (j in seq_len(ncol(coef))) {
    if (anyNA(coef[, j])) next
    estimate <- coef[-1L, j]
    selected <- estimate != 0
    tp <- sum(selected & active)
    fp <- sum(selected & !active)
    support <- sum(selected)
    out[j, ] <- c(
      rpe = nf_rpe(coef[1L, j], estimate, d),
      rel_sse = sum((estimate - d$beta)^2) / sum(d$beta^2),
      support = support,
      tp = tp,
      fp = fp,
      tpr = tp / sum(active),
      fpr = fp / sum(!active),
      fdp = if (support) fp / support else 0,
      active_sign = mean(sign(estimate[active]) == sign(d$beta[active])),
      conflict_recovery = mean(
        sign(estimate[d$conflict]) == sign(d$beta[d$conflict])
      ),
      conflict_ratio = mean(estimate[d$conflict] / d$beta[d$conflict]),
      opposing_nulls = sum(selected & !active & estimate * d$marginal < 0),
      neg_theta = sum(estimate * prior < 0)
    )
  }
  out
}

## ---------------------------------------------------------------------------
## Methods
## ---------------------------------------------------------------------------

nf_uni_slope <- function(x, y) drop(cov(x, y)) / apply(x, 2L, var)

nf_ada_path <- function(x, y, scale, lambda = NULL) {
  keep <- which(scale != 0)
  scale <- scale[keep]
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet::glmnet(
      xs, y, standardize = FALSE, lambda.min.ratio = NF_ADA_LMR,
      nlambda = NF_ADA_NLAMBDA, thresh = NF_EPS, maxit = NF_MAXIT
    )
  } else {
    glmnet::glmnet(
      xs, y, standardize = FALSE, lambda = lambda,
      thresh = NF_EPS, maxit = NF_MAXIT
    )
  }
  list(fit = fit, keep = keep, scale = scale)
}

nf_ada_predict <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] * rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s)
}

## All coefficients of a path on the original scale, (p + 1) x nlambda.
nf_ada_coef_path <- function(af, p) {
  cs <- as.matrix(coef(af$fit))
  out <- matrix(0, p + 1L, ncol(cs))
  out[1L, ] <- cs[1L, ]
  if (length(af$keep)) {
    out[1L + af$keep, ] <- cs[1L + seq_along(af$keep), , drop = FALSE] *
      af$scale
  }
  out
}

## Honest outer CV of the adaptive-lasso second stage over a set of weight
## exponents gamma.  The first stage is recomputed on each training split
## (b_folds[[k]]); the scaled design is x_j |b_j|^gamma.  For every gamma the
## lambda path is the full-data glmnet path; the reported population RPE path
## lets the oracle lambda be compared with the CV choice.
nf_ada_cv <- function(x, y, foldid, b_full, b_folds, gammas, d) {
  p <- ncol(x)
  nfolds <- max(foldid)
  nk <- tabulate(foldid, nfolds)
  lapply(gammas, function(g) {
    full <- nf_ada_path(x, y, abs(b_full)^g)
    lambda <- full$fit$lambda
    cvraw <- matrix(NA_real_, nfolds, length(lambda))
    for (k in seq_len(nfolds)) {
      tr <- foldid != k
      pred <- nf_ada_predict(
        nf_ada_path(x[tr, , drop = FALSE], y[tr], abs(b_folds[[k]])^g,
          lambda),
        x[!tr, , drop = FALSE], lambda
      )
      cvraw[k, ] <- colMeans((y[!tr] - pred)^2)
    }
    cvm <- colSums(nk * cvraw) / sum(nk)
    cvsd <- sqrt(colSums(nk * sweep(cvraw, 2L, cvm)^2) / sum(nk) /
      (nfolds - 1L))
    path <- nf_ada_coef_path(full, p)
    rpe_path <- nf_rpe(path[1L, ], path[-1L, , drop = FALSE], d)
    i <- which.min(cvm)
    list(
      gamma = g, coef = path[, i], lambda = lambda[i], index = i,
      nlambda = length(lambda), cvm = cvm[i], cvsd = cvsd[i],
      rpe_cv = rpe_path[i], rpe_oracle = min(rpe_path),
      oracle_index = which.min(rpe_path)
    )
  })
}

nf_cv_lasso_coef <- function(x, y, foldid) {
  fit <- glmnet::cv.glmnet(
    x, y, foldid = foldid, lambda.min.ratio = NF_GLMNET_LMR,
    nlambda = NF_GLMNET_NLAMBDA, thresh = NF_EPS, maxit = NF_MAXIT
  )
  list(
    coef = as.numeric(coef(fit, s = "lambda.min")),
    index = match(fit$lambda.min, fit$lambda),
    nlambda = length(fit$lambda)
  )
}

## suni2D on the study grid plus every within-suni diagnostic.  The returned
## matrices (tau rows, zeta columns) are kept only when keep_matrices is TRUE.
nf_suni <- function(d, grid, keep_matrices = FALSE) {
  x <- d$x
  y <- d$y
  probe <- sulnet::suni2D(
    x, y, method = "zeta_tau", standardize = FALSE, nzeta = 3L,
    ntau = 3L, lambda.factor = 0.5, eps = NF_EPS, maxit = NF_MAXIT
  )
  zmax <- probe$zeta[1L]
  zf <- grid$zeta_lf^(1 / (grid$nzeta - 1L))
  zeta <- (zmax / (1 + 1e-9)) * zf^(seq_len(grid$nzeta) - 1L)
  zeta[1L] <- zmax
  tau <- c(zmax * 10^grid$tau_log10, 0)
  cvfit <- sulnet::cv.suni2D(
    x, y, foldid = d$foldid, method = "zeta_tau", standardize = FALSE,
    zeta = zeta, tau = tau, eps = NF_EPS, maxit = NF_MAXIT
  )
  fit <- cvfit$suni2D.fit
  stopifnot(
    isTRUE(all.equal(fit$zeta, zeta)), isTRUE(all.equal(fit$tau, tau))
  )
  ntau <- length(tau)
  nzeta <- length(zeta)
  prior <- fit$beta
  cvm <- cvfit$cvm / d$sigma^2
  rpe <- matrix(NA_real_, ntau, nzeta)
  negtheta <- matrix(NA_integer_, ntau, nzeta)
  for (it in seq_len(ntau)) {
    g <- as.matrix(fit$gamma[[it]])
    rpe[it, ] <- nf_rpe(fit$gamma0[, it], g, d)
    negtheta[it, ] <- as.integer(colSums(g * prior < 0))
  }
  rpe[is.na(cvm)] <- NA
  cell_coef <- function(it, iz) {
    c(fit$gamma0[iz, it], as.numeric(fit$gamma[[it]][, iz]))
  }
  row_cv <- function(it) {
    if (all(is.na(cvm[it, ]))) NA_integer_ else which.min(cvm[it, ])
  }
  iz_row <- vapply(seq_len(ntau), row_cv, 0L)
  it_sel <- match(cvfit$cv.min$tau, tau)
  iz_sel <- match(cvfit$cv.min$zeta, zeta)
  stopifnot(isTRUE(all.equal(
    cell_coef(it_sel, iz_sel),
    as.numeric(coef(cvfit, s = "cv.min")[[1L]])
  )))
  it_zero <- ntau
  it_strict <- 1L
  classify <- function(it, iz) {
    if (tau[it] == 0) "zero" else if (negtheta[it, iz] == 0) "strict" else
      "interior"
  }
  oracle <- unname(which(rpe == min(rpe, na.rm = TRUE), arr.ind = TRUE)[1L, ])
  interior_rows <- setdiff(seq_len(ntau), c(it_zero, it_strict))
  oracle_row <- apply(rpe, 1L, function(r) {
    if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)
  })
  sel_class <- classify(it_sel, iz_sel)
  oracle_class <- classify(oracle[1L], oracle[2L])
  vector <- c(
    zeta_max = zmax,
    zeta = zeta[iz_sel], tau = tau[it_sel],
    zeta_rank = iz_sel, tau_rank = it_sel,
    zeta_at_end = as.numeric(iz_sel == nzeta),
    zeta_rel = zeta[iz_sel] / zmax,
    tau_rel = tau[it_sel] / zmax,
    tau_over_zeta = tau[it_sel] / zeta[iz_sel],
    neg_theta = negtheta[it_sel, iz_sel],
    tau_zero = as.numeric(sel_class == "zero"),
    tau_interior = as.numeric(sel_class == "interior"),
    tau_strict = as.numeric(sel_class == "strict"),
    cvm = cvm[it_sel, iz_sel],
    cvm_tau0 = cvm[it_zero, iz_row[it_zero]],
    cvm_strict = cvm[it_strict, iz_row[it_strict]],
    tau0_zeta_rank = iz_row[it_zero],
    tau0_zeta_at_end = as.numeric(iz_row[it_zero] == nzeta),
    strict_zeta_rank = iz_row[it_strict],
    rpe_oracle = rpe[oracle[1L], oracle[2L]],
    rpe_oracle_tau0 = oracle_row[it_zero],
    rpe_oracle_strict = oracle_row[it_strict],
    rpe_oracle_interior = min(oracle_row[interior_rows], na.rm = TRUE),
    oracle_tau_rank = oracle[1L], oracle_zeta_rank = oracle[2L],
    oracle_tau_rel = tau[oracle[1L]] / zmax,
    oracle_tau_over_zeta = tau[oracle[1L]] / zeta[oracle[2L]],
    oracle_zeta_at_end = as.numeric(oracle[2L] == nzeta),
    oracle_tau_zero = as.numeric(oracle_class == "zero"),
    oracle_tau_interior = as.numeric(oracle_class == "interior"),
    oracle_tau_strict = as.numeric(oracle_class == "strict"),
    strict_row_max_neg_theta = max(negtheta[it_strict, ], na.rm = TRUE),
    computed_fraction = mean(!is.na(cvfit$cvm)),
    npass = fit$npass, jerr = fit$jerr
  )
  profile <- data.frame(
    tau_rank = seq_len(ntau), tau_rel = tau / zmax,
    cvm_row_min = cvm[cbind(seq_len(ntau), iz_row)],
    zeta_rank_cv = iz_row,
    rpe_row_cv = rpe[cbind(seq_len(ntau), iz_row)],
    rpe_row_oracle = oracle_row,
    neg_theta_row_cv = negtheta[cbind(seq_len(ntau), iz_row)]
  )
  out <- list(
    coef = list(
      suni2D = cell_coef(it_sel, iz_sel),
      suni_tau0 = cell_coef(it_zero, iz_row[it_zero]),
      suni_strict = cell_coef(it_strict, iz_row[it_strict])
    ),
    prior = prior, vector = vector, profile = profile
  )
  if (keep_matrices) {
    out$matrices <- list(
      zeta_rel = zeta / zmax, tau_rel = tau / zmax, cvm = cvm,
      cvsd = cvfit$cvsd / d$sigma^2, rpe = rpe, negtheta = negtheta
    )
  }
  out
}

nf_fit_methods <- function(d, grid, keep_matrices = FALSE) {
  p <- ncol(d$x)
  seconds <-setNames(rep(NA_real_, length(nf_method_names)), nf_method_names)
  errors <- setNames(rep(NA_character_, length(nf_method_names)),
    nf_method_names)
  timed <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    ans <- tryCatch(force(expr), error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      NULL
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    ans
  }
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax),
    add = TRUE)
  coef <- matrix(NA_real_, p + 1L, length(nf_method_names),
    dimnames = list(NULL, nf_method_names))
  details <- list()

  suni <- timed("suni2D", nf_suni(d, grid, keep_matrices))
  if (is.null(suni)) {
    errors[c("suni_tau0", "suni_strict")] <- errors[["suni2D"]]
  } else {
    for (m in names(suni$coef)) coef[, m] <- suni$coef[[m]]
    details$suni <- suni[setdiff(names(suni), "coef")]
  }

  unilasso <- function(loo) {
    fit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = loo, standardize = FALSE,
      lambda.min.ratio = NF_GLMNET_LMR, nlambda = NF_GLMNET_NLAMBDA,
      thresh = NF_EPS, maxit = NF_MAXIT
    )
    list(
      coef = as.numeric(coef(fit, s = "lambda.min")),
      index = match(fit$lambda.min, fit$lambda), nlambda = length(fit$lambda)
    )
  }
  fit <- timed("uniLasso", unilasso(FALSE))
  if (!is.null(fit)) {
    coef[, "uniLasso"] <- fit$coef
    details$uniLasso <- fit[c("index", "nlambda")]
  }
  fit <- timed("uniLasso_loo", unilasso(TRUE))
  if (!is.null(fit)) {
    coef[, "uniLasso_loo"] <- fit$coef
    details$uniLasso_loo <- fit[c("index", "nlambda")]
  }
  lasso <- timed("lasso", nf_cv_lasso_coef(d$x, d$y, d$foldid))
  if (!is.null(lasso)) {
    coef[, "lasso"] <- lasso$coef
    details$lasso <- lasso[c("index", "nlambda")]
  }

  nfolds <- max(d$foldid)
  ada <- timed("adalasso_uni_gamma", {
    b_full <- nf_uni_slope(d$x, d$y)
    b_folds <- lapply(seq_len(nfolds), function(k) {
      tr <- d$foldid != k
      nf_uni_slope(d$x[tr, , drop = FALSE], d$y[tr])
    })
    nf_ada_cv(d$x, d$y, d$foldid, b_full, b_folds, NF_GAMMA, d)
  })
  if (!is.null(ada)) {
    summary <- do.call(rbind, lapply(ada, function(a) {
      unlist(a[c("gamma", "lambda", "index", "nlambda", "cvm", "cvsd",
        "rpe_cv", "rpe_oracle", "oracle_index")])
    }))
    summary[, c("cvm", "cvsd")] <- summary[, c("cvm", "cvsd")] / d$sigma^2
    one <- which(NF_GAMMA == 1)
    best <- which.min(summary[, "cvm"])
    coef[, "adalasso_uni"] <- ada[[one]]$coef
    coef[, "adalasso_uni_gamma"] <- ada[[best]]$coef
    details$adalasso_gamma <- summary
    ## adalasso_uni is the gamma = 1 member of the same fit; split the time.
    seconds[["adalasso_uni"]] <- seconds[["adalasso_uni_gamma"]] /
      length(NF_GAMMA)
  } else {
    errors[["adalasso_uni"]] <- errors[["adalasso_uni_gamma"]]
  }

  fit <- timed("adalasso_lasso", {
    if (is.null(lasso)) stop("the lasso first stage failed")
    b_folds <- lapply(seq_len(nfolds), function(k) {
      tr <- d$foldid != k
      nf_cv_lasso_coef(
        d$x[tr, , drop = FALSE], d$y[tr], as.integer(factor(d$foldid[tr]))
      )$coef[-1L]
    })
    nf_ada_cv(d$x, d$y, d$foldid, lasso$coef[-1L], b_folds, 1, d)[[1L]]
  })
  if (!is.null(fit)) {
    coef[, "adalasso_lasso"] <- fit$coef
    details$adalasso_lasso <- unlist(
      fit[c("lambda", "index", "nlambda", "rpe_cv", "rpe_oracle")]
    )
  }
  list(
    coef = coef, details = details, seconds = seconds, errors = errors,
    prior = if (is.null(suni)) nf_uni_slope(d$x, d$y) else suni$prior
  )
}

## ---------------------------------------------------------------------------
## Resumable task runner (claims survive all.q eviction and rescheduling)
## ---------------------------------------------------------------------------

nf_rep_file <- function(rep_dir, id, b) {
  file.path(rep_dir, sprintf("%s_b%04d.rds", id, as.integer(b)))
}

nf_claim_task <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(
      readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) ""
    )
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

nf_run_task <- function(task, grid_name, run = NULL, stale_hours = Inf,
                        keep_matrices = FALSE) {
  if (!is.null(run)) {
    if (!nf_claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    grid <- NF_GRIDS[[grid_name]]
    if (is.null(grid)) stop("unknown grid: ", grid_name)
    d <- nf_draw_data(task, task$b)
    warnings <- character()
    fit <- withCallingHandlers(
      nf_fit_methods(d, grid, keep_matrices),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    criteria <- nf_evaluate(fit$coef, d, fit$prior)
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      setting = task[c("id", "n", "p", "snr", "s")],
      b = task$b, grid = grid_name, grid_spec = grid,
      criteria = criteria,
      coef = Matrix::Matrix(fit$coef, sparse = TRUE),
      details = fit$details,
      method_seconds = fit$seconds, errors = fit$errors,
      warnings = unique(warnings),
      seconds = proc.time()[["elapsed"]] - t0,
      versions = c(
        R = paste(R.version$major, R.version$minor, sep = "."),
        sulnet = as.character(utils::packageVersion("sulnet")),
        glmnet = as.character(utils::packageVersion("glmnet")),
        uniLasso = as.character(utils::packageVersion("uniLasso"))
      ),
      node = Sys.info()[["nodename"]]
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$id, task$b, conditionMessage(e))
  })
}
