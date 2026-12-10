## Helpers of the lambda-alpha grid design comparison (2026-12-07).
##
## Two lambda-alpha grid designs, built from the same zeta-tau calibration:
##   la_rect   one shared lambda vector crossed with one shared alpha vector
##             (lambda_alpha_grid_design.md): lambda from
##             max_k(2 zeta_k + T_k) down to 2 min_k zeta_k, geometric;
##             2 zeta_max replaces the nearest interior lambda.
##   la_ratio  the same alpha vector, lambda depending on alpha,
##             lambda_km = zeta_k (1 + r_m) (lambda_alpha_grid.md, Section 5,
##             variant 2), fitted as zeta-tau cells tau_km = zeta_k (r_m - 1)
##             with a supplied tau matrix, which CV folds refit as it is.
## Both use the ratios r_m = alpha_m / (1 - alpha_m), geometric from 1 to
## r_max = 1 + max_k T_k / zeta_k, where T_k = tau.sat(zeta_k) comes from a
## sign-constrained (tau = Inf) zeta-tau fit on the full data, and both have
## 100 x 20 cells. Only the lambda axis differs.
## References: zt_rect (cv.suni2D default zeta-tau grid) and la_old
## (cv.suni2D default lambda-alpha grid).
##
## Data, folds and criteria are those of the earlier studies: the generator
## and criterion functions are read from their scripts (only the named
## top-level definitions are evaluated), so the replicates are identical.

SIM <- Sys.getenv("LA_SIM_DIR", "inst/simulation")
NLAMBDA <- 100L
NALPHA <- 20L
METHODS <- c("la_rect", "la_ratio", "zt_rect", "la_old")

## Evaluate the top-level assignments `name <- ...` of a script for the given
## names into env.
load_defs <- function(file, names, env) {
  for (e in parse(file, keep.source = FALSE)) {
    if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
      as.character(e[[2L]]) %in% names) {
      eval(e, env)
    }
  }
  miss <- setdiff(names, ls(env))
  if (length(miss)) stop("not found in ", file, ": ", paste(miss, collapse = ", "))
  env
}

base_env <- new.env(parent = globalenv())
sys.source(file.path(SIM, "binomial_simulation_setup.R"), envir = base_env)
lin_env <- load_defs(file.path(SIM, "linear_tuned", "linear_tuned_simulation.R"),
  c("draw_foldid", "fixed_x_reps", "model_data", "conflict_defs",
    "CONFLICT_SNR", "rep_data"), new.env(parent = base_env))
bt_env <- load_defs(file.path(SIM, "binomial_tuned", "binomial_tuned_simulation.R"),
  "model_data", new.env(parent = base_env))
sc_env <- load_defs(
  file.path(SIM, "binomial_sign_conflict", "sign_conflict_simulation.R"),
  c("model_defs", "model_data"), new.env(parent = base_env))
crit_env <- load_defs(file.path(SIM, "compare_linear.R"), "eval_criteria",
  new.env(parent = base_env))
load_defs(file.path(SIM, "compare_binom.R"),
  c("rpe_class", "rpe_kl", "eval_criteria_binom"), crit_env)

## Models: settings of the earlier runs. Gaussian: standardize = FALSE,
## lambda.factor = 1e-4 (linear_tuned). Binomial: standardize = FALSE,
## lambda.factor = 0.01 (the default when binomial_tuned and
## binomial_sign_conflict were run; their lambda-alpha grids had alpha up to
## 0.99 = 1 / (1 + 0.01)).
MODELS <- list(
  lin1 = list(family = "gaussian", lf = 1e-4, cost = 1,
    desc = "linear_tuned 1: AR(1) 0.5, n 100, p 200, no conflict"),
  lin4 = list(family = "gaussian", lf = 1e-4, cost = 6,
    desc = "linear_tuned 4: equicorrelated 0.5, n 300, p 1000, sigma 0.1"),
  lin6 = list(family = "gaussian", lf = 1e-4, cost = 4,
    desc = "linear_tuned 6: sign conflict, blocks of 4, n 200, p 500"),
  lin8 = list(family = "gaussian", lf = 1e-4, cost = 20,
    desc = "linear_tuned 8: sign conflict, blocks of 10 (rho 0.7), n 400, p 1000"),
  bin1 = list(family = "binomial", lf = 0.01, cost = 2,
    desc = "binomial_tuned 1: AR(1) 0.8 with class shift, n 100, p 300"),
  bin8 = list(family = "binomial", lf = 0.01, cost = 20,
    desc = "binomial_sign_conflict 8: blocks of 10 (rho 0.7), n 400, p 1000")
)

## Class-stratified folds of compare_binom.R's run_simulation_binom().
binom_folds <- function(y, nfolds = 10L) {
  n <- length(y)
  foldid <- integer(n)
  foldid[order(y, runif(n))] <- rep_len(seq_len(nfolds), n)
  foldid
}

## One replicate: x, y, xtest, foldid, gamma, and sigma + mu_new (Gaussian)
## or eta_new (binomial).
get_data <- function(model, b) {
  out <- switch(model,
    lin1 = , lin4 = {
      k <- as.integer(substring(model, 4L))
      dat <- lin_env$model_data(k, b)
      c(dat$reps[[b]], dat$shared)
    },
    lin6 = , lin8 = lin_env$rep_data(as.integer(substring(model, 4L)), b),
    bin1 = {
      dat <- bt_env$model_data(1L, b)
      dat$foldid <- binom_folds(dat$y)
      dat
    },
    bin8 = {
      dat <- sc_env$model_data(8L, b)
      d <- list(x = dat$train$x, y = dat$train$y, gamma = dat$beta,
        xtest = dat$test$x, gamma0 = dat$intercept)
      d$foldid <- binom_folds(d$y)
      d
    },
    stop("unknown model ", model)
  )
  storage.mode(out$x) <- "double"
  out$y <- drop(out$y)
  if (MODELS[[model]]$family == "gaussian") {
    out$mu_new <- drop(out$xtest %*% out$gamma)
  } else {
    out$eta_new <- out$gamma0 + drop(out$xtest %*% out$gamma)
  }
  out
}

elapsed <- function() proc.time()[["elapsed"]]

## Calibration: the sign-constrained (tau = Inf) zeta-tau fit on the full data
## along the default zeta grid; returns zeta and tau.sat.
calibrate <- function(d, fam, lf) {
  t0 <- elapsed()
  cal <- suni2D(d$x, d$y, family = fam, method = "zeta_tau", tau = Inf,
    standardize = FALSE, lambda.factor = lf, nzeta = NLAMBDA)
  list(zeta = cal$zeta, tsat = cal$tau.sat, seconds = elapsed() - t0)
}

## Both designs use the rows with a known saturation value.
build_grids <- function(cal) {
  ok <- is.finite(cal$tsat) & cal$zeta > 0
  z <- cal$zeta[ok]
  t <- cal$tsat[ok]
  rmax <- 1 + max(t / z)
  fallback <- !(rmax > 1 + 1e-12)
  if (fallback) rmax <- 2
  r <- exp(seq(0, log(rmax), length.out = NALPHA))
  r[1L] <- 1
  alpha <- r / (1 + r)
  alpha[1L] <- 0.5
  ## la_rect: shared lambda vector
  lmax <- max(2 * z + t)
  lmin <- 2 * min(z)
  lam <- exp(seq(log(lmax), log(lmin), length.out = NLAMBDA))
  top <- 2 * max(z)
  if (top < lam[1L] * (1 - 1e-12) && top > lam[NLAMBDA]) {
    i <- 1L + which.min(abs(log(lam[2:(NLAMBDA - 1L)]) - log(top)))
    lam[i] <- top
  }
  ## la_ratio: zeta rows, tau columns zeta_k (r_m - 1), largest ratio first
  tau <- outer(z, rev(r) - 1)
  tau[, NALPHA] <- 0
  list(
    rect = list(lambda = lam, alpha = alpha),
    ratio = list(zeta = z, tau = tau),
    r = r, rmax = rmax, fallback = fallback, zmin = min(z), zmax = max(z),
    nrow_ok = sum(ok), nrow = length(ok)
  )
}

## Fit one method by cv.suni2D; returns the fit and its diagnostics.
fit_method <- function(name, d, fam, lf, g) {
  warn <- character()
  t0 <- elapsed()
  cvfit <- withCallingHandlers(
    switch(name,
      zt_rect = cv.suni2D(d$x, d$y, foldid = d$foldid, family = fam,
        method = "zeta_tau", standardize = FALSE, lambda.factor = lf),
      la_old = cv.suni2D(d$x, d$y, foldid = d$foldid, family = fam,
        method = "lambda_alpha", standardize = FALSE, lambda.factor = lf),
      la_rect = cv.suni2D(d$x, d$y, foldid = d$foldid, family = fam,
        method = "lambda_alpha", lambda = g$rect$lambda, alpha = g$rect$alpha,
        standardize = FALSE, lambda.factor = lf),
      la_ratio = cv.suni2D(d$x, d$y, foldid = d$foldid, family = fam,
        method = "zeta_tau", zeta = g$ratio$zeta, tau = g$ratio$tau,
        standardize = FALSE, lambda.factor = lf)
    ),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seconds <- elapsed() - t0
  sel <- cvfit$cv.min
  if (name %in% c("la_rect", "la_old")) {
    zsel <- sel$lambda * (1 - sel$alpha)
    rsel <- sel$alpha / (1 - sel$alpha)
    pen1 <- sel$lambda
    pen2 <- sel$alpha
  } else {
    zsel <- sel$zeta
    rsel <- if (is.infinite(sel$tau)) Inf else 1 + sel$tau / sel$zeta
    pen1 <- sel$zeta
    pen2 <- sel$tau
  }
  coefs <- as.numeric(coef(cvfit, s = "cv.min")[[1]])[-1]
  link <- as.numeric(predict(cvfit, d$xtest, s = "cv.min", type = "link")[[1]])
  list(
    coef = coefs, link = link,
    info = data.frame(
      method = name, seconds = seconds,
      npass_full = cvfit$suni2D.fit$npass,
      ncell = length(cvfit$cvm), ncell_na = sum(is.na(cvfit$cvm)),
      cvm_min = min(cvfit$cvm, na.rm = TRUE),
      sel_pen1 = pen1, sel_pen2 = pen2, sel_zeta = zsel, sel_ratio = rsel,
      sel_below_zpath = zsel < g$zmin * (1 - 1e-9),
      sel_at_rmax = is.finite(rsel) && rsel >= g$rmax * (1 - 1e-9),
      nwarn = length(warn),
      warn1 = if (length(warn)) warn[1L] else NA_character_,
      stringsAsFactors = FALSE
    )
  )
}

## One task: data, calibration, the four methods (la_rect and la_ratio in
## alternating order by replicate), criteria.
run_task <- function(model, b) {
  m <- MODELS[[model]]
  d <- get_data(model, b)
  cal <- calibrate(d, m$family, m$lf)
  g <- build_grids(cal)
  order <- if (b %% 2L == 1L) METHODS else METHODS[c(2L, 1L, 3L, 4L)]
  fits <- list()
  for (name in order) fits[[name]] <- fit_method(name, d, m$family, m$lf, g)
  fits <- fits[METHODS]
  coef <- do.call(cbind, lapply(fits, `[[`, "coef"))
  link <- do.call(cbind, lapply(fits, `[[`, "link"))
  colnames(coef) <- colnames(link) <- METHODS
  crit <- if (m$family == "gaussian") {
    crit_env$eval_criteria(coef, link, d$gamma, d$mu_new, d$sigma)
  } else {
    crit_env$eval_criteria_binom(coef, link, d$gamma, d$eta_new)
  }
  info <- do.call(rbind, lapply(fits, `[[`, "info"))
  info <- cbind(info, crit[info$method, , drop = FALSE])
  rownames(info) <- NULL
  list(
    model = model, b = b, info = info,
    calib = data.frame(seconds = cal$seconds, rmax = g$rmax,
      fallback = g$fallback, nrow_ok = g$nrow_ok, nrow = g$nrow,
      zmin = g$zmin, zmax = g$zmax, lambda_max = g$rect$lambda[1L],
      lambda_min = g$rect$lambda[NLAMBDA], alpha_max = g$rect$alpha[NALPHA]),
    order = order
  )
}

task_table <- function(models = names(MODELS), reps = 1:30) {
  tk <- expand.grid(b = reps, model = models, stringsAsFactors = FALSE)
  tk$cost <- vapply(tk$model, function(m) MODELS[[m]]$cost, 0)
  tk$name <- sprintf("%s_b%03d", tk$model, tk$b)
  tk[order(-tk$cost, tk$b), c("name", "model", "b", "cost")]
}
