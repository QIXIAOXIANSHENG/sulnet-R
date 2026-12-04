## Real-data comparison on the sign-prior datasets (see README.md). Sourced
## after inst/simulation/compare_linear.R and inst/true_data_argon/real_data_lib.R:
## the 11 methods of the real-data rerun plus two suni2D fits that use the
## sign prior, and an evaluation that also saves the coefficients and counts
## the signs that contradict the prior.
##
##   suni2D_sign      sign information only: beta_j = s_j |m_j| with m_j the
##                    univariate statistic (gaussian: cor(x_j, y); binomial:
##                    the standardized univariate logistic slope) and s_j the
##                    prior sign, or sign(m_j) when the prior is 0; prior.anchor
##                    = "median". With a prior on every predictor the package's
##                    rescaling factor is 1, so the first-stage weights are the
##                    univariate ones and only the signs change. The prior is
##                    recomputed in every training fold (honest CV) and the
##                    folds refit the full-data zeta and tau values.
##   suni2D_sign_max  the package interface: beta = the sign vector (0 = no
##                    prior), prior.anchor = "max" (the default). Signed
##                    predictors get the largest univariate weight, so the
##                    prior also says "these predictors matter".
## Both use standardize = FALSE and the zeta_tau grids of the rerun
## (gaussian: lambda.factor 1e-4 and the default tau grid; binomial: tau =
## zmax * TAU_REL) and cv.min, like the other suni2D rows.
## adalasso_uni_1se (gaussian only): adalasso_uni at its own lambda.1se, the
## shrinkage-only way to remove wrong signs.
SIGN_METHODS <- c("suni2D_sign", "suni2D_sign_max")
method_names_sign <- list(
  gaussian = c(method_names_real$gaussian, "adalasso_uni_1se", SIGN_METHODS),
  binomial = c(setdiff(method_names_real$binomial,
    c("adalasso_uni_naive", "adalasso_lasso_naive")), SIGN_METHODS)
)

## cv.suni2D (zeta_tau) with a prior that every fit, full data and each
## training fold, computes from its own rows: prior_fun(x, y) -> beta.
## Mirrors cv.suni2D and returns a "cv.suni2D" object, so coef() and
## predict() work as usual.
cv_suni2D_foldprior <- function(x, y, foldid, prior_fun, zeta = NULL, tau = NULL, ...) {
  y <- drop(y)
  full <- sulnet::suni2D(x, y, beta = prior_fun(x, y), zeta = zeta, tau = tau,
    method = "zeta_tau", ...)
  pen <- sulnet:::getpenalty(full)
  pen.fit <- pen
  zt.rows <- is.matrix(pen$pen2)
  dots <- list(...)
  if (zt.rows) {
    position <- rev(seq_len(ncol(pen$pen2))) - 1L
    fold.pen <- list(zeta = pen$pen1, tau = unname(pen$pen2))
    pen <- list(pen1 = pen$pen1, pen2 = position)
    dots$tau.grid <- NULL
    dots$ntau <- NULL
  } else {
    fold.pen <- list(zeta = pen$pen1, tau = pen$pen2)
  }
  nfolds <- max(foldid)
  outlist <- lapply(seq_len(nfolds), function(i) {
    w <- foldid == i
    do.call(sulnet::suni2D, c(list(x = x[!w, , drop = FALSE], y = y[!w],
      beta = prior_fun(x[!w, , drop = FALSE], y[!w]), method = "zeta_tau"),
      fold.pen, dots))
  })
  fun <- utils::getFromNamespace(paste("cv", class(full)[[2]], sep = "."), "sulnet")
  cvstuff <- fun(outlist, "zeta_tau", pen, x, y, foldid, "default")
  cvm <- cvstuff$cvm
  cvsd <- cvstuff$cvsd
  unc <- t(is.na(full$gamma0))
  cvm[unc] <- NA
  cvsd[unc] <- NA
  if (all(is.na(cvm))) stop("no penalty combination was computed by the full-data fit and every fold")
  if (zt.rows) {
    lamin <- sulnet:::getmin2D(pen$pen1, pen$pen2, cvm, cvsd, "zeta_tau")
    to.cell <- function(sel) {
      k <- match(sel[[1L]], pen.fit$pen1)
      list(zeta = sel[[1L]], tau = unname(pen.fit$pen2[k, match(sel[[2L]], pen$pen2)]),
        position = sel[[2L]])
    }
    lamin <- lapply(lamin, to.cell)
    amin <- match(lamin$cv.min$position, pen$pen2)
  } else {
    lamin <- sulnet:::getmin2D(pen.fit$pen1, pen.fit$pen2, cvm, cvsd, "zeta_tau")
    amin <- match(lamin$cv.min$tau, pen.fit$pen2)
  }
  kmin <- match(lamin$cv.min$zeta, pen.fit$pen1)
  lamin$cv.1se <- sulnet:::get1seZT(pen.fit$pen1, pen.fit$pen2, full$tau.sat, full$kappa,
    cvm, cvsd, kmin, amin)
  obj <- c(list(zeta = pen.fit$pen1, tau = pen.fit$pen2, cvm = cvm, cvsd = cvsd,
    cvupper = cvm + cvsd, cvlower = cvm - cvsd, name = cvstuff$name,
    suni2D.fit = full), as.list(lamin))
  class(obj) <- "cv.suni2D"
  obj
}

## Sign-only prior: s_j |m_j|, falling back to sign(m_j) where s_j = 0.
sign_prior_fun <- function(s, family) {
  function(x, y) {
    m <- if (family == "gaussian") {
      suppressWarnings(drop(stats::cor(x, y)))
    } else {
      suppressWarnings(sulnet::uniFit(x, y, family = "binomial", loo = FALSE)$beta) *
        apply(x, 2, stats::sd)
    }
    m[!is.finite(m)] <- 0
    ifelse(s != 0, s, sign(m)) * abs(m)
  }
}

## The zeta_tau fits (suni2D_zeta_tau, refitted here with the arguments of
## fit_one_method(), and the two sign fits) also return the package's cv.1se
## selection (coef_1se, pred_1se).
ZT_METHODS <- c("suni2D_zeta_tau", SIGN_METHODS)
fit_sign_method <- function(method, family, x, y, newx, foldid, prior) {
  if (method == "adalasso_uni_1se") {
    stopifnot(family == "gaussian")
    ctrl <- glmnet::glmnet.control()
    glmnet::glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
    first_uni <- function(x, y, foldid) drop(cov(x, y)) / apply(x, 2, var)
    return(ada_cv(x, y, newx, foldid, first_uni(x, y, foldid), first_uni, "1se"))
  }
  if (!method %in% ZT_METHODS) {
    return(fit_one_method(method, family, x, y, newx, foldid))
  }
  if (family == "gaussian") {
    ctrl <- glmnet::glmnet.control()
    glmnet::glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  }
  common <- list(family = family, standardize = FALSE)
  beta_full <- NULL
  if (method == "suni2D_sign") {
    pf <- sign_prior_fun(prior, family)
    common$prior.anchor <- "median"
    beta_full <- pf(x, y)
  } else if (method == "suni2D_sign_max") {
    common$prior.anchor <- "max"
    beta_full <- prior
  }
  tau <- NULL
  if (family == "gaussian") {
    common$lambda.factor <- SUNI_LMR
  } else {
    f3 <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = beta_full, nzeta = 3, ntau = 3),
      common))
    tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
  }
  cvfit <- if (method == "suni2D_sign") {
    do.call(cv_suni2D_foldprior, c(list(x = x, y = y, foldid = foldid, prior_fun = pf,
      tau = tau), common))
  } else {
    do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, beta = beta_full,
      method = "zeta_tau", tau = tau), common))
  }
  at <- function(s) {
    pred <- if (family == "binomial") {
      predict(cvfit, newx, s = s, type = "link")
    } else {
      predict(cvfit, newx, s = s)
    }
    list(coef = as.numeric(coef(cvfit, s = s)[[1]])[-1], pred = as.numeric(pred[[1]]))
  }
  m <- at("cv.min")
  o <- at("cv.1se")
  list(coef = m$coef, pred = m$pred, coef_1se = o$coef, pred_1se = o$pred)
}

## eval_method_split() of real_data_lib.R with the prior and the coefficients:
## also returns coef (on the kept predictors), the kept columns, and
##   signed_nonzero  nonzero coefficients of signed predictors
##   violations      ... whose sign contradicts the prior
eval_sign_split <- function(dat, b, method) {
  family <- dat$family
  sp <- dat$splits[[b]]
  train <- sp$train
  xtrain <- dat$x[train, , drop = FALSE]
  keep <- apply(xtrain, 2, function(v) any(v != v[1]))
  xtrain <- xtrain[, keep, drop = FALSE]
  xval <- dat$x[-train, keep, drop = FALSE]
  yval <- dat$y[-train]
  prior <- unname(dat$prior[keep])
  if (family == "gaussian") {
    center <- mean(dat$y[train])
    scale <- sd(dat$y[train])
  } else {
    center <- 0
    scale <- 1
  }
  ytrain <- (dat$y[train] - center) / scale
  msgs <- character()
  err <- NA_character_
  set.seed(b)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      fit_sign_method(method, family, xtrain, ytrain, xval, sp$foldid, prior),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) {
      err <<- conditionMessage(e)
      NULL
    })
  seconds <- proc.time()[["elapsed"]] - t0
  crit0 <- setNames(rep(NA_real_, length(crit_names_real[[family]])), crit_names_real[[family]])
  signs0 <- c(signed_nonzero = NA_real_, violations = NA_real_)
  score <- function(pred, coef) {
    crit <- crit0
    if (family == "gaussian") {
      crit[["mse"]] <- mean((center + scale * pred - yval)^2)
    } else {
      crit[["misclass"]] <- mean(abs(yval - (1 + sign(pred)) / 2))
      crit[["deviance"]] <- mean(-2 * (yval * pred + plogis(-pred, log.p = TRUE)))
    }
    crit[["support"]] <- sum(coef != 0)
    nz <- coef != 0 & prior != 0
    list(crit = crit, signs = c(signed_nonzero = sum(nz),
      violations = sum(nz & sign(coef) == -prior)))
  }
  crit <- crit0
  signs <- signs0
  crit_1se <- signs_1se <- coef_out <- coef_1se <- NULL
  if (!is.null(fit)) {
    sc <- score(fit$pred, fit$coef)
    crit <- sc$crit
    signs <- sc$signs
    coef_out <- fit$coef
    if (!is.null(fit$pred_1se)) {
      s1 <- score(fit$pred_1se, fit$coef_1se)
      crit_1se <- s1$crit
      signs_1se <- s1$signs
      coef_1se <- fit$coef_1se
    }
    if (anyNA(crit)) err <- "non-finite fit"
  }
  tab <- table(msgs)
  list(crit = crit, signs = signs, coef = coef_out, crit_1se = crit_1se,
    signs_1se = signs_1se, coef_1se = coef_1se, kept = which(keep), error = err,
    seconds = seconds, p_kept = sum(keep),
    warnings = if (length(tab)) {
      head(data.frame(message = names(tab), count = as.integer(tab), row.names = NULL), 20L)
    })
}

run_sign_task <- function(task, run = NULL, stale_hours = Inf, data_dir) {
  if (!is.null(run)) {
    if (!claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  tryCatch({
    dat <- load_prepared(data_dir, task$family, task$id)
    res <- eval_sign_split(dat, task$b, task$method)
    if (!is.na(res$error)) message(task$id, " split ", task$b, " ", task$method, ": ", res$error)
    out <- c(list(family = task$family, dataset = dat$name, id = task$id, split = task$b,
      method = task$method), res,
      list(node = Sys.info()[["nodename"]], job = if (!is.null(run)) run$id))
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(out, tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s split %d %s: %s", task$id, task$b, task$method, conditionMessage(e))
  })
}
