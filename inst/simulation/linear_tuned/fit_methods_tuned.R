## Methods of the linear simulation in inst/simulation/linear_tuned
## (rerun of 2026-12-10 with sulnet 0.5.1, commit af09cf9).
##
##   suni2D_uni, suni2D_lasso, suni2D_ridge, suni2D_enet
##       cv.suni2D(method = "zeta_tau", standardize = FALSE, beta = prior),
##       every other argument at its default (lambda.factor = 1e-4, 100 x 20
##       rectangular grid, eps = 1e-8, prior.control defaults). prior is the
##       default beta = NULL (univariate slopes) or the character priors
##       "lasso", "ridge" and "enet"; for these cv.suni2D refits the prior in
##       every training fold, tuned on the remaining folds of foldid.
##       The saved reps/ were fitted with sulnet 0.5.1, whose default anchor
##       for the lasso and enet priors was "none". In the tables these two rows
##       are replaced by the fits of linear_tuned_priors.R (sulnet 0.5.2,
##       anchor "max", the best of several prior.control settings per model).
##   uniLasso_loo, uniLasso
##       cv.uniLasso(loo = TRUE / FALSE, lambda.min.ratio = GLMNET_LMR).
##   adalasso_uni, adalasso_lasso
##       adaptive lassos with weights 1 / |univariate slope| and
##       1 / |CV lasso coefficient|, honest CV (ada_cv of compare_linear.R).
##   asymLASSO
##       the asymmetric lasso of Kawaguchi et al. (2021, J. Data Sci. 19(3)),
##       see asym_cv() below; no package of the authors exists.
##   lasso
##       cv.glmnet(lambda.min.ratio = GLMNET_LMR).
##
## Needs compare_linear.R to be sourced first (ada_cv, GLMNET_LMR). Draws no
## random numbers: every CV, including the first stages of the data priors
## and of the adaptive lassos, uses folds derived from foldid.

method_names_tuned <- c(
  "suni2D_uni", "suni2D_lasso", "suni2D_ridge", "suni2D_enet",
  "uniLasso_loo", "uniLasso", "adalasso_uni", "adalasso_lasso",
  "asymLASSO", "lasso"
)
## beta of each suni2D row (NULL: the default univariate slopes)
SUNI_PRIORS <- list(suni2D_uni = NULL, suni2D_lasso = "lasso",
  suni2D_ridge = "ridge", suni2D_enet = "enet")
## asymLASSO skewness grid: evenly spaced on [0.05, 0.95], as in the paper;
## 0.5 is the lasso
ASYM_TAU <- seq(0.05, 0.95, by = 0.05)

## Asymmetric lasso: minimize
##   (1 / 2n) ||y - b0 - X b||^2 + lambda sum_j (|b_j| + (2 tau - 1) b_j)
##   = ... + lambda sum_j (2 tau (b_j)_+ + 2 (1 - tau) (b_j)_-),
## their eq. (4) with glmnet's scaling of the loss. Writing b = u - v with
## u, v >= 0 gives a lasso on [X, -X] with lower limits 0 and penalty factors
## tau (for u) and 1 - tau (for v); glmnet rescales the factors to sum to 2p,
## that is to 2 tau and 2 (1 - tau). At the optimum u_j v_j = 0 (lowering both
## by min(u_j, v_j) keeps the fit and lowers the penalty), so the two problems
## have the same solutions. glmnet standardizes the columns, as for the lasso
## row; the paper's data were standardized too. For each tau, cv.glmnet on
## the shared folds tunes lambda (glmnet's own lambda path for that tau); the
## pair (tau, lambda) with the smallest CV error over the 2-D grid is chosen.
asym_cv <- function(x, y, newx, foldid, s = c("min", "1se"), taus = ASYM_TAU) {
  s <- match.arg(s)
  if (s != "min") stop("asym_cv() supports only the CV minimum")
  p <- ncol(x)
  xx <- cbind(x, -x)
  best <- NULL
  for (tk in taus) {
    cv <- cv.glmnet(xx, y, foldid = foldid, lower.limits = 0,
      penalty.factor = rep(c(tk, 1 - tk), each = p),
      lambda.min.ratio = GLMNET_LMR)
    i <- match(cv$lambda.min, cv$lambda)
    if (is.null(best) || cv$cvm[i] < best$cvm) {
      best <- list(cvm = cv$cvm[i], tau = tk, fit = cv, ilambda = i)
    }
  }
  b <- as.numeric(coef(best$fit, s = "lambda.min"))[-1]
  list(
    coef = b[seq_len(p)] - b[p + seq_len(p)],
    pred = as.numeric(predict(best$fit, cbind(newx, -newx), s = "lambda.min")),
    tuning = c(tau = best$tau, lambda = best$fit$lambda.min,
      ilambda = best$ilambda, nlambda = length(best$fit$lambda))
  )
}

## Returns list(coef = p x M, pred = nrow(newx) x M, tuning, warnings,
## seconds):
##   tuning    a named list, per method, of the selected tuning parameters
##             (suni2D: zeta, tau, tau.sat at that zeta, grid indices;
##             asymLASSO: tau and lambda; glmnet-based: lambda)
##   warnings  character vector "method: message" of the warnings raised
##   seconds   elapsed seconds per method (adalasso_lasso reuses the lasso
##             fit as its full-data first stage)
fit_methods_tuned <- function(x, y, newx, foldid, s = c("min", "1se")) {
  s <- match.arg(s)
  s_glmnet <- paste0("lambda.", s)
  s_suni <- paste0("cv.", s)
  p <- ncol(x)
  ctrl <- glmnet.control()
  glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  na_fit <- list(coef = rep(NA_real_, p), pred = rep(NA_real_, nrow(newx)))
  warns <- character(0)
  secs <- setNames(numeric(0), character(0))
  safely <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    on.exit(secs[name] <<- proc.time()[["elapsed"]] - t0)
    withCallingHandlers(
      tryCatch(expr, error = function(e) {
        warns <<- c(warns, paste0(name, ": FAILED: ", conditionMessage(e)))
        na_fit
      }),
      warning = function(w) {
        warns <<- c(warns, paste0(name, ": ", conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    )
  }
  suni_out <- function(prior) {
    args <- list(x, y, foldid = foldid, method = "zeta_tau",
      standardize = FALSE)
    if (!is.null(prior)) args$beta <- prior
    cvfit <- do.call(cv.suni2D, args)
    sel <- cvfit[[s_suni]]
    f <- cvfit$suni2D.fit
    k <- match(sel$zeta, f$zeta)
    list(
      coef = as.numeric(coef(cvfit, s = s_suni)[[1]])[-1],
      pred = as.numeric(predict(cvfit, newx, s = s_suni)[[1]]),
      tuning = c(zeta = sel$zeta, tau = sel$tau, tau.sat = f$tau.sat[k],
        izeta = k, nzeta = length(f$zeta), itau = match(sel$tau, f$tau),
        ntau = length(f$tau))
    )
  }
  glmnet_out <- function(cvfit) {
    list(
      coef = as.numeric(coef(cvfit, s = s_glmnet))[-1],
      pred = as.numeric(predict(cvfit, newx, s = s_glmnet)),
      tuning = c(lambda = cvfit[[s_glmnet]],
        ilambda = match(cvfit[[s_glmnet]], cvfit$lambda),
        nlambda = length(cvfit$lambda))
    )
  }
  ## first stages of the adaptive lassos, as in compare_linear.R
  first_uni <- function(x, y, foldid) drop(cov(x, y)) / apply(x, 2, var)
  first_lasso <- function(x, y, foldid) {
    as.numeric(coef(
      cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR),
      s = s_glmnet
    ))[-1]
  }

  fits <- list()
  for (name in names(SUNI_PRIORS)) {
    fits[[name]] <- safely(name, suni_out(SUNI_PRIORS[[name]]))
  }
  fits$uniLasso_loo <- safely("uniLasso_loo", glmnet_out(cv.uniLasso(x, y,
    foldid = foldid, loo = TRUE, lambda.min.ratio = GLMNET_LMR)))
  fits$uniLasso <- safely("uniLasso", glmnet_out(cv.uniLasso(x, y,
    foldid = foldid, loo = FALSE, lambda.min.ratio = GLMNET_LMR)))
  fits$lasso <- safely("lasso", glmnet_out(
    cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR)
  ))
  fits$adalasso_uni <- safely("adalasso_uni", ada_cv(
    x, y, newx, foldid, first_uni(x, y, foldid), first_uni, s
  ))
  ## the full-data first stage is the lasso fit above
  fits$adalasso_lasso <- safely("adalasso_lasso", if (anyNA(fits$lasso$coef)) {
    stop("the lasso fit failed")
  } else {
    ada_cv(x, y, newx, foldid, fits$lasso$coef, first_lasso, s)
  })
  fits$asymLASSO <- safely("asymLASSO", asym_cv(x, y, newx, foldid, s))

  fits <- fits[method_names_tuned]
  list(
    coef = do.call(cbind, lapply(fits, `[[`, "coef")),
    pred = do.call(cbind, lapply(fits, `[[`, "pred")),
    tuning = lapply(fits, `[[`, "tuning"),
    warnings = warns,
    seconds = secs[method_names_tuned]
  )
}
