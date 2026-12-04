## Baseline panel for the sign-prior report (inst/simulation/paper_notes).
##
## The four baselines -- lasso, adalasso_uni, adalasso_lasso and uniLasso --
## are refitted on exactly the data and the 10 CV folds of every archived
## replicate (or split) of the sign-prior studies, and returned at BOTH
## lambda.min and lambda.1se, together with the CV loss of every lambda, so
## that
##   * every method can be compared with every other at the same tuning
##     rule (CV minimum vs CV minimum, 1-SE vs 1-SE), and
##   * every selected model (suni2D's included) can be tested against each
##     baseline's CV cutoff "minimum CV loss + its SE".
## The CV-minimum fits reproduce the original studies' fits exactly (same
## code paths, the same glmnet.control settings), which the drivers check.
##
## Gaussian (as in inst/simulation/compare_linear.R and the study libraries):
##   lasso           cv.glmnet, lambda.min.ratio 1e-4
##   adalasso_uni    weights 1 / |univariate slope|, honest CV (the first
##                   stage is refitted in every training fold), 200 lambdas
##                   down to 1e-6 lambda_max
##   adalasso_lasso  weights 1 / |lasso coefficient| (cv.glmnet lambda.min,
##                   inner CV on the training folds), honest CV as above
##   uniLasso        cv.uniLasso(loo = FALSE), lambda.min.ratio 1e-4; its
##                   first stage is NOT refitted in the CV folds (package
##                   behaviour), so its CV loss is optimistic
## and every Gaussian fit runs with glmnet.control(fdev = 0, devmax = 1).
## Binomial (as in inst/true_data_argon/real_data_lib.R): glmnet's default
## path and control; the adaptive lassos use the deviance as CV loss.
##
## CV standard errors: glmnet, uniLasso and the adaptive lassos use the
## fold-level SE (sd of the 10 fold means / sqrt(10), weighted by fold size);
## cv.suni2D uses the SE of the per-observation losses. Both estimate the SE
## of the CV mean; the means themselves are computed identically.

GLMNET_LMR <- 1e-4
ADA_LMR <- 1e-6
ADA_NLAMBDA <- 200L
BASELINES <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso")

## ------------------------------------------------------------ adaptive lasso
ada_path_g <- function(x, y, b, lambda = NULL, family = "gaussian") {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet::glmnet(xs, y, family = family, standardize = FALSE,
      lambda.min.ratio = ADA_LMR, nlambda = ADA_NLAMBDA)
  } else {
    glmnet::glmnet(xs, y, family = family, standardize = FALSE, lambda = lambda)
  }
  list(fit = fit, keep = keep, scale = scale)
}
ada_link_g <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] * rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s, type = "link")
}
## (p + 1) x L coefficients on the original scale, intercept first
ada_path_coef <- function(af, p) {
  cs <- as.matrix(coef(af$fit))
  out <- matrix(0, p + 1L, ncol(cs))
  out[1L, ] <- cs[1L, ]
  if (length(af$keep)) out[1L + af$keep, ] <- cs[1L + seq_along(af$keep), , drop = FALSE] * af$scale
  out
}

## First stages: first(x, y, foldid) -> slopes; foldid = inner CV folds
first_uni_g <- function(x, y, foldid) drop(cov(x, y)) / apply(x, 2L, var)
first_lasso_g <- function(x, y, foldid) {
  as.numeric(coef(glmnet::cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR),
    s = "lambda.min"))[-1L]
}
first_uni_b <- function(x, y, foldid) sulnet::uniFit(x, y, loo = FALSE, family = "binomial")$beta
first_lasso_b <- function(x, y, foldid) {
  as.numeric(coef(glmnet::cv.glmnet(x, y, family = "binomial", foldid = foldid),
    s = "lambda.min"))[-1L]
}

## Honest-CV adaptive lasso. Returns the panel object (see panel_fit()).
ada_panel <- function(x, y, foldid, first, family = "gaussian") {
  p <- ncol(x)
  nf <- max(foldid)
  loss <- function(yy, link) {
    if (family == "gaussian") (yy - link)^2 else -2 * (yy * link + plogis(-link, log.p = TRUE))
  }
  null_link <- function(yy) if (family == "gaussian") mean(yy) else qlogis(mean(yy))
  b <- first(x, y, foldid)
  if (all(b == 0)) {
    ## intercept-only model; its CV loss still defines a cutoff
    cvraw <- matrix(vapply(seq_len(nf), function(k) {
      tr <- foldid != k
      mean(loss(y[!tr], null_link(y[tr])))
    }, 0), nf, 1L)
    path <- matrix(c(null_link(y), double(p)), p + 1L, 1L)
    lambda <- Inf
  } else {
    full <- ada_path_g(x, y, b, family = family)
    lambda <- full$fit$lambda
    cvraw <- matrix(NA_real_, nf, length(lambda))
    for (k in seq_len(nf)) {
      tr <- foldid != k
      inner <- as.integer(factor(foldid[tr]))
      bk <- first(x[tr, , drop = FALSE], y[tr], inner)
      link <- if (all(bk == 0)) {
        matrix(null_link(y[tr]), sum(!tr), length(lambda))
      } else {
        ada_link_g(ada_path_g(x[tr, , drop = FALSE], y[tr], bk, lambda, family),
          x[!tr, , drop = FALSE], lambda)
      }
      cvraw[k, ] <- colMeans(loss(y[!tr], link))
    }
    path <- ada_path_coef(full, p)
  }
  nk <- tabulate(foldid, nf)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(colSums(nk * sweep(cvraw, 2L, cvm)^2) / sum(nk) / (nf - 1))
  imin <- which.min(cvm)
  i1se <- min(which(cvm <= cvm[imin] + cvsd[imin]))   # lambda decreasing: largest lambda
  list(path = path, lambda = lambda, cvm = cvm, cvsd = cvsd, imin = imin, i1se = i1se)
}

## ------------------------------------------------------------ glmnet-type
## cv.glmnet / cv.uniLasso object -> panel object. lambda.min / lambda.1se
## are elements of cv$lambda, so the path columns are the exact fits.
glmnet_panel <- function(cv) {
  path <- as.matrix(coef(cv, s = cv$lambda))
  imin <- match(cv$lambda.min, cv$lambda)
  i1se <- match(cv$lambda.1se, cv$lambda)
  stopifnot(!is.na(imin), !is.na(i1se))
  list(path = unname(path), lambda = cv$lambda, cvm = cv$cvm, cvsd = cv$cvsd,
    imin = imin, i1se = i1se)
}

## ------------------------------------------------------------ one baseline
## Returns list(path, lambda, cvm, cvsd, imin, i1se): path is (p + 1) x L
## (intercept first, original predictor scale), cvm/cvsd the CV loss (MSE
## or deviance) and its SE at every lambda.
panel_fit <- function(method, x, y, foldid, family = "gaussian") {
  if (family == "gaussian") {
    ctrl <- glmnet::glmnet.control()
    glmnet::glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
    switch(method,
      lasso = glmnet_panel(glmnet::cv.glmnet(x, y, foldid = foldid,
        lambda.min.ratio = GLMNET_LMR)),
      uniLasso = glmnet_panel(uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = FALSE,
        lambda.min.ratio = GLMNET_LMR)),
      uniLasso_loo = glmnet_panel(uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = TRUE,
        lambda.min.ratio = GLMNET_LMR)),
      adalasso_uni = ada_panel(x, y, foldid, first_uni_g),
      adalasso_lasso = ada_panel(x, y, foldid, first_lasso_g),
      stop("unknown method ", method))
  } else {
    switch(method,
      lasso = glmnet_panel(glmnet::cv.glmnet(x, y, family = "binomial", foldid = foldid)),
      uniLasso = glmnet_panel(uniLasso::cv.uniLasso(x, y, family = "binomial",
        foldid = foldid, loo = FALSE)),
      adalasso_uni = ada_panel(x, y, foldid, first_uni_b, "binomial"),
      adalasso_lasso = ada_panel(x, y, foldid, first_lasso_b, "binomial"),
      stop("unknown method ", method))
  }
}

## All baselines; a failed fit is returned as character(error message).
panel_all <- function(x, y, foldid, family = "gaussian", methods = BASELINES) {
  out <- lapply(setNames(methods, methods), function(m) {
    t0 <- proc.time()[["elapsed"]]
    f <- tryCatch(suppressWarnings(panel_fit(m, x, y, foldid, family)),
      error = function(e) conditionMessage(e))
    if (is.list(f)) f$seconds <- proc.time()[["elapsed"]] - t0
    f
  })
  out
}

## Cutoffs "own minimum + own SE at the minimum" of every successful baseline:
## a named numeric vector, plus the minima and SEs.
panel_cutoffs <- function(pan) {
  ok <- vapply(pan, is.list, TRUE)
  mins <- vapply(pan[ok], function(f) f$cvm[f$imin], 0)
  ses <- vapply(pan[ok], function(f) f$cvsd[f$imin], 0)
  list(min = mins, se = ses, cut = mins + ses)
}

## The two selections of a baseline: list(min = ..., `1se` = ...), each with
## the coefficient vector (intercept first) and its CV loss.
panel_selections <- function(f) {
  list(min = list(coef = f$path[, f$imin], cvm = f$cvm[f$imin]),
    `1se` = list(coef = f$path[, f$i1se], cvm = f$cvm[f$i1se]))
}

## Membership flags of CV losses v against the cutoffs; "best" = the cutoff of
## the baseline with the lowest CV minimum among `honest` (lasso and the two
## adaptive lassos; uniLasso's own CV is optimistic), "best_all" among all.
membership <- function(v, cuts, honest = c("lasso", "adalasso_uni", "adalasso_lasso")) {
  out <- vapply(BASELINES, function(b) {
    if (b %in% names(cuts$cut)) as.integer(v <= cuts$cut[[b]]) else rep(NA_integer_, length(v))
  }, integer(length(v)))
  out <- matrix(out, length(v), dimnames = list(NULL, paste0("in_", BASELINES)))
  h <- intersect(honest, names(cuts$min))
  bh <- h[which.min(cuts$min[h])]
  ba <- names(cuts$min)[which.min(cuts$min)]
  cbind(out, in_best = as.integer(v <= cuts$cut[[bh]]),
    in_best_all = as.integer(v <= cuts$cut[[ba]]))
}
