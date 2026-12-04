## First-stage coefficient estimates used as suni2D priors
## (suni2D(beta = "lasso" | "enet" | "relaxed" | "ridge")).
##
## All return coefficients on the original predictor and response scale,
## chosen by K-fold cross-validation over their own penalty path:
##   lasso    cv.sulnet with the L1 penalty factors pf1 (gaussian: least
##            squares; binomial: the gcdnet logistic solver loglassoNET)
##   enet     the same with a fixed quadratic penalty lambda2 (gcdnet
##            convention: lambda2 stays fixed along the lambda path)
##   relaxed  the lasso's support refitted without penalty (least squares or
##            logistic regression)
##   ridge    closed form through the SVD (gaussian) or Newton's method
##            (binomial), with the quadratic penalty factors pf2
## Excluded and constant predictors get 0. prior.control$sign replaces the
## signs of the data-derived priors by supplied (e.g. theory) signs, and
## prior.control$zero = "exclude" drops the predictors whose prior is zero.

PRIOR_TYPES <- c("lasso", "enet", "relaxed", "ridge")

## Defaults of suni2D(prior.control = ...)
priorControl <- function(control, nobs, nvars) {
  if (is.null(control)) control <- list()
  if (!is.list(control)) {
    stop("prior.control must be a list")
  }
  known <- c("nfolds", "foldid", "standardize", "s", "lambda2", "sign", "zero")
  bad <- setdiff(names(control), known)
  if (length(bad)) {
    stop("Unknown prior.control elements: ", paste(bad, collapse = ", "))
  }
  out <- list(nfolds = 10L, foldid = NULL, standardize = NULL, s = "lambda.min",
    lambda2 = 0.01, sign = NULL, zero = "univariate")
  out[names(control)] <- control
  out$s <- match.arg(out$s, c("lambda.min", "lambda.1se"))
  out$zero <- match.arg(out$zero, c("univariate", "exclude"))
  if (!is.numeric(out$lambda2) || length(out$lambda2) != 1L || is.na(out$lambda2) ||
    out$lambda2 < 0) {
    stop("prior.control$lambda2 must be a nonnegative number")
  }
  if (!is.null(out$sign)) {
    if (!is.numeric(out$sign) || length(out$sign) != nvars) {
      stop("prior.control$sign must be a numeric vector with one entry per predictor")
    }
    out$sign <- sign(out$sign)
    out$sign[is.na(out$sign)] <- 0
  }
  if (!is.null(out$foldid)) {
    if (length(out$foldid) != nobs || anyNA(out$foldid)) {
      stop("prior.control$foldid must have one fold label per observation")
    }
    out$foldid <- as.integer(factor(out$foldid))
  }
  if (!is.null(out$standardize) &&
    (!is.logical(out$standardize) || length(out$standardize) != 1L ||
      is.na(out$standardize))) {
    stop("prior.control$standardize must be NULL, TRUE or FALSE")
  }
  out
}

## Fold labels of the first-stage CV: the supplied ones, else random folds
## of (nearly) equal size. At least three folds are needed.
priorFolds <- function(control, nobs) {
  foldid <- control$foldid
  if (is.null(foldid) || max(foldid) < 3L) {
    nf <- as.integer(control$nfolds)
    if (is.na(nf) || nf < 3L) {
      stop("prior.control$nfolds must be at least 3")
    }
    foldid <- sample(rep(seq_len(nf), length.out = nobs))
  }
  foldid
}

## type: one of PRIOR_TYPES; y: numeric response (gaussian) or coded -1/1
## (binomial); jd: suni2D's exclusion vector c(count, indices).
priorCoef <- function(type, x, y, family, isd, intr, pf1, pf2, jd, control) {
  nobs <- nrow(x)
  nvars <- ncol(x)
  control <- priorControl(control, nobs, nvars)
  foldid <- priorFolds(control, nobs)
  ## the ridge standardizes unless told otherwise: on the raw scale its
  ## shrinkage is uneven across predictors, and when CV picks a large lambda
  ## the coefficients of small-scale predictors collapse toward 0
  std <- if (!is.null(control$standardize)) {
    as.integer(control$standardize)
  } else if (type == "ridge") 1L else as.integer(isd)
  excl <- if (jd[1L] > 0L) jd[-1L] else integer(0)
  lam2 <- 0
  if (type == "enet") {
    lam2 <- control$lambda2 * priorCurvature(x, family, std, intr, excl)
  }
  fit <- switch(type,
    lasso = ,
    enet = ,
    relaxed = priorLasso(x, y, family, std, intr, pf1, excl, foldid, control$s, lam2),
    ridge = priorRidge(x, y, family, std, intr, pf2, excl, foldid, control$s)
  )
  fit$coef[excl] <- 0
  fit$coef[!is.finite(fit$coef)] <- 0
  fit$refit <- NA
  ## the first-stage CV chose the end of its path: no signal found
  if (type == "ridge" && is.finite(fit$lambda) && fit$lambda == fit$lambda.seq[1L]) {
    warning("the ridge prior's cross-validation chose the largest lambda on ",
      "its path (no predictive signal found); the prior is close to the ",
      "marginal direction X'y and carries no multivariate information",
      call. = FALSE)
  }
  if (type != "ridge" && !any(fit$coef != 0)) {
    warning("the ", type, " prior kept no predictor; every predictor falls ",
      "back to its univariate slope", if (!is.null(control$sign)) " (with the supplied sign)",
      call. = FALSE)
  }
  if (type == "relaxed") {
    rf <- priorRelaxed(x, y, family, fit$coef)
    fit$coef <- rf$coef
    fit$refit <- rf$refit
  }
  ## supplied signs: the prior keeps its magnitude and takes the supplied
  ## sign; a signed predictor with a zero coefficient gets the magnitude of
  ## its univariate slope (the slope it would otherwise fall back to)
  if (!is.null(control$sign)) {
    sg <- control$sign
    sg[excl] <- 0
    fill <- which(sg != 0 & fit$coef == 0)
    mag <- abs(fit$coef)
    if (length(fill)) mag[fill] <- abs(priorUnivariate(x[, fill, drop = FALSE], y, family))
    on <- sg != 0 & is.finite(mag)
    fit$coef[on] <- sg[on] * mag[on]
  }
  ## zero = "exclude": predictors without a prior are dropped instead of
  ## falling back to their univariate slopes (not when nothing has a prior)
  drop <- integer(0)
  if (control$zero == "exclude") {
    if (any(fit$coef != 0)) {
      drop <- setdiff(which(fit$coef == 0), excl)
    } else {
      warning("the ", type, " prior has no nonzero coefficient; zero = \"exclude\" is ignored")
    }
  }
  c(list(type = type, standardize = as.logical(std), foldid = foldid, s = control$s,
    lambda2 = lam2, sign = control$sign, zero = control$zero, drop = drop), fit)
}

## Typical curvature of the solver's loss per unit coefficient: the median
## variance of the usable columns on the solver's scale (1 when
## standardized; mean square without intercept), divided by 4 for the
## logistic loss. The elastic net's lambda2 is prior.control$lambda2 times
## this, so it is invariant to a common rescaling of x, and a few columns on
## a large scale do not inflate it for the others.
priorCurvature <- function(x, family, std, intr, excl) {
  use <- apply(x, 2L, function(v) any(v != v[1L]))
  use[excl] <- FALSE
  if (!any(use)) return(1)
  v <- if (std == 1L) 1 else {
    xu <- x[, use, drop = FALSE]
    if (intr == 1L) xu <- sweep(xu, 2L, colMeans(xu))
    stats::median(colMeans(xu^2))
  }
  if (family == "binomial") v / 4 else v
}

## Unpenalized refit of the support of b (the relaxed lasso with gamma = 0):
## least squares, or logistic regression for binomial. Aliased columns keep
## their lasso coefficient; a logistic refit that does not converge or
## separates the classes keeps the lasso coefficients (refit = FALSE).
## Intercepts are always fitted, as in the univariate fallback slopes.
priorRelaxed <- function(x, y, family, b) {
  S <- which(b != 0)
  if (!length(S)) return(list(coef = b, refit = FALSE))
  X <- cbind(1, x[, S, drop = FALSE])
  if (family == "gaussian") {
    cf <- stats::lm.fit(X, y)$coefficients[-1L]
    ok <- is.finite(cf)
    b[S[ok]] <- cf[ok]
    return(list(coef = b, refit = TRUE))
  }
  bad <- FALSE
  f <- withCallingHandlers(
    stats::glm.fit(X, (y + 1) / 2, family = stats::binomial(),
      control = stats::glm.control(maxit = 100L)),
    warning = function(w) {
      bad <<- TRUE
      invokeRestart("muffleWarning")
    })
  cf <- f$coefficients[-1L]
  if (bad || !f$converged) return(list(coef = b, refit = FALSE))
  ok <- is.finite(cf)
  b[S[ok]] <- cf[ok]
  list(coef = b, refit = TRUE)
}

## Univariate slopes with intercept, as suni2D's fallback: least squares, or
## a logistic fit (last iterate when it does not converge)
priorUnivariate <- function(x, y, family) {
  if (family == "gaussian") {
    xc <- sweep(x, 2L, colMeans(x))
    s <- colSums(xc * (y - mean(y))) / colSums(xc^2)
    s[!is.finite(s)] <- 0
    return(s)
  }
  y01 <- (y + 1) / 2
  vapply(seq_len(ncol(x)), function(j) {
    if (all(x[, j] == x[1L, j])) return(0)
    cf <- suppressWarnings(stats::glm.fit(cbind(1, x[, j]), y01, family = stats::binomial(),
      control = stats::glm.control(maxit = 100L))$coefficients[2L])
    if (is.finite(cf)) cf else 0
  }, 0)
}

## ------------------------------------------------------------------ lasso
priorLasso <- function(x, y, family, std, intr, pf, excl, foldid, s, lam2 = 0) {
  ## Gaussian: fit y / sd(y), so that the solver's absolute convergence
  ## threshold does not depend on the scale of y; the path and the CV
  ## choice are equivariant, and the coefficients are scaled back.
  ysc <- 1
  if (family == "gaussian") {
    ysd <- stats::sd(y)
    if (is.finite(ysd) && ysd > 0) ysc <- ysd
  }
  ## The solver stops when the largest squared coefficient change in a pass
  ## is below eps (absolute). 1e-10 gives coefficients within about 1e-4 of
  ## the exact path (sulnet's default 1e-8: about 1e-3); smaller values cost
  ## much more near saturation (n close to p: 4 times as long at 1e-12).
  args <- list(
    x = x, y = if (family == "gaussian") y / ysc else y, family = family,
    foldid = foldid, pf = pf, standardize = as.logical(std),
    intercept = as.logical(intr), eps = 1e-10, lambda2 = lam2
  )
  if (length(excl)) args$exclude <- excl
  cv <- do.call(cv.sulnet, args)
  lam <- cv[[s]]
  b <- as.numeric(coef(cv$sulnet.fit, s = lam)[-1L, 1L]) * ysc
  list(coef = b, lambda = lam, lambda.seq = cv$lambda, cvm = cv$cvm)
}

## ------------------------------------------------------------------ ridge
## Penalty (lambda / 2) * sum_j pf_j b_j^2 on the solver's scale (columns
## centered when intr = 1 and divided by their SD when std = 1); predictors
## with pf_j = 0 and the intercept are unpenalized. lambda is the path
## below; the CV loss is the squared error or the binomial deviance.
priorRidge <- function(x, y, family, std, intr, pf, excl, foldid, s) {
  nvars <- ncol(x)
  pf <- pmax(as.double(pf), 0)
  use <- apply(x, 2L, function(v) any(v != v[1L]))
  use[excl] <- FALSE
  if (!any(use & pf > 0)) {
    ## nothing to shrink: no ridge prior
    return(list(coef = double(nvars), lambda = NA_real_, lambda.seq = NA_real_, cvm = NA_real_))
  }
  ridge <- if (family == "gaussian") ridgeGaussian else ridgeBinomial
  ## lambda path from the full data (see ridgeLambda), reused in the folds
  lam <- ridgeLambda(x, use, pf, std, intr, family)
  full <- ridge(x, y, use, pf, std, intr, lam)
  nf <- max(foldid)
  cvraw <- matrix(NA_real_, nrow(x), length(lam))
  for (k in seq_len(nf)) {
    te <- foldid == k
    fk <- ridge(x[!te, , drop = FALSE], y[!te], use, pf, std, intr, lam)
    eta <- sweep(x[te, , drop = FALSE] %*% fk$beta, 2L, fk$b0, "+")
    cvraw[te, ] <- if (family == "gaussian") {
      (y[te] - eta)^2
    } else {
      fmax <- log(1 / 1e-05 - 1)
      2 * log1p(exp(-y[te] * pmin(pmax(eta, -fmax), fmax)))
    }
  }
  cvm <- colMeans(cvraw)
  cvsd <- sqrt(colMeans(sweep(cvraw, 2L, cvm)^2) / (nrow(x) - 1))
  sel <- getmin(lam, cvm, cvsd)[[s]]
  k <- match(sel, lam)
  list(coef = as.numeric(full$beta[, k]), lambda = sel, lambda.seq = lam, cvm = cvm)
}

## Solver-scale design: centered (intr), scaled (std) usable columns, the
## penalized ones divided by sqrt(pf).
ridgeDesign <- function(x, use, pf, std, intr) {
  ## columns constant in these rows (e.g. in a training fold) are dropped
  use <- use & apply(x, 2L, function(v) any(v != v[1L]))
  xu <- x[, use, drop = FALSE]
  n <- nrow(xu)
  xm <- if (intr == 1L) colMeans(xu) else double(ncol(xu))
  z <- sweep(xu, 2L, xm)
  xs <- if (std == 1L) sqrt(colSums(z^2) / n) else rep(1, ncol(xu))
  z <- sweep(z, 2L, xs, "/")
  pu <- pf[use]
  pen <- pu > 0
  z[, pen] <- sweep(z[, pen, drop = FALSE], 2L, sqrt(pu[pen]), "/")
  list(z = z, xm = xm, xs = xs, pen = pen, pu = pu, use = use)
}

## Back to the original scale: theta = solver-scale coefficients of the
## usable columns (L columns), a0 = solver intercepts.
ridgeRaw <- function(theta, a0, d, nvars) {
  sc <- d$xs
  sc[d$pen] <- sc[d$pen] * sqrt(d$pu[d$pen])
  bu <- theta / sc
  beta <- matrix(0, nvars, ncol(theta))
  beta[d$use, ] <- bu
  list(beta = beta, b0 = a0 - drop(crossprod(d$xm, bu)))
}

ridgeLambda <- function(x, use, pf, std, intr, family) {
  d <- ridgeDesign(x, use, pf, std, intr)
  zp <- d$z[, d$pen, drop = FALSE]
  if (any(!d$pen)) {
    zq <- d$z[, !d$pen, drop = FALSE]
    if (intr == 1L) zq <- cbind(1, zq)
    zp <- qr.resid(qr(zq), zp)
  }
  ## from 100 times the largest eigenvalue of the penalized curvature (the
  ## ridge is then close to X'y, the univariate direction) down to 1e-4
  ## times the smallest column variance, so that predictors on small scales
  ## (standardize = FALSE) also reach their nearly unpenalized fits; at least
  ## 100 values, about 16 per decade
  if (!ncol(zp)) return(10^seq(2, -4, length.out = 100L))
  s1 <- max(svd(zp, nu = 0L, nv = 0L)$d)^2 / nrow(x)
  cv <- colSums(zp^2) / nrow(x)
  smin <- min(cv[cv > 0], s1)
  if (family == "binomial") {
    s1 <- s1 / 4
    smin <- smin / 4
  }
  if (!is.finite(s1) || s1 <= 0) return(10^seq(2, -4, length.out = 100L))
  hi <- log10(100 * s1)
  lo <- log10(1e-4 * smin)
  10^seq(hi, lo, length.out = min(300L, max(100L, ceiling(16.5 * (hi - lo)))))
}

## Gaussian ridge path through the SVD of the penalized columns, after
## projecting out the unpenalized ones (and the intercept by centering).
ridgeGaussian <- function(x, y, use, pf, std, intr, lam) {
  n <- nrow(x)
  d <- ridgeDesign(x, use, pf, std, intr)
  yc <- if (intr == 1L) y - mean(y) else y
  zp <- d$z[, d$pen, drop = FALSE]
  zq <- d$z[, !d$pen, drop = FALSE]
  yr <- yc
  if (ncol(zq)) {
    qq <- qr(zq)
    zp <- qr.resid(qq, zp)
    yr <- qr.resid(qq, yc)
  }
  if (ncol(zp)) {
    sv <- svd(zp)
    uty <- drop(crossprod(sv$u, yr))
    ## theta_P(lambda) = V diag(d / (d^2 + n lambda)) U'y
    shrink <- outer(sv$d, lam, function(dd, l) dd / (dd^2 + n * l))
    thp <- sv$v %*% (shrink * uty)
  } else {
    thp <- matrix(0, 0L, length(lam))
  }
  theta <- matrix(0, ncol(d$z), length(lam))
  theta[d$pen, ] <- thp
  if (ncol(zq)) {
    tq <- qr.coef(qq, yc - d$z[, d$pen, drop = FALSE] %*% thp)
    tq[is.na(tq)] <- 0
    theta[!d$pen, ] <- tq
  }
  a0 <- rep(if (intr == 1L) mean(y) else 0, length(lam))
  ridgeRaw(theta, a0, d, ncol(x))
}

## Binomial ridge path by Newton's method with step halving, warm-started
## along the decreasing lambda path. Objective: mean logistic loss
## (y in {-1, 1}) + (lambda / 2) * sum of squared penalized coefficients.
ridgeBinomial <- function(x, y, use, pf, std, intr, lam, maxit = 100L, tol = 1e-10) {
  n <- nrow(x)
  d <- ridgeDesign(x, use, pf, std, intr)
  A <- if (intr == 1L) cbind(1, d$z) else d$z
  pen <- if (intr == 1L) c(0, as.double(d$pen)) else as.double(d$pen)
  y01 <- (y + 1) / 2
  obj <- function(th, l) {
    m <- -y * drop(A %*% th)
    ## log(1 + exp(m)) without overflow
    mean(pmax(m, 0) + log1p(exp(-abs(m)))) + l / 2 * sum(pen * th^2)
  }
  th <- double(ncol(A))
  if (intr == 1L) {
    pbar <- min(max(mean(y01), 1e-6), 1 - 1e-6)
    th[1L] <- stats::qlogis(pbar)
  }
  out <- matrix(0, ncol(A), length(lam))
  for (k in seq_along(lam)) {
    l <- lam[k]
    f0 <- obj(th, l)
    for (it in seq_len(maxit)) {
      eta <- drop(A %*% th)
      pr <- stats::plogis(eta)
      w <- pr * (1 - pr)
      g <- drop(crossprod(A, pr - y01)) / n + l * pen * th
      H <- crossprod(A, A * w) / n
      diag(H) <- diag(H) + l * pen
      step <- tryCatch(drop(solve(H, g)), error = function(e) {
        diag(H) <- diag(H) + 1e-8 * max(1, max(diag(H)))
        drop(solve(H, g))
      })
      ## Newton decrement: half the predicted decrease of the objective
      if (sum(g * step) / 2 <= tol * max(1, abs(f0))) break
      t <- 1
      repeat {
        thn <- th - t * step
        f1 <- obj(thn, l)
        if (is.finite(f1) && f1 <= f0) break
        t <- t / 2
        if (t < 1e-10) break
      }
      if (t < 1e-10) break
      th <- thn
      f0 <- f1
    }
    out[, k] <- th
  }
  if (intr == 1L) {
    a0 <- out[1L, ]
    theta <- out[-1L, , drop = FALSE]
  } else {
    a0 <- double(length(lam))
    theta <- out
  }
  ridgeRaw(theta, a0, d, ncol(x))
}
