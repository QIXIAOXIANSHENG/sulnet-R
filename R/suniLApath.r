#' @import Matrix
#' @importFrom stats median

## Gaussian lambda-alpha grid. ulambda is NULL (automatic lambda paths), a
## supplied lambda vector (rectangle) or a supplied lambda matrix (ratio
## grid); itgrid is the native grid type (see getlaR).
suniLApath <- function(
  x, y, nlambda, nalpha, flminl, ulambda, ualpha, itgrid,
  isd, intr, beta, beta_ju, eps, pmax, jd, pf, pf2, pf3, maxit, lam2,
  nobs, nvars, vnames, ianchor
) {
  y <- as.double(y)
  storage.mode(x) <- "double"

  medpj <- median(abs(beta[beta_ju != 0]))
  if (is.na(medpj)) medpj <- as.double(1)

  betaFIT <- .Fortran("betaFIT",
    as.integer(nobs), as.integer(nvars), x, y,
    beta0 = double(nvars), beta = beta, beta_ju, medpj, as.integer(ianchor),
    fit = double(nobs * nvars), nfloor = integer(1),
    PACKAGE = "sulnet"
  )
  betafloorcheck(betaFIT$nfloor)

  f <- matrix(betaFIT$fit, nobs, nvars)
  storage.mode(f) <- "double"
  design <- solverDesign(x, f, betaFIT, intr)
  fs <- design$f

  lam <- getlaR(
    nobs, nvars, nlambda, nalpha, fs, y, ulambda, ualpha, itgrid,
    gridpf(pf, jd), flminl, isd, intr,
    family = "gaussian"
  )

  fit <- .Fortran("suniLANET", lam2, nobs, nvars, fs, y, jd, pf, pf2, pf3,
    pmax,
    nlambda = nlambda, nalpha = nalpha, ulambda = lam$ulambda,
    ualpha = lam$ualpha, uzeta = lam$uzeta, eps, isd, intr, maxit,
    itgrid = lam$itgrid,
    napenalty = integer(1),
    theta0 = double(1 * nlambda * nalpha),
    theta = double(pmax * nlambda * nalpha),
    itheta = integer(pmax * nlambda * nalpha),
    ntheta = integer(nlambda * nalpha),
    apenalty = double(nlambda * nalpha * 2), npass = integer(1),
    negsat = double(nlambda), jerr = integer(1),
    PACKAGE = "sulnet"
  )
  output <- shiftTheta0(getoutputLA(fit, maxit, pmax, nvars, vnames), design$shift)
  tol <- sqrt(.Machine$double.eps)
  which <- abs(output$penalty.path[, 4] - 0) < tol
  output$penalty.path[which, 4] <- 0
  gam <- theta2gamma(output, betaFIT)
  outlist <- list(
    gamma = gam$gamma,
    gamma0 = gam$gamma0,
    df = gam$df,
    dim = gam$dim,
    lambda = gam$lambda,
    alpha = gam$alpha,
    zeta = gam$zeta,
    alpha.sat = gam$alpha.sat,
    npass = fit$npass,
    jerr = fit$jerr,
    method = "lambda_alpha",
    inner = list(
      theta0 = output$theta0,
      theta = output$theta,
      f = f
    ),
    penalty.path = output$penalty.path,
    beta = betaFIT$beta,
    beta0 = betaFIT$beta0
  )
  class(outlist) <- c("sunipath")
  return(outlist)
}
