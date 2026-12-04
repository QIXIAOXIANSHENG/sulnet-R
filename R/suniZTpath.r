#' @import Matrix
#' @importFrom stats median

suniZTpath <- function(
  x, y, nzeta, ntau, flminz, flmint, uzeta, utau,
  isd, intr, beta, beta_ju, eps, pmax, jd, pf, pf2, pf3, pf3.adjust,
  maxit, lam2, nobs, nvars, vnames, ianchor, tau.grid = "rectangular"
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

  if (pf3.adjust) {
    if (any(!is.finite(pf3))) {
      stop("pf3.adjust = TRUE requires finite pf3 values")
    }
    y.sd <- stats::sd(y)
    if (!is.finite(y.sd) || y.sd <= 0) {
      stop("pf3.adjust = TRUE requires a response with positive finite SD")
    }
    standardized.magnitude <- abs(betaFIT$beta) *
      apply(x, 2L, stats::sd) / y.sd
    if (any(!is.finite(standardized.magnitude))) {
      stop("pf3.adjust = TRUE requires predictors with finite SD")
    }
    pf3 <- as.double(pf3 * standardized.magnitude)
  }

  ## The automatic tau grid is built by the solver from the saturation values
  ## of its sign-constrained first column, with the factors it actually uses
  ## (the adjusted pf3 above), so it needs no separate bound.
  lam <- getztR(
    nobs, nvars, nzeta, ntau, fs, y, uzeta, utau,
    gridpf(pf, jd), flminz, flmint, isd, intr,
    family = "gaussian", tau.grid = tau.grid, pf3 = pf3
  )

  fit <- .Fortran("suniZTNET",
    lam2, nobs, nvars, fs, y, jd, pf, pf2, pf3, pmax,
    nzeta = nzeta, ntau = ntau, uzeta = lam$uzeta, utau = lam$utau,
    eps, isd, intr, maxit,
    itgrid = lam$itgrid, as.double(flmint), lam$kappa,
    napenalty = integer(1),
    theta0 = double(1 * nzeta * ntau), theta = double(pmax * nzeta * ntau),
    itheta = integer(pmax * nzeta * ntau), ntheta = integer(nzeta * ntau),
    apenalty = double(nzeta * ntau * 2), npass = integer(1),
    tausat = double(nzeta),
    lam$diffz, lam$difft, jerr = integer(1),
    PACKAGE = "sulnet"
  )

  output <- shiftTheta0(getoutputZT(fit, maxit, pmax, nvars, vnames), design$shift)
  gam <- theta2gamma(output, betaFIT)
  outlist <- list(
    gamma = gam$gamma,
    gamma0 = gam$gamma0,
    df = gam$df,
    dim = gam$dim,
    zeta = gam$zeta,
    tau = gam$tau,
    tau.grid = gam$tau.grid,
    tau.sat = gam$tau.sat,
    kappa = lam$kappa,
    npass = fit$npass,
    jerr = fit$jerr,
    method = "zeta_tau",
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
