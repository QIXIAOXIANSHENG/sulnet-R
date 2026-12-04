#' @import Matrix
#' @importFrom stats median

suniZTlogpath <- function(
  x, y, nzeta, ntau, flminz, flmint, uzeta, utau,
  isd, intr, beta, beta_ju, eps, pmax, jd, pf, pf2, pf3, maxit, lam2,
  nobs, nvars, vnames, ianchor, tau.grid = "rectangular"
) {
  y <- as.factor(y)
  y <- c(-1, 1)[as.numeric(y)]
  if (!all(y %in% c(-1, 1))) {
    stop("y should be a factor with two levels")
  }
  y <- as.double(y)
  storage.mode(x) <- "double"

  medpj <- median(abs(beta[beta_ju != 0]))
  if (is.na(medpj)) medpj <- as.double(1)

  betaFIT <- .Fortran("betalogFIT", as.integer(nobs),
    as.integer(nvars), x, y,
    beta0 = double(nvars), beta = beta, beta_ju, medpj, as.integer(ianchor),
    fit = double(nobs * nvars), jerr = integer(nvars), nfloor = integer(1),
    PACKAGE = "sulnet"
  )
  betalogcheck(betaFIT$jerr, vnames)
  betafloorcheck(betaFIT$nfloor)

  f <- matrix(betaFIT$fit, nobs, nvars)
  storage.mode(f) <- "double"

  lam <- getztR(nobs, nvars, nzeta, ntau, f,
    y, uzeta, utau, gridpf(pf, jd), flminz, flmint, isd, intr,
    family = "binomial", tau.grid = tau.grid, pf3 = pf3
  )

  fit <- .Fortran("suniZTlogNET", lam2, nobs, nvars, f, y, jd, pf, pf2,
    pf3, pmax,
    nzeta = nzeta, ntau = ntau, uzeta = lam$uzeta, utau = lam$utau, eps,
    isd, intr, maxit,
    itgrid = lam$itgrid, as.double(flmint), lam$kappa,
    napenalty = integer(1),
    theta0 = double(1 * nzeta * ntau), theta = double(pmax * nzeta * ntau),
    itheta = integer(pmax * nzeta * ntau), ntheta = integer(nzeta * ntau),
    apenalty = double(nzeta * ntau * 2), npass = integer(1),
    tausat = double(nzeta), lam$diffz, lam$difft,
    jerr = integer(1),
    PACKAGE = "sulnet"
  )
  output <- getoutputZT(fit, maxit, pmax, nvars, vnames, perlevel = TRUE)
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
  class(outlist) <- c("sunilogpath")
  return(outlist)
}
