#' @import Matrix
#' @importFrom stats median

# EXPERIMENTAL COPY: Gaussian zeta_tau, standardize = FALSE only.
# Supports a supplied-prior magnitude multiplier AFTER median normalization.
# make_scaled_fitter() sets prior_scale and confidence_mode in a private closure.
# The installed package and R/suniZTpath.r are not modified by this file.

suniZTpath <- function(
  x, y, nzeta, ntau, flminz, flmint, uzeta, utau,
  isd, intr, beta, beta_ju, eps, pmax, jd, pf, pf2, pf3, maxit, lam2,
  nobs, nvars, vnames
) {
  y <- as.double(y)
  storage.mode(x) <- "double"

  if (isd != 0L) {
    stop("Experimental confidence scaling requires standardize = FALSE")
  }
  if (flminz != 1 || flmint != 1) {
    stop("Experimental scale comparison requires explicit zeta and tau grids")
  }
  if (any(!is.finite(pf3)) || any(pf3 < 0)) {
    stop("Sign confidence (pf3) must be finite and nonnegative")
  }

  medpj <- median(abs(beta[beta_ju != 0]))
  if (is.na(medpj)) medpj <- as.double(1)

  betaFIT <- .Fortran("betaFIT",
    as.integer(nobs), as.integer(nvars), x, y,
    beta0 = double(nvars), beta = beta, beta_ju, medpj,
    fit = double(nobs * nvars),
    PACKAGE = "sulnet"
  )

  # A common multiplier on the original beta input cancels in medpj.
  # This explicit post-calibration multiplier changes only supplied weights.
  # Recompute offsets/design so fitted coefficients still use the correct units.
  if (prior_scale != 1) {
    supplied <- beta_ju != 0L
    betaFIT$beta[supplied] <- betaFIT$beta[supplied] * prior_scale
    betaFIT$beta0 <- mean(y) - colMeans(x) * betaFIT$beta
    betaFIT$fit <- as.double(sweep(sweep(x, 2L, betaFIT$beta, "*"),
                                  2L, betaFIT$beta0, "+"))
  }

  f <- matrix(betaFIT$fit, nobs, nvars)
  storage.mode(f) <- "double"

  # betaFIT already converts priors to slope units using sd(y)/sd(x_j).
  # Recover the standardized magnitude a_j, then cancel its inverse in
  # the coefficient-scale sign-disagreement penalty: pf3_solver = a_j*c_j.
  # This runs separately in every training-fold fit.
  y_sd <- stats::sd(y)
  if (!is.finite(y_sd) || y_sd <= 0) stop("Response must have positive SD")
  x_sd <- apply(x, 2L, stats::sd)
  magnitude <- abs(betaFIT$beta) * x_sd / y_sd
  confidence <- pf3
  pf3.effective <- as.double(if (confidence_mode == "proposed")
    magnitude * confidence else confidence)
  # The current native solver rejects an entirely zero factor vector.
  if (!any(pf3.effective > 0)) {
    stop("All effective confidences are zero: use the installed method with tau = 0")
  }

  lam <- getztR(
    nobs, nvars, nzeta, ntau, f, y, uzeta, utau,
    gridpf(pf, jd), flminz, flmint, isd, intr,
    family = "gaussian"
  )
  uzeta <- as.double(lam$uzeta)
  utau <- as.double(lam$utau)
  diffz <- as.double(lam$diffz)
  difft <- as.double(lam$difft)

  fit <- .Fortran("suniZTNET",
    lam2, nobs, nvars, f, y, jd, pf, pf2, pf3.effective, pmax,
    nzeta = nzeta, ntau = ntau, uzeta = uzeta, utau = utau,
    eps, isd, intr, maxit,
    napenalty = integer(1),
    theta0 = double(1 * nzeta * ntau), theta = double(pmax * nzeta * ntau),
    itheta = integer(pmax * nzeta * ntau), ntheta = integer(nzeta * ntau),
    apenalty = double(nzeta * ntau * 2), npass = integer(1),
    diffz, difft, jerr = integer(1),
    PACKAGE = "sulnet"
  )

  output <- getoutputZT(fit, maxit, pmax, nvars, vnames)
  gam <- theta2gamma(output, betaFIT)
  outlist <- list(
    gamma = gam$gamma,
    gamma0 = gam$gamma0,
    df = gam$df,
    dim = gam$dim,
    zeta = gam$zeta,
    tau = gam$tau,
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
    beta0 = betaFIT$beta0,
    sign.confidence = confidence,
    standardized.magnitude = magnitude,
    pf3.effective = pf3.effective,
    prior.scale = prior_scale,
    confidence.mode = confidence_mode
  )
  class(outlist) <- c("sunipath")
  return(outlist)
}

# Only Gaussian zeta_tau calls with standardize=FALSE and explicit grids are
# used in this experiment. No namespace, DLL, or original source is changed.
make_scaled_fitter <- function(prior_scale = 1, confidence_mode = c("current", "proposed")) {
  confidence_mode <- match.arg(confidence_mode)
  stopifnot(length(prior_scale) == 1L, is.finite(prior_scale), prior_scale > 0)
  e <- new.env(parent = asNamespace("sulnet"))
  e$prior_scale <- prior_scale
  e$confidence_mode <- confidence_mode
  e$suniZTpath <- suniZTpath
  environment(e$suniZTpath) <- e
  fit <- get("suni2D", asNamespace("sulnet"))
  environment(fit) <- e
  fit
}
