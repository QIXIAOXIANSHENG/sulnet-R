getlambdaR <- function(
  nobs, nvars, nlam, ulam = ulam,
  x, y, pf, flmin, loo, family, negOnly, iglamPos
) {
  if (family == "gaussian") {
    if (negOnly) {
      while (TRUE) {
        getlambdagauss <- .Fortran("getlambdagauss", nobs, nvars, nlam,
          ulam = ulam, x,
          y, pf, flmin, PACKAGE = "sulnet"
        )
        ulamtemp <- as.double(getlambdagauss$ulam)
        if (!anyNA(ulamtemp)) {
          flmin <- as.double(1)
          if (iglamPos) {
            ulam <- as.double(2 * ulamtemp)
          } else {
            ulam <- as.double(ulamtemp)
          }
          break
        }
      }
    } else {
      unifit <- .Fortran("loofit", nobs, nvars, x, y, loo,
        beta0 = double(nvars),
        beta = double(nvars),
        fit = double(nobs * nvars),
        PACKAGE = "sulnet"
      )
      f <- matrix(unifit$fit, nrow = nobs, ncol = nvars)
      storage.mode(f) <- "double"
      while (TRUE) {
        getlambdagauss <- .Fortran("getlambdagauss", nobs, nvars, nlam,
          ulam = ulam, f,
          y, pf, flmin, PACKAGE = "sulnet"
        )
        ulamtemp <- as.double(getlambdagauss$ulam)
        if (!anyNA(ulamtemp)) {
          flmin <- as.double(1)
          if (iglamPos) {
            ulam <- as.double(2 * ulamtemp)
          } else {
            ulam <- as.double(ulamtemp)
          }
          break
        }
      }
    }
  } else if (family == "binomial") {
    if (negOnly) {
      while (TRUE) {
        getlambdabinom <- .Fortran("getlambdabinom", nobs, nvars, nlam,
          ulam = ulam, x,
          y, pf, flmin, PACKAGE = "sulnet"
        )
        ulamtemp <- as.double(getlambdabinom$ulam)
        if (!anyNA(ulamtemp)) {
          flmin <- as.double(1)
          if (iglamPos) {
            ulam <- as.double(2 * ulamtemp)
          } else {
            ulam <- as.double(ulamtemp)
          }
          break
        }
      }
    } else {
      unifit <- .Fortran("loofit", nobs, nvars, x, y, loo,
        beta0 = double(nvars),
        beta = double(nvars),
        fit = double(nobs * nvars),
        PACKAGE = "sulnet"
      )
      f <- matrix(unifit$fit, nrow = nobs, ncol = nvars)
      storage.mode(f) <- "double"
      while (TRUE) {
        getlambdabinom <- .Fortran("getlambdabinom", nobs, nvars, nlam,
          ulam = ulam, f,
          y, pf, flmin, PACKAGE = "sulnet"
        )
        ulamtemp <- as.double(getlambdabinom$ulam)
        if (!anyNA(ulamtemp)) {
          flmin <- as.double(1)
          if (iglamPos) {
            ulam <- as.double(2 * ulamtemp)
          } else {
            ulam <- as.double(ulamtemp)
          }
          break
        }
      }
    }
  }
  ulam
}

## Penalty factors for the automatic grids: excluded predictors never enter the
## fit, so they must not set the top of the grid. jd is the native exclusion
## vector, 0 or c(number excluded, indices).
gridpf <- function(pf, jd) {
  if (jd[1L] > 0L) {
    pf[jd[-1L]] <- 0
  }
  pf
}

## Zeta-tau grid setup, shared by the Gaussian and binomial paths.
##
## The zeta grid is built natively by getzt (getztlog): log-spaced from the
## smallest zeta with every penalized coefficient zero down to lambda.factor
## times that value. Those routines are called with flmint = 1, so their own
## tau grid, which the lambda-alpha and sum-rate grids still use, is not
## built. The tau grid is the supplied vector (itgrid = 0), the supplied
## nzeta by ntau matrix of row-specific values (itgrid = 3, e.g. the grid of a
## full-data negative-threshold fit refitted in a CV fold), or built by the
## solver once it has fitted the sign-constrained (tau = Inf) first column
## (itgrid = 1 for tau.grid = "rectangular", 2 for "negative_threshold"; see
## ztgrid in src/getlambda.f90). The solver takes one tau value per cell, so
## utau is returned as an nzeta by ntau matrix, with tau = Inf coded as -1.
## pf is the L1 factor with excluded predictors set to 0 (gridpf); kappa is
## the reference ratio pf3/pf of the negative-threshold grid.
getztR <- function(
  nobs, nvars, nzeta, ntau, x, y,
  uzeta, utau, pf, flminz, flmint, isd, intr, family,
  tau.grid = c("rectangular", "negative_threshold"), pf3 = pf
) {
  tau.grid <- match.arg(tau.grid)
  getzt <- switch(family,
    gaussian = .Fortran("getzt", nobs, nvars, nzeta, ntau,
      uzeta = uzeta, utau = double(ntau),
      x, y, pf, flminz, as.double(1), isd, intr,
      diffz = double(1), difft = double(1),
      PACKAGE = "sulnet"
    ),
    binomial = .Fortran("getztlog", nobs, nvars, nzeta, ntau,
      uzeta = uzeta, utau = double(ntau), x, y, pf, flminz,
      as.double(1), isd, intr, diffz = double(1), difft = double(1),
      PACKAGE = "sulnet"
    )
  )
  uzeta <- as.double(getzt$uzeta)
  diffz <- as.double(getzt$diffz)
  if (flmint >= 1 && is.matrix(utau)) {
    ## supplied rows, one per zeta; Inf is the hard constraint
    utau[is.infinite(utau)] <- -1
    storage.mode(utau) <- "double"
    return(list(
      uzeta = uzeta, utau = utau, itgrid = 3L,
      kappa = ztkappa(pf, pf3),
      diffz = diffz, difft = as.double(-1)
    ))
  }
  if (flmint >= 1) {
    ## supplied tau vector, the same in every row; Inf is the hard constraint
    utau <- as.double(utau)
    utau[is.infinite(utau)] <- -1
    itgrid <- 0L
  } else {
    utau <- double(ntau)
    itgrid <- if (tau.grid == "rectangular") 1L else 2L
  }
  utau <- matrix(utau, nzeta, ntau, byrow = TRUE)
  storage.mode(utau) <- "double"
  list(
    uzeta = uzeta, utau = utau, itgrid = itgrid,
    kappa = ztkappa(pf, pf3),
    diffz = diffz, difft = as.double(-1)
  )
}

## Reference ratio kappa = median(pf3_j / pf_j) over the predictors with both
## factors positive. On the negative-threshold grid the negative threshold
## zeta * pf_j + tau * pf3_j of a predictor with this ratio runs geometrically
## from its positive threshold to its saturation level. It depends on the
## penalty factors only, so it is the same in every CV fold. 1 when no
## predictor has both factors positive.
ztkappa <- function(pf, pf3) {
  use <- is.finite(pf) & is.finite(pf3) & pf > 0 & pf3 > 0
  if (!any(use)) {
    return(as.double(1))
  }
  as.double(stats::median(pf3[use] / pf[use]))
}

getlaR <- function(
  nobs, nvars, nlambda, nalpha, x, y,
  ulambda, ualpha, pf, flmin, flmina, isd, intr, family
) {
  getla <- switch(family,
    gaussian = .Fortran("getla", nobs, nvars, nlambda, nalpha,
      ulambda = ulambda, ualpha = ualpha, x,
      y, pf, flmin, flmina, isd, intr, PACKAGE = "sulnet"
    ),
    binomial = .Fortran("getlalog", nobs, nvars, nlambda, nalpha,
      ulambda = ulambda, ualpha = ualpha, x,
      y, pf, flmin, flmina, isd, intr, PACKAGE = "sulnet"
    )
  )
  ulambda <- as.double(getla$ulambda)
  ualpha <- as.double(getla$ualpha)
  list(
    ulambda = ulambda, ualpha = ualpha
  )
}

getsrR <- function(
  nobs, nvars, nsum, nrate, x, y,
  usum, urate, pf, flmins, flminr, isd, intr, family
) {
  getsr <- switch(family,
    gaussian = .Fortran("getsr", nobs, nvars, nsum, nrate,
      usum = usum, urate = urate, x,
      y, pf, flmins, flminr, isd, intr, PACKAGE = "sulnet"
    ),
    binomial = .Fortran("getsrlog", nobs, nvars, nsum, nrate,
      usum = usum, urate = urate, x,
      y, pf, flmins, flminr, isd, intr, PACKAGE = "sulnet"
    )
  )
  usum <- as.double(getsr$usum)
  urate <- as.double(getsr$urate)
  list(
    usum = usum, urate = urate
  )
}
