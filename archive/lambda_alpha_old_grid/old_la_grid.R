## Archived 2026-12-07: setup of the old automatic lambda-alpha grid (getla,
## getlalog in archive/lambda_alpha_old_grid/old_la_grids.f90), formerly in
## R/getlambdaR.r. Replaced by the ratio grid.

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
