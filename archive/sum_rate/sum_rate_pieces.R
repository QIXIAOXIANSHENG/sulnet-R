## Archived 2026-12-07 with the sum_rate method: the sum-rate grid setup
## (formerly R/getlambdaR.r), output unpacking (formerly R/utilities.R) and
## coefficient interpolation helper (formerly R/coef.sunipath.r).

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

#' Unpack a native sum-rate coefficient grid
#'
#' Convert compressed native theta arrays to sparse coefficient matrices and
#'   preserve grid coordinates and the computed traversal path.
#'
#' @details Native arrays are column-major: active coefficients vary fastest,
#'   then sum, then rate. Predictor indices in itheta are one-based. Only the
#'   first napenalty rows of apenalty identify computed grid cells, except
#'   cells with a negative ntheta, which the solver skipped for exceeding pmax
#'   (they are also dropped from penalty.path); traversal
#'   order need not match the rectangular storage order. Invalid counts, indices
#'   or grid matches stop. Positive native errors stop and negative errors warn
#'   before partial output is returned. Uncomputed cells have NA intercepts,
#'   degrees of freedom and active-set counts, but zero sparse slope
#'   placeholders. The traversal metadata appends zeta = sum/(1 + rate) and tau
#'   = sum * (rate - 1)/(1 + rate); these are the common-factor L1 and extra
#'   negative-penalty coordinates.
#'
#' @param fit List returned by the corresponding native grid solver, including
#'   grid dimensions and vectors, napenalty, theta0, theta, itheta, ntheta,
#'   apenalty, and jerr.
#' @param maxit Pass limit used to format native convergence messages.
#' @param pmax Leading dimension of the compressed native coefficient arrays.
#' @param nvars Number of predictors in the full design.
#' @param vnames Predictor names for coefficient matrix rows.
#' @return A list containing theta (one nvars by first-grid-length sparse matrix
#'   per second-coordinate value), theta0 and df matrices, dim, the sum and rate
#'   vectors, ntheta, napenalty, a logical computed matrix, and penalty.path.
#'   Theta coefficients refer to the transformed predictors, before
#'   reconstruction.
#' @noRd
getoutputSR <- function(fit, maxit, pmax, nvars, vnames, perlevel = FALSE) {
  nsum <- as.integer(fit$nsum[1L])
  nrate <- as.integer(fit$nrate[1L])

  sum <- as.numeric(fit$usum[seq_len(nsum)])
  rate <- as.numeric(fit$urate[seq_len(nrate)])

  npenalty <- nsum * nrate
  napenalty <- as.integer(fit$napenalty[1L])

  if (napenalty < 0L || napenalty > npenalty) {
    stop("invalid napenalty returned by suniZTNET", call. = FALSE)
  }

  ## ------------------------------------------------------------
  ## Check Fortran error
  ## ------------------------------------------------------------
  grid_err(fit$jerr, maxit, pmax, perlevel)

  ## ------------------------------------------------------------
  ## Names
  ## ------------------------------------------------------------
  sumnames <- paste0("l", seq_len(nsum) - 1L)
  ratenames <- paste0("a", seq_len(nrate) - 1L)

  ## ------------------------------------------------------------
  ## ntheta
  ##
  ## Fortran:
  ##   ntheta(nsum, nrate)
  ##
  ## Note that ntheta is the number of variables in the active set,
  ## not necessarily the number of nonzero theta values.
  ## ------------------------------------------------------------
  ntheta <- matrix(
    as.integer(fit$ntheta[seq_len(npenalty)]),
    nrow = nsum,
    ncol = nrate,
    dimnames = list(sumnames, ratenames)
  )

  ## ------------------------------------------------------------
  ## theta0
  ##
  ## Fortran:
  ##   theta0(1, nsum, nrate)
  ##
  ## Since the first dimension is 1, its R vectorization is
  ## equivalent to an nsum x nrate matrix.
  ## ------------------------------------------------------------
  theta0 <- matrix(
    as.numeric(fit$theta0[seq_len(npenalty)]),
    nrow = nsum,
    ncol = nrate,
    dimnames = list(sumnames, ratenames)
  )

  ## ------------------------------------------------------------
  ## Penalty traversal path
  ##
  ## apenalty(l, 1) = sum
  ## apenalty(l, 2) = rate
  ##
  ## Only rows 1:napenalty are valid.
  ## ------------------------------------------------------------
  apenalty <- matrix(
    as.numeric(fit$apenalty[seq_len(2L * npenalty)]),
    nrow = npenalty,
    ncol = 2L
  )
  colnames(apenalty) <- c("sum", "rate")

  if (napenalty > 0L) {
    penalty.path <- apenalty[seq_len(napenalty), , drop = FALSE]
    rownames(penalty.path) <- paste0(
      "p",
      seq_len(napenalty) - 1L
    )
  } else {
    penalty.path <- apenalty[FALSE, , drop = FALSE]
  }
  penalty.path <- cbind(
    penalty.path,
    zeta = penalty.path[, "sum"] /
      (1 + penalty.path[, "rate"]),
    tau = penalty.path[, "sum"] *
      (penalty.path[, "rate"] - 1) / (1 + penalty.path[, "rate"])
  )

  ## ------------------------------------------------------------
  ## Determine which grid points were actually computed.
  ##
  ## Normally all entries are TRUE. This is mainly needed when
  ## suniZTNET returns partial results after a non-fatal error.
  ## ------------------------------------------------------------
  computed <- matrix(
    FALSE,
    nrow = nsum,
    ncol = nrate,
    dimnames = list(sumnames, ratenames)
  )

  if (napenalty > 0L) {
    iz.path <- match(penalty.path[, 1L], sum)
    it.path <- match(penalty.path[, 2L], rate)

    if (anyNA(iz.path) || anyNA(it.path)) {
      stop(
        "apenalty returned by suniZTNET does not match usum/urate",
        call. = FALSE
      )
    }

    ## Cells skipped for exceeding pmax carry a negative ntheta; they stay
    ## uncomputed and are dropped from the reported path.
    cells <- cbind(iz.path, it.path)
    done <- ntheta[cells] >= 0L
    computed[cells[done, , drop = FALSE]] <- TRUE
    penalty.path <- penalty.path[done, , drop = FALSE]
  }

  ## Uncomputed intercepts should not look like valid zero models.
  theta0[!computed] <- NA_real_

  ## ------------------------------------------------------------
  ## df:
  ##   rows    = sum
  ##   columns = rate
  ##
  ## Important:
  ## ntheta is the active-set size, whereas df is the actual
  ## number of nonzero theta coefficients.
  ## ------------------------------------------------------------
  df <- matrix(
    NA_integer_,
    nrow = nsum,
    ncol = nrate,
    dimnames = list(sumnames, ratenames)
  )

  ## ------------------------------------------------------------
  ## theta:
  ##
  ## theta[[it]] is an nvars x nsum dgCMatrix for rate[it].
  ##
  ## Rows    = variables
  ## Columns = sum values
  ##
  ## We intentionally do NOT first convert fit$theta and fit$itheta
  ## into dense 3D R arrays. Direct linear indexing avoids an
  ## unnecessary large memory copy.
  ## ------------------------------------------------------------
  theta <- vector("list", nrate)
  names(theta) <- ratenames

  for (it in seq_len(nrate)) {
    i.parts <- vector("list", nsum)
    j.parts <- vector("list", nsum)
    x.parts <- vector("list", nsum)

    for (iz in seq_len(nsum)) {
      if (!computed[iz, it]) {
        next
      }

      nk <- ntheta[iz, it]

      if (is.na(nk) || nk < 0L || nk > pmax) {
        stop(
          "invalid ntheta returned by suniZTNET",
          call. = FALSE
        )
      }

      if (nk == 0L) {
        df[iz, it] <- 0L
        next
      }

      ## Fortran array:
      ##
      ##   theta(pmax, nsum, nrate)
      ##   itheta(pmax, nsum, nrate)
      ##
      ## R/Fortran both use column-major ordering, so the beginning
      ## of cell (iz, it) is:
      ##
      ##   pmax * ((iz - 1) + nsum * (it - 1))
      ##
      offset <- pmax * (
        (iz - 1L) +
          nsum * (it - 1L)
      )

      pos <- offset + seq_len(nk)

      rows <- as.integer(fit$itheta[pos])
      vals <- as.numeric(fit$theta[pos])

      if (any(rows < 1L | rows > nvars)) {
        stop(
          "invalid itheta returned by suniZTNET",
          call. = FALSE
        )
      }

      ## ntheta is active-set size. Some variables in that active
      ## set may have returned to exactly zero.
      keep <- abs(vals) > 0

      df[iz, it] <- sum(keep)

      if (any(keep)) {
        i.parts[[iz]] <- rows[keep]
        j.parts[[iz]] <- rep.int(iz, sum(keep))
        x.parts[[iz]] <- vals[keep]
      }
    }

    ii <- as.integer(
      unlist(i.parts, use.names = FALSE)
    )
    jj <- as.integer(
      unlist(j.parts, use.names = FALSE)
    )
    xx <- as.numeric(
      unlist(x.parts, use.names = FALSE)
    )

    theta[[it]] <- Matrix::sparseMatrix(
      i = ii,
      j = jj,
      x = xx,
      dims = c(nvars, nsum),
      dimnames = list(vnames, sumnames)
    )
  }

  ## ntheta from an uncomputed grid point should also not be
  ## interpreted as a valid active-set size.
  ntheta[!computed] <- NA_integer_

  list(
    theta0 = theta0,
    theta = theta,
    df = df,
    dim = c(nvars, nsum, nrate),
    sum = sum,
    rate = rate,
    ntheta = ntheta,
    napenalty = napenalty,
    computed = computed,
    penalty.path = penalty.path
  )
}


pen_sr <- function(object, penalty1, penalty2) {
  if (!is.null(penalty1)) {
    pen1 <- lambda.interp(object$sum, penalty1)
  } else {
    pen1 <- list(
      left = seq_along(object$sum),
      frac = rep(1, length(object$sum)),
      right = seq_along(object$sum)
    )
  }
  if (!is.null(penalty2)) {
    pen2 <- lambda.interp(object$rate, penalty2)
  } else {
    pen2 <- list(
      left = seq_along(object$rate),
      frac = rep(1, length(object$rate)),
      right = seq_along(object$rate)
    )
  }
  return(list(pen1 = pen1, pen2 = pen2))
}
