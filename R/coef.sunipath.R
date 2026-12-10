#' Extract original or intermediate coefficients on a penalty grid
#'
#' Select and interpolate coefficients from a two-dimensional univariate-guided
#'   fit.
#'
#' @details Coefficients are interpolated linearly in each grid coordinate, with
#'   out-of-range requests clamped to the fitted endpoints. The requested
#'   coordinates form a Cartesian grid. For a zeta-tau fit, a requested tau
#'   is placed within each zeta row: every tau at or above that row's
#'   saturation value (\code{tau.sat}) gives the sign-constrained fit, and a
#'   tau value of the grid gives its own cell. For a lambda-alpha ratio grid
#'   (lambda an nlambda by nalpha matrix), a requested (lambda, alpha) is
#'   placed by its positive multiplier \eqn{\zeta = \lambda(1 - \alpha)}
#'   between two rows of the grid and, within each row, by its threshold
#'   ratio \eqn{\alpha/(1 - \alpha)}, where every ratio at or above that row's
#'   saturation value (from \code{alpha.sat}) gives the fit of the largest
#'   alpha; a grid cell gives its own fit. Original-predictor coefficients are
#'   \eqn{\gamma_j = \beta_j\theta_j}; their intercept is \eqn{\gamma_0 =
#'   \theta_0 + \sum_j \beta_{0j}\theta_j}.
#'
#' @param object Object inheriting from \code{sunipath}, including a
#'   \code{suni2D} fit.
#' @param penalty1 Values of the first grid coordinate: zeta or lambda
#'   according to \code{object$method}. \code{NULL} uses the fitted grid.
#' @param penalty2 Values of the second grid coordinate: tau or alpha
#'   according to \code{object$method}. \code{NULL} uses the fitted grid.
#' @param type \code{"coefficients"} returns reconstructed gamma coefficients,
#'   \code{"inner"} returns theta coefficients on the transformed design, and
#'   \code{"nonzero"} returns nonzero gamma indices excluding the intercept.
#'   Default is \code{"coefficients"}.
#' @param ... Additional arguments, currently unused.
#'
#' @return A list with one element per selected second-coordinate value.
#'   Coefficient elements are (p + 1) by selected-first-coordinate matrices with
#'   intercepts first. Nonzero output is a list of index lists by
#'   first-coordinate value.
#' @importFrom methods rbind2
#' @import Matrix
#' @note Nonzero-index results are computed with apply and may simplify to
#'   vectors or arrays for small or equally sized selections.
#' @method coef sunipath
#' @export
coef.sunipath <- function(
  object, penalty1 = NULL, penalty2 = NULL,
  type = c("coefficients", "nonzero", "inner"), ...
) {
  type <- match.arg(type)

  using <- object$method
  ## requested tau values: per-row interpolation that knows where each zeta
  ## row saturates (see coefZTrows)
  if (using == "zeta_tau" && !is.null(penalty2) &&
    (is.matrix(object$tau) || !is.null(object$tau.sat))) {
    return(coefZTrows(object, penalty1, penalty2, type))
  }
  ## requested penalties on a lambda-alpha ratio grid (lambda matrix): rows
  ## share zeta = lambda * (1 - alpha), see coefLArows
  if (using == "lambda_alpha" && is.matrix(object$lambda) &&
    (!is.null(penalty1) || !is.null(penalty2))) {
    return(coefLArows(object, penalty1, penalty2, type))
  }
  pen <- switch(using,
    zeta_tau = pen_zt(object, penalty1, penalty2),
    lambda_alpha = pen_la(object, penalty1, penalty2)
  )

  if (type == "inner") {
    theta0 <- Diagonal(x = pen$pen1$frac) %*%
      object$inner$theta0[pen$pen1$left, pen$pen2$left, drop = FALSE] %*%
      Diagonal(x = pen$pen2$frac) +
      Diagonal(x = pen$pen1$frac) %*%
      object$inner$theta0[pen$pen1$left, pen$pen2$right, drop = FALSE] %*%
      Diagonal(x = 1 - pen$pen2$frac) +
      Diagonal(x = 1 - pen$pen1$frac) %*%
      object$inner$theta0[pen$pen1$right, pen$pen2$left, drop = FALSE] %*%
      Diagonal(x = pen$pen2$frac) +
      Diagonal(x = 1 - pen$pen1$frac) %*%
      object$inner$theta0[pen$pen1$right, pen$pen2$right, drop = FALSE] %*%
      Diagonal(x = 1 - pen$pen2$frac)
    nz <- length(pen$pen1$frac)
    W <- Matrix::sparseMatrix(
      i = c(pen$pen1$left, pen$pen1$right),
      j = rep(seq_len(nz), 2L),
      x = c(pen$pen1$frac, 1 - pen$pen1$frac),
      dims = c(ncol(object$inner$theta[[1L]]), nz)
    )
    ## Interpolate coefficients and combine with intercept
    theta <- lapply(seq_along(pen$pen2$frac), function(j) {
      t1 <- pen$pen2$left[j]
      t2 <- pen$pen2$right[j]
      b <- pen$pen2$frac[j]
      g <- (b * object$inner$theta[[t1]] +
        (1 - b) * object$inner$theta[[t2]]) %*% W
      rbind(theta0[, j], g)
    })
    names(theta) <- paste0(
      strsplit(using, "_")[[1]][2],
      seq_along(theta)
    )
    return(theta)
  } else {
    gamma0 <- Diagonal(x = pen$pen1$frac) %*%
      object$gamma0[pen$pen1$left, pen$pen2$left, drop = FALSE] %*%
      Diagonal(x = pen$pen2$frac) +
      Diagonal(x = pen$pen1$frac) %*%
      object$gamma0[pen$pen1$left, pen$pen2$right, drop = FALSE] %*%
      Diagonal(x = 1 - pen$pen2$frac) +
      Diagonal(x = 1 - pen$pen1$frac) %*%
      object$gamma0[pen$pen1$right, pen$pen2$left, drop = FALSE] %*%
      Diagonal(x = pen$pen2$frac) +
      Diagonal(x = 1 - pen$pen1$frac) %*%
      object$gamma0[pen$pen1$right, pen$pen2$right, drop = FALSE] %*%
      Diagonal(x = 1 - pen$pen2$frac)

    nz <- length(pen$pen1$frac)
    W <- Matrix::sparseMatrix(
      i = c(pen$pen1$left, pen$pen1$right),
      j = rep(seq_len(nz), 2L),
      x = c(pen$pen1$frac, 1 - pen$pen1$frac),
      dims = c(ncol(object$gamma[[1L]]), nz)
    )
    ## Interpolate coefficients and combine with intercept
    gamma <- lapply(seq_along(pen$pen2$frac), function(j) {
      t1 <- pen$pen2$left[j]
      t2 <- pen$pen2$right[j]
      b <- pen$pen2$frac[j]
      g <- (b * object$gamma[[t1]] +
        (1 - b) * object$gamma[[t2]]) %*% W
      g <- rbind(gamma0[, j], g)
      colnames(g) <- paste0(strsplit(using, "_")[[1]][1], seq_len(ncol(g)))
      g
    })
    names(gamma) <- paste0(
      strsplit(using, "_")[[1]][2],
      seq_along(gamma)
    )
    if (type == "coefficients") {
      return(gamma)
    }
    if (type == "nonzero") {
      return(lapply(gamma, function(x) {
        nonzero(x[-1, , drop = FALSE], bystep = TRUE)
      }))
    }
  }
}

## A tau matrix (zeta-dependent tau grid) reaches here only with penalty2 =
## NULL, which selects every tau column; requested tau values go through
## coefZTrows.
pen_zt <- function(object, penalty1, penalty2) {
  if (!is.null(penalty1)) {
    pen1 <- lambda.interp(object$zeta, penalty1)
  } else {
    pen1 <- list(
      left = seq_along(object$zeta),
      frac = rep(1, length(object$zeta)),
      right = seq_along(object$zeta)
    )
  }
  ntau <- if (is.matrix(object$tau)) ncol(object$tau) else length(object$tau)
  if (!is.null(penalty2)) {
    pen2 <- tau.interp(object$tau, penalty2)
  } else {
    pen2 <- list(
      left = seq_len(ntau),
      frac = rep(1, ntau),
      right = seq_len(ntau)
    )
  }
  return(list(pen1 = pen1, pen2 = pen2))
}
## A lambda matrix (ratio grid) reaches here only with penalty1 = penalty2 =
## NULL, which selects every cell; requested penalties go through coefLArows.
pen_la <- function(object, penalty1, penalty2) {
  nlam <- NROW(object$lambda)
  if (!is.null(penalty1)) {
    pen1 <- lambda.interp(object$lambda, penalty1)
  } else {
    pen1 <- list(
      left = seq_len(nlam),
      frac = rep(1, nlam),
      right = seq_len(nlam)
    )
  }
  if (!is.null(penalty2)) {
    pen2 <- lambda.interp(object$alpha, penalty2)
  } else {
    pen2 <- list(
      left = seq_along(object$alpha),
      frac = rep(1, length(object$alpha)),
      right = seq_along(object$alpha)
    )
  }
  return(list(pen1 = pen1, pen2 = pen2))
}
