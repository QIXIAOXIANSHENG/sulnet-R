#' Cross-validate a suni2D fit
#'
#' Refit the model on training folds and summarize held-out prediction loss over
#'   its penalty grid.
#'
#' @details Fit once on all observations, then once per training fold. Ties at
#'   the minimum favor the larger second-coordinate value, then the larger
#'   first-coordinate value. For a rectangular \code{"lambda_alpha"} grid (a
#'   lambda vector shared by every alpha) the one-standard-error rule
#'   searches the eligible region at least as strongly penalized in both
#'   coordinates, favoring the larger alpha first.
#'
#'   For \code{"zeta_tau"} every tau at or above the saturation value
#'   \eqn{\tau_{sat}(\zeta)} (\code{tau.sat} of the fit) gives the
#'   sign-constrained fit, so the one-standard-error rule works with the
#'   effective tau \eqn{t = \min(\tau, \tau_{sat}(\zeta))}. A cell is
#'   eligible when its loss is within one standard error of the minimum, its
#'   zeta is at least that of the minimum, and its negative threshold
#'   \eqn{\zeta + \kappa t} is at least that of the minimum, where
#'   \eqn{\kappa} (\code{kappa} of the fit) is the median of
#'   \code{pf3}/\code{pf1} (1 for the default factors). Among the eligible
#'   cells the rule takes the largest share of the way to sign saturation,
#'   \eqn{t/\tau_{sat}(\zeta)} (1 for a sign-constrained fit), then the
#'   smallest zeta (the closest to the minimum's, so the rule moves zeta only
#'   as far as needed to reach that share), then the largest tau.
#'
#'   For the lambda-alpha ratio grid (\code{lambda} an nlambda by nalpha
#'   matrix, the default; see \code{\link{suni2D}}) the same rule is used
#'   with the row multiplier \eqn{\zeta = \lambda(1 - \alpha)} in place of
#'   zeta and the threshold ratio \eqn{o = \alpha/(1 - \alpha)} in place of
#'   \eqn{1 + \tau/\zeta}: the effective ratio is \eqn{\min(o, o_{sat})},
#'   with the saturation ratio \eqn{o_{sat}} of the row from
#'   \code{alpha.sat}; the negative multiplier \eqn{\zeta\min(o, o_{sat})}
#'   must be at least that of the minimum, and the share of the way to sign
#'   saturation is \eqn{(o - 1)/(o_{sat} - 1)}. Ties go to the largest alpha.
#'
#'   A grid cell that the full-data fit or any fold did not compute (for
#'   example beyond \code{pmax} or the pass limit, or, for binomial fits, past
#'   the point where its second-coordinate value stopped early; see
#'   \code{\link{suni2D}}) has NA in \code{cvm} and
#'   \code{cvsd} and is never selected. The selected pairs are values of the
#'   full-data grid.
#'
#'   Every fold refits the full-data penalty grid, so each loss is averaged
#'   over fits at the same penalty pair. With \code{tau.grid =
#'   "negative_threshold"} (or a supplied \code{tau} matrix) the tau values
#'   depend on zeta: the folds refit the full-data zeta by position matrix,
#'   and \code{cvm} has one row per position m, from M = \code{ntau} - 1 (the
#'   largest tau, Inf) down to 0 (the smallest, 0). Cell (zeta, m) is the
#'   full-data pair (zeta, \code{tau[zeta, m]}) in every fold. The
#'   minimum and one-standard-error searches run over (zeta, position), and
#'   the reported tau is the full-data value of the selected cell.
#'   Likewise the folds refit the full-data lambda matrix and alpha vector of
#'   a ratio grid (as a supplied grid, so the largest alpha is fitted as that
#'   alpha rather than as the sign-constrained fit), and \code{cvm} has one
#'   column per row of the grid (its zeta) and one row per alpha.
#'
#' @param x Predictor matrix with observations in rows and predictors in
#'   columns; coerced to a dense matrix by the fitting function.
#' @param y Response with one observation per row of \code{x}.
#' @param pred.loss Loss selector. For \code{family = "gaussian"} the loss is
#'   squared error, and \code{"misclass"} produces a warning and falls back to
#'   \code{"loss"}. For \code{family = "binomial"}, \code{"loss"} (the default)
#'   is the deviance \eqn{2\log(1 + e^{-yf})} with the link \eqn{f} clipped to
#'   \eqn{|f| \le \log(10^5 - 1)}; \code{"misclass"} is the
#'   misclassification rate; \code{"Brier"} is the Brier Score
#'   \eqn{\left(\hat{p} - \frac{y+1}{2}\right)^2}
#' @param nfolds Number of folds when \code{foldid} is omitted; default 5.
#' @param foldid Optional length-n vector of fold labels in 1 through the number
#'   of folds. Its maximum replaces \code{nfolds}. Otherwise labels are randomly
#'   sampled with approximately equal fold sizes.
#' @param zeta Optional zeta grid for the corresponding parameterization, passed
#'   to \code{suni2D}. The full-data fitted grid is reused in training folds.
#' @param tau Optional tau grid (vector or zeta by tau matrix) for the
#'   corresponding parameterization, passed to \code{suni2D}. The full-data
#'   fitted grid is reused in training folds.
#' @param lambda Optional lambda grid (vector or nlambda by nalpha matrix)
#'   for \code{method = "lambda_alpha"}, passed to \code{suni2D}. The
#'   full-data fitted grid is reused in training folds.
#' @param alpha Optional alpha grid for \code{method = "lambda_alpha"}, passed
#'   to \code{suni2D}. The full-data fitted grid is reused in training folds.
#' @param method Grid coordinates: \code{"zeta_tau"} or \code{"lambda_alpha"}.
#' @param ... Additional arguments passed to \code{suni2D} for the full-data and
#'   training-fold fits. With a character \code{beta} (such as \code{"lasso"}) the
#'   first-stage fit is refitted in every training fold, tuned on the
#'   remaining folds of \code{foldid} (the full-data fit on \code{foldid}
#'   itself, unless \code{prior.control$foldid} is given).
#'
#' @return A list of class \code{cv.suni2D} with components:
#'   \describe{
#'     \item{Penalty coordinates}{The full-data grid, named according to
#'       \code{method}: \code{zeta} and \code{tau}, or \code{lambda} and
#'       \code{alpha}. For the negative-threshold grid (or a supplied tau
#'       matrix) \code{tau} is the full-data zeta by position matrix. For a
#'       lambda-alpha ratio grid \code{lambda} is the nlambda by nalpha
#'       matrix, and \code{zeta} holds the row multipliers.}
#'     \item{cvm}{Matrix of mean held-out losses. columns correspond to the
#'       first penalty coordinate (for a ratio grid, to its rows) and rows to
#'       the second (for a tau matrix, to the positions M, ..., 0).}
#'     \item{cvsd}{Matrix of estimated standard errors for \code{cvm}, computed
#'       per observation as \eqn{\sqrt{\operatorname{mean}_i (L_i -
#'       \mathrm{cvm})^2 / (N - 1)}}. This is generally smaller than a per-fold
#'       standard error such as the default of \code{cv.glmnet}.}
#'     \item{cvupper}{Matrix equal to \code{cvm + cvsd}.}
#'     \item{cvlower}{Matrix equal to \code{cvm - cvsd}.}
#'     \item{name}{Name of the cross-validation loss.}
#'     \item{suni2D.fit}{The \code{suni2D} fit to all observations.}
#'     \item{cv.min}{A list of the penalty-coordinate pair attaining the
#'       minimum mean cross-validation loss. For a tau matrix it also holds
#'       the selected \code{position}, for a ratio grid the row multiplier
#'       \code{zeta}.}
#'     \item{cv.1se}{A list of the penalty-coordinate pair selected by the
#'       one-standard-error rule (see Details), with a \code{position} or
#'       \code{zeta} as for \code{cv.min}.}
#'   }
#'   In each loss matrix, second-coordinate values index rows and
#'   first-coordinate values index columns.
#'
#' @examples
#' set.seed(1)
#' nobs <- as.integer(100)
#' nvars <- as.integer(10)
#' x <- matrix(rnorm(nobs * nvars), nrow = nobs, ncol = nvars)
#' gamma <- c(rep(2, nvars / 2), rep(0, nvars / 2))
#' y <- as.double(rnorm(nobs)) + x %*% gamma
#' cvfit <- cv.suni2D(x, y, nfolds = 5, method = "lambda_alpha")
#'
#' @importFrom stats setNames
#' @export
cv.suni2D <- function(
  x, y, pred.loss = c("misclass", "loss", "Brier"),
  nfolds = 5, foldid, zeta = NULL, tau = NULL,
  lambda = NULL, alpha = NULL,
  method = c("zeta_tau", "lambda_alpha"), ...
) {
  if (missing(pred.loss)) {
    pred.loss <- "default"
  } else {
    pred.loss <- match.arg(pred.loss)
  }
  method <- match.arg(method)

  N <- nrow(x)
  y <- drop(y)
  if (missing(foldid)) {
    foldid <- sample(rep(seq(nfolds), length = N))
  } else {
    nfolds <- max(foldid)
  }
  dots <- list(...)
  ## character beta ("lasso", "ridge", ...): the first stage is tuned by CV on the
  ## same folds. The full-data fit uses foldid (or prior.control$foldid),
  ## and every training fold the remaining folds, so the prior is refitted
  ## honestly within each fold.
  data.prior <- is.character(dots$beta)
  if (data.prior) {
    pc <- dots$prior.control
    if (is.null(pc)) pc <- list()
    if (is.null(pc$foldid)) pc$foldid <- foldid
    prior.foldid <- pc$foldid
    dots$prior.control <- pc
  }
  suni2D.object <- do.call(suni2D, c(
    list(
      x = quote(x), y = quote(y), zeta = quote(zeta), tau = quote(tau),
      lambda = quote(lambda), alpha = quote(alpha), method = quote(method)
    ),
    dots
  ))
  method <- suni2D.object$method
  pen <- getpenalty(suni2D.object)
  ## Selections are reported on the full-data grid so that coef/predict hit
  ## computed cells exactly.
  pen.fit <- pen

  ## Tau values that depend on zeta (a zeta by position matrix, e.g. the
  ## negative-threshold grid): every training fold refits the full-data
  ## matrix, so cell (zeta_i, position m) is the same penalty pair in every
  ## fold. Positions M, ..., 0 (largest tau to smallest) index the cv rows.
  zt.rows <- method == "zeta_tau" && is.matrix(pen$pen2)
  ## Lambda-alpha ratio grid (lambda an nlambda by nalpha matrix whose rows
  ## share zeta = lambda * (1 - alpha)): every training fold refits the
  ## full-data lambda matrix and alpha vector, so cell (row k, alpha m) is
  ## the same penalty pair in every fold. The cv columns follow the rows
  ## (zeta), the cv rows the alphas.
  la.rows <- method == "lambda_alpha" && is.matrix(pen$pen1)
  dots$ntau <- NULL
  dots$nlambda <- NULL
  dots$nalpha <- NULL
  if (zt.rows) {
    position <- rev(seq_len(ncol(pen$pen2))) - 1L
    fold.pen <- list(zeta = pen$pen1, tau = unname(pen$pen2))
    pen <- list(pen1 = pen$pen1, pen2 = position)
    dots$tau.grid <- NULL
  } else if (la.rows) {
    fold.pen <- list(lambda = unname(pen$pen1), alpha = pen$pen2)
    pen <- list(pen1 = suni2D.object$zeta, pen2 = pen$pen2)
  } else {
    fold.pen <- setNames(pen, strsplit(method, "_")[[1]])
  }

  outlist <- as.list(seq(nfolds))
  for (i in seq(nfolds)) {
    which <- foldid == i
    y_sub <- y[!which]
    if (data.prior) {
      dots$prior.control$foldid <- as.integer(factor(prior.foldid[!which]))
    }
    args <- c(
      list(x = x[!which, , drop = FALSE], y = y_sub, method = method),
      fold.pen, # Dynamic arguments
      dots # Additional arguments
    )
    outlist[[i]] <- do.call(suni2D, args)
  }
  fun <- paste("cv", class(suni2D.object)[[2]], sep = ".")
  cvstuff <- do.call(fun, list(
    outlist, method, pen, x, y, foldid,
    pred.loss
  ))
  cvm <- cvstuff$cvm
  cvsd <- cvstuff$cvsd
  cvname <- cvstuff$name
  ## Cells the full-data fit did not compute cannot be selected either.
  uncomputed <- t(is.na(suni2D.object$gamma0))
  cvm[uncomputed] <- NA
  cvsd[uncomputed] <- NA
  if (all(is.na(cvm))) {
    stop("no penalty combination was computed by the full-data fit and ",
      "every fold",
      call. = FALSE
    )
  }
  if (zt.rows) {
    ## select by position, then report the full-data (zeta, tau) cell
    lamin <- getmin2D(pen$pen1, pen$pen2, cvm, cvsd, method)
    to.cell <- function(sel) {
      k <- match(sel[[1L]], pen.fit$pen1)
      list(
        zeta = sel[[1L]],
        tau = unname(pen.fit$pen2[k, match(sel[[2L]], pen$pen2)]),
        position = sel[[2L]]
      )
    }
    lamin <- lapply(lamin, to.cell)
  } else if (la.rows) {
    ## select by (zeta, alpha), then report the full-data (lambda, alpha) cell
    la.cell <- function(k, m) {
      list(
        lambda = unname(pen.fit$pen1[k, m]), alpha = pen.fit$pen2[m],
        zeta = pen$pen1[k]
      )
    }
    sel <- getmin2D(pen$pen1, pen$pen2, cvm, cvsd, method)$cv.min
    kmin <- match(sel[[1L]], pen$pen1)
    amin <- match(sel[[2L]], pen$pen2)
    ## one-standard-error rule of the zeta-tau grid with tau = zeta * (o - 1)
    ## for the threshold ratio o = alpha / (1 - alpha), so that the negative
    ## multiplier zeta * o plays the part of zeta + tau (see Details)
    odds <- pen$pen2 / (1 - pen$pen2)
    asat <- suni2D.object$alpha.sat
    osat <- asat / (1 - asat)
    se <- get1seZT(
      pen$pen1, outer(pen$pen1, odds - 1), pen$pen1 * (pmax(osat, 1) - 1),
      1, cvm, cvsd, kmin, amin, index = TRUE
    )
    lamin <- list(cv.min = la.cell(kmin, amin), cv.1se = la.cell(se$k, se$a))
  } else {
    lamin <- getmin2D(pen.fit$pen1, pen.fit$pen2, cvm, cvsd, method)
  }
  if (method == "zeta_tau") {
    ## one-standard-error rule on effective tau (see Details)
    kmin <- match(lamin$cv.min$zeta, pen.fit$pen1)
    amin <- if (zt.rows) {
      match(lamin$cv.min$position, pen$pen2)
    } else {
      match(lamin$cv.min$tau, pen.fit$pen2)
    }
    lamin$cv.1se <- get1seZT(
      pen.fit$pen1, pen.fit$pen2, suni2D.object$tau.sat,
      suni2D.object$kappa, cvm, cvsd, kmin, amin
    )
  }
  out <- c(
    setNames(pen.fit, strsplit(method, "_")[[1]]),
    if (la.rows) list(zeta = pen$pen1),
    list(
      cvm = cvm, cvsd = cvsd, cvupper = cvm + cvsd,
      cvlower = cvm - cvsd, name = cvname,
      suni2D.fit = suni2D.object
    )
  )
  obj <- c(out, as.list(lamin))
  class(obj) <- "cv.suni2D"
  obj
}

getpenalty <- function(object) {
  method <- object$method
  penalty1 <- switch(method,
    zeta_tau = object$zeta,
    lambda_alpha = object$lambda
  )
  penalty2 <- switch(method,
    zeta_tau = object$tau,
    lambda_alpha = object$alpha
  )
  list(pen1 = penalty1, pen2 = penalty2)
}
