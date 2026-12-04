## Penalized logistic regression path for sulnet(family = "binomial").
## Adapted from gcdnet (dev/logitpath): the native solver is loglassoNET,
## coordinate majorization descent for the logistic loss with L1 and
## quadratic penalties, y coded in {-1, 1}.
logitpath <- function(x, y, nlam, flmin, ulam, isd, intr, eps, dfmax, pmax, jd,
                      pf, pf2, maxit, lam2, nobs, nvars, vnames) {
  ################################################################################
  ## data setup
  y <- as.double(y)
  if (!all(y %in% c(-1, 1))) {
    stop("y should be coded -1 and 1")
  }
  storage.mode(x) <- "double"
  ################################################################################
  ## call Fortran core
  fit <- .Fortran("loglassoNET", lam2, nobs, nvars, x, y, jd, pf,
    pf2, dfmax, pmax, nlam, flmin, ulam, eps, isd, intr, maxit,
    nalam = integer(1), b0 = double(nlam),
    beta = double(pmax * nlam), ibeta = integer(pmax),
    nbeta = integer(nlam), alam = double(nlam),
    npass = integer(1), jerr = integer(1), PACKAGE = "sulnet"
  )
  ################################################################################
  ## output
  outlist <- getoutput(fit, maxit, pmax, nvars, vnames)
  outlist <- c(outlist, list(npasses = fit$npass, jerr = fit$jerr))
  class(outlist) <- c("logitpath")
  outlist
}

#' Cross-validation loss of a logistic sulnet path
#'
#' Internal scorer called by \code{\link{cv.sulnet}} for
#'   \code{family = "binomial"} fits.
#'
#' @param outlist Training-fold fits.
#' @param lambda Full-data lambda sequence.
#' @param x,y Full data; \code{y} is recoded to -1 and 1 as in the fit.
#' @param foldid Fold labels.
#' @param pred.loss \code{"loss"} (default), the deviance
#'   \eqn{2\log(1 + e^{-yf})} with the link clipped to
#'   \eqn{|f| \le \log(10^5 - 1)}, or \code{"misclass"}.
#' @param ... Ignored.
#' @return A list with \code{cvm}, \code{cvsd} and \code{name}.
#' @keywords internal
#' @export
cv.logitpath <- function(outlist, lambda, x, y, foldid, pred.loss, ...) {
  typenames <- c(misclass = "Misclassification Error", loss = "Binomial Deviance")
  if (pred.loss == "default") {
    pred.loss <- "loss"
  }
  if (!match(pred.loss, c("misclass", "loss"), FALSE)) {
    warning("Only 'misclass' and 'loss' available for logistic regression; 'loss' used")
    pred.loss <- "loss"
  }
  prob_min <- 1e-05
  fmax <- log(1 / prob_min - 1)
  fmin <- -fmax
  y <- factor(y)
  y <- c(-1, 1)[as.integer(y)]
  nfolds <- max(foldid)
  predmat <- matrix(NA, length(y), length(lambda))
  for (i in seq(nfolds)) {
    which <- foldid == i
    fitobj <- outlist[[i]]
    preds <- predict(fitobj, x[which, , drop = FALSE], type = "link")
    nlami <- length(outlist[[i]]$lambda)
    predmat[which, seq(nlami)] <- preds
  }
  predmat <- pmin(pmax(predmat, fmin), fmax)
  cvraw <- switch(pred.loss,
    loss = 2 * log(1 + exp(-y * predmat)),
    misclass = (y != ifelse(predmat > 0, 1, -1))
  )
  N <- length(y) - apply(is.na(predmat), 2, sum)
  cvm <- apply(cvraw, 2, mean, na.rm = TRUE)
  cvsd <- sqrt(apply(scale(cvraw, cvm, FALSE)^2,
    2, mean,
    na.rm = TRUE
  ) / (N - 1))
  list(cvm = cvm, cvsd = cvsd, name = typenames[pred.loss])
}

#' Coefficients of a logistic sulnet path
#'
#' @param object A \code{logitpath} fit (from \code{sulnet(family =
#'   "binomial")}).
#' @param s Optional lambda values; coefficients are interpolated linearly
#'   between fitted values.
#' @param type \code{"coefficients"} or \code{"nonzero"}.
#' @param ... Ignored.
#' @return A sparse (p + 1) by length(s) matrix, intercept first, or the
#'   nonzero indices.
#' @keywords internal
#' @export
coef.logitpath <- function(object, s = NULL,
                           type = c("coefficients", "nonzero"), ...) {
  type <- match.arg(type)
  b0 <- t(as.matrix(object$b0))
  rownames(b0) <- "(Intercept)"
  nbeta <- rbind2(b0, object$beta)
  if (!is.null(s)) {
    vnames <- dimnames(nbeta)[[1]]
    dimnames(nbeta) <- list(NULL, NULL)
    lambda <- object$lambda
    lamlist <- lambda.interp(lambda, s)
    nbeta <- nbeta[, lamlist$left, drop = FALSE] %*%
      Diagonal(x = lamlist$frac) +
      nbeta[, lamlist$right, drop = FALSE] %*%
      Diagonal(x = 1 - lamlist$frac)
    dimnames(nbeta) <- list(vnames, paste(seq(along = s)))
  }
  if (type == "coefficients") {
    return(nbeta)
  }
  if (type == "nonzero") {
    return(nonzero(nbeta[-1, , drop = FALSE], bystep = TRUE))
  }
}

#' Predictions of a logistic sulnet path
#'
#' @param object A \code{logitpath} fit.
#' @param newx Matrix of new predictor values.
#' @param s Optional lambda values, interpolated as in \code{coef}.
#' @param type \code{"class"} (-1 or 1) or \code{"link"} (the log-odds of
#'   the second class).
#' @param ... Ignored.
#' @return A matrix with one column per lambda value.
#' @keywords internal
#' @export
predict.logitpath <- function(object, newx, s = NULL, type = c("class", "link"),
                              ...) {
  type <- match.arg(type)
  nbeta <- coef.logitpath(object, s = s)
  nfit <- as.matrix(as.matrix(cbind2(1, newx)) %*% nbeta)
  switch(type,
    link = nfit,
    class = ifelse(nfit > 0, 1, -1)
  )
}
