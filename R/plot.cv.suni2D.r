#' Plot a two-dimensional cross-validation surface for
#'   a \code{cv.suni2D} object.
#'
#' Show the mean validation loss, plus and minus one standard error, and the
#'   selected penalty pairs. Use a curve when there is only one
#'   second-coordinate value.
#'
#' @details On the axis of a zeta-tau fit, tau = 0 and tau = Inf are drawn one
#'   grid step below and above the other tau values; a negative-threshold tau
#'   grid is drawn by tau position instead. A lambda-alpha fit is drawn at
#'   the lambda and alpha of every cell (for a ratio grid each alpha has its
#'   own lambda path), or with \code{use_axis = "zeta_tau"} at zeta =
#'   lambda * (1 - alpha) and tau = lambda * (2 * alpha - 1), the zeta-tau
#'   coordinates for equal side factors, where tau = 0 (alpha = 0.5) is drawn
#'   one grid step below the other tau values. Mismatched grid dimensions
#'   produce an error.
#'
#' @param x A \code{cv.suni2D} object.
#' @param use_axis \code{"original"} uses the fitted parameterization;
#'   \code{"zeta_tau"} uses zeta-tau coordinates for a lambda-alpha fit.
#'   Default is \code{"original"}.
#'   Zeta, tau and lambda axes are logarithmic; alpha is linear on its
#'   original axis.
#' @param ... Additional arguments passed to \code{plotly::plot_ly} in the
#'   surface branch; unused by the single-curve branch.
#'
#' @return For a surface, prints and invisibly returns a plotly widget. For a
#'   curve, draws a base graphics plot and invisibly returns \code{NULL}.
#' @examples
#' set.seed(1)
#' nobs <- as.integer(50)
#' nvars <- as.integer(6)
#' x <- matrix(rnorm(nobs * nvars), nrow = nobs, ncol = nvars)
#' y <- drop(x[, 1] - x[, 2] + rnorm(nobs))
#' cvfit <- cv.suni2D(
#'   x, y, nfolds = 3, method = "lambda_alpha",
#'   nlambda = 8, alpha = c(0.6, 0.75, 0.9)
#' )
#'
#' # Plot using the fitted model's lambda-alpha coordinates (the default).
#' plot(cvfit)
#'
#' # Plot the same CV surface using the equivalent zeta-tau coordinates.
#' plot(cvfit, use_axis = "zeta_tau")
#' @import plotly
#' @importFrom graphics legend lines par
#' @export
plot.cv.suni2D <- function(
  x,
  use_axis = c("original", "zeta_tau"), ...
) {
  cvobj <- x
  method <- cvobj$suni2D.fit$method
  use_axis <- match.arg(use_axis)
  z <- cvobj$cvm
  uppersurf <- cvobj$cvupper
  lowersurf <- cvobj$cvlower
  penalty1 <- cvobj[[1L]]
  penalty2 <- cvobj[[2L]]
  is_surface <- length(penalty2) > 1L

  y.min <- cvobj$cv.min[[2]]
  y.1se <- cvobj$cv.1se[[2]]
  x.min <- cvobj$cv.min[[1]]
  x.1se <- cvobj$cv.1se[[1]]

  if (method == "zeta_tau") {
    xlab <- "log(zeta)"
    x <- log(cvobj$zeta)
    x.min <- log(x.min)
    x.1se <- log(x.1se)
    if (is.matrix(cvobj$tau)) {
      ## negative-threshold grid: losses are compared by tau position
      ylab <- "tau position (0: tau = 0, top: tau = Inf)"
      y <- rev(seq_len(ncol(cvobj$tau))) - 1L
      y.min <- cvobj$cv.min$position
      y.1se <- cvobj$cv.1se$position
    } else {
      ylab <- "log(tau)"
      if (any(cvobj$tau == 0 | is.infinite(cvobj$tau))) {
        ylab <- "log(tau); tau = 0 and Inf drawn one grid step beyond"
      }
      y <- ztTauAxis(cvobj$tau)
      y.min <- y[match(y.min, cvobj$tau)]
      y.1se <- y[match(y.1se, cvobj$tau)]
    }
  } else {
    ## lambda-alpha: cvm rows follow alpha, columns the lambda values (the
    ## rows of a ratio grid). Coordinates are matrices like cvm, since the
    ## lambda paths of a ratio grid differ between alphas.
    alpha <- cvobj$alpha
    lam <- cvobj$lambda
    if (nrow(z) != length(alpha) || ncol(z) != NROW(lam)) {
      stop("the CV surface dimensions do not match the penalty grid", call. = FALSE)
    }
    lmat <- if (is.matrix(lam)) {
      t(unname(lam))
    } else {
      matrix(lam, length(alpha), length(lam), byrow = TRUE)
    }
    amat <- matrix(alpha, nrow(lmat), ncol(lmat))
    if (use_axis == "original") {
      xlab <- "log(lambda)"
      ylab <- "alpha"
      x <- log(lmat)
      y <- amat
      x.min <- log(x.min)
      x.1se <- log(x.1se)
    } else {
      ## zeta = lambda * (1 - alpha), tau = lambda * (2 * alpha - 1): the
      ## zeta-tau coordinates for equal side factors
      xlab <- "log(zeta)"
      ylab <- "log(tau)"
      x <- log(lmat * (1 - amat))
      tau <- lmat * (2 * amat - 1)
      y <- laTauAxis(tau)
      if (any(tau == 0)) {
        ylab <- "log(tau); tau = 0 (alpha = 0.5) drawn one grid step below"
      }
      sel <- function(l, a) {
        k <- which(amat == a & lmat == l)[1L]
        c(x[k], y[k])
      }
      min.coordinates <- sel(x.min, y.min)
      one.se.coordinates <- sel(x.1se, y.1se)
      if (anyNA(c(min.coordinates, one.se.coordinates))) {
        stop("the selected CV penalty pair is not a cell of the grid",
          call. = FALSE
        )
      }
      x.min <- min.coordinates[1L]
      y.min <- min.coordinates[2L]
      x.1se <- one.se.coordinates[1L]
      y.1se <- one.se.coordinates[2L]
    }
  }

  if (is_surface) {
    fig <- plot_ly(
      x = x,
      y = y,
      z = z,
      type = "surface",
      colorscale = "Viridis",
      name = "CVM",
      ...
    ) %>%
      add_surface(
        x = x,
        y = y,
        z = uppersurf,
        opacity = 0.3,
        showscale = FALSE,
        name = "Upper CI",
        colorscale = list(c(0, 1), c("red", "red"))
      ) %>%
      add_surface(
        x = x,
        y = y,
        z = lowersurf,
        opacity = 0.3,
        showscale = FALSE,
        name = "Lower CI",
        colorscale = list(c(0, 1), c("blue", "blue"))
      ) %>%
      # inherit = FALSE keeps surface-only attributes (e.g. colorscale) set in
      # plot_ly() from propagating to the scatter3d traces
      add_trace(
        type = "scatter3d",
        mode = "lines",
        x = c(x.min, x.min),
        y = c(y.min, y.min),
        z = c(min(lowersurf, na.rm = TRUE), max(uppersurf, na.rm = TRUE)),
        line = list(color = "green", width = 6),
        name = "min line",
        inherit = FALSE
      ) %>%
      add_trace(
        type = "scatter3d",
        mode = "lines",
        x = c(x.1se, x.1se),
        y = c(y.1se, y.1se),
        z = c(min(lowersurf, na.rm = TRUE), max(uppersurf, na.rm = TRUE)),
        line = list(color = "orange", width = 6),
        name = "1se line",
        inherit = FALSE
      ) %>%
      layout(
        scene = list(
          xaxis = list(title = xlab),
          yaxis = list(title = ylab),
          zaxis = list(title = "cvm")
        )
      )

    print(fig)
    invisible(fig)
  } else {
    y_range <- range(c(z, as.vector(uppersurf), as.vector(lowersurf)), na.rm = TRUE)
    plot(as.vector(x), as.vector(z),
      type = "l", lwd = 2, col = "blue",
      xlab = xlab, ylab = "Mean CV Error",
      main = "Cross-Validation Curve", ylim = y_range
    )
    lines(as.vector(x), as.vector(uppersurf), col = "gray", lty = 2)
    lines(as.vector(x), as.vector(lowersurf), col = "gray", lty = 2)
    abline(v = x.min, col = "red", lty = 3, lwd = 2)
    abline(v = x.1se, col = "green", lty = 3, lwd = 2)

    legend("topright",
      legend = c("CV Error", "Upper/Lower CI", "min", "1se"),
      col = c("blue", "gray", "red", "green"), lty = c(1, 2, 3, 3), lwd = 2
    )
    invisible()
  }
}

## log(tau) for a plot axis, with tau = 0 and tau = Inf drawn one typical
## grid step below the smallest and above the largest positive finite value.
ztTauAxis <- function(tau) {
  y <- log(tau)
  fin <- is.finite(y)
  if (!any(fin)) {
    return(rev(seq_along(tau)) - 1)
  }
  step <- if (sum(fin) > 1L) stats::median(abs(diff(sort(y[fin])))) else 1
  y[tau == 0] <- min(y[fin]) - step
  y[is.infinite(tau)] <- max(y[fin]) + step
  y
}

## log(tau) of a lambda-alpha grid on the zeta-tau axis (a matrix with rows
## following alpha), with tau = 0 (alpha = 0.5) drawn one typical grid step
## along alpha below the smallest positive value.
laTauAxis <- function(tau) {
  y <- log(tau)
  fin <- is.finite(y)
  if (!any(fin) || !any(tau == 0)) {
    return(y)
  }
  d <- abs(diff(y))
  d <- d[is.finite(d)]
  step <- if (length(d)) stats::median(d) else 1
  y[tau == 0] <- min(y[fin]) - step
  y
}
