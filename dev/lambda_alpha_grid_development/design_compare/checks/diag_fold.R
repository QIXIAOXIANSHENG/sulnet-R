## Same cells, two solvers, one training fold of lin4 replicate 1.
if (nzchar(Sys.getenv("LA_RLIB"))) .libPaths(c(Sys.getenv("LA_RLIB"), .libPaths()))
suppressPackageStartupMessages({ library(MASS); library(sulnet) })
## Run from the package root; set LA_RLIB to the library holding sulnet.
source("dev/lambda_alpha_grid_development/design_compare/la_lib.R")
d <- get_data("lin4", 1)
cat("n =", nrow(d$x), " p =", ncol(d$x), "\n")
cal <- calibrate(d, "gaussian", 1e-4)
g <- build_grids(cal)
r <- g$r; z <- g$ratio$zeta; tau <- g$ratio$tau
obj <- function(xx, yy, cf, fit, zeta, t) {
  ## not used: objective needs pf; compare fits through predictions instead
}
for (where in c("full", "fold1")) {
  tr <- if (where == "full") rep(TRUE, nrow(d$x)) else d$foldid != 1
  xx <- d$x[tr, , drop = FALSE]; yy <- d$y[tr]
  for (eps in c(1e-8, 1e-14)) {
    t0 <- proc.time()[[3]]
    zt <- suni2D(xx, yy, method = "zeta_tau", zeta = z, tau = tau,
      standardize = FALSE, eps = eps)
    tz <- proc.time()[[3]] - t0
    for (m in c(1L, 5L, 10L, 15L, 20L)) {
      col <- length(r) + 1L - m
      al <- r[m] / (1 + r[m])
      t0 <- proc.time()[[3]]
      la <- suni2D(xx, yy, method = "lambda_alpha", lambda = z * (1 + r[m]),
        alpha = al, standardize = FALSE, eps = eps)
      tl <- proc.time()[[3]] - t0
      rows <- c(20L, 40L, 60L, 80L, 100L)
      dd <- sapply(rows, function(k) {
        a <- as.numeric(coef(zt, penalty1 = z[k], penalty2 = tau[k, col])[[1]])
        b <- as.numeric(coef(la, penalty1 = z[k] * (1 + r[m]), penalty2 = al)[[1]])
        pa <- a[1] + d$xtest %*% a[-1]; pb <- b[1] + d$xtest %*% b[-1]
        c(coef = max(abs(a - b)), pred = sqrt(mean((pa - pb)^2)),
          nzA = sum(a[-1] != 0), nzB = sum(b[-1] != 0))
      })
      cat(sprintf("%-5s eps=%g  m=%2d r=%5.2f | max|coef diff| rows 20..100: %s | rms pred diff: %s | nnz zt/la at row 100: %d/%d\n",
        where, eps, m, r[m],
        paste(formatC(dd["coef", ], format = "e", digits = 1), collapse = " "),
        paste(formatC(dd["pred", ], format = "e", digits = 1), collapse = " "),
        dd["nzA", 5], dd["nzB", 5]))
    }
  }
}
