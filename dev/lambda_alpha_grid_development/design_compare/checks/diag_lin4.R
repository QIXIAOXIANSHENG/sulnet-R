## lin4: why does la_rect beat la_ratio at cv.min? Grid or solver?
## Usage: Rscript diag_lin4.R [reps]
## For a few local replicates: la_rect, la_ratio (zeta-tau solver), and the
## la_ratio grid refitted column by column with the lambda-alpha solver.
## Per alpha column: minimum CV loss and test rpe of the column-best cell.
if (nzchar(Sys.getenv("LA_RLIB"))) .libPaths(c(Sys.getenv("LA_RLIB"), .libPaths()))
suppressPackageStartupMessages({ library(MASS); library(sulnet) })
## Run from the package root; set LA_RLIB to the library holding sulnet.
source("dev/lambda_alpha_grid_development/design_compare/la_lib.R")

reps <- as.integer(commandArgs(TRUE))
if (!length(reps)) reps <- 1:3
lf <- 1e-4

rpe_of <- function(cf, d) {
  link <- cf[1] + as.numeric(d$xtest %*% cf[-1])
  cm <- matrix(cf[-1], ncol = 1, dimnames = list(NULL, "m"))
  lm <- matrix(link, ncol = 1, dimnames = list(NULL, "m"))
  crit_env$eval_criteria(cm, lm, d$gamma, d$mu_new, d$sigma)["m", "rpe"]
}
cell_coef <- function(fit, p1, p2) {
  as.numeric(coef(fit, penalty1 = p1, penalty2 = p2)[[1]])
}

for (b in reps) {
  d <- get_data("lin4", b)
  cal <- calibrate(d, "gaussian", lf)
  g <- build_grids(cal)
  r <- g$r
  z <- g$ratio$zeta
  t0 <- proc.time()[[3]]
  rect <- cv.suni2D(d$x, d$y, foldid = d$foldid, family = "gaussian",
    method = "lambda_alpha", lambda = g$rect$lambda, alpha = g$rect$alpha,
    standardize = FALSE, lambda.factor = lf)
  t1 <- proc.time()[[3]]
  rat <- cv.suni2D(d$x, d$y, foldid = d$foldid, family = "gaussian",
    method = "zeta_tau", zeta = z, tau = g$ratio$tau,
    standardize = FALSE, lambda.factor = lf)
  t2 <- proc.time()[[3]]
  via <- lapply(seq_along(r), function(m) {
    cv.suni2D(d$x, d$y, foldid = d$foldid, family = "gaussian",
      method = "lambda_alpha", lambda = z * (1 + r[m]),
      alpha = r[m] / (1 + r[m]), standardize = FALSE, lambda.factor = lf)
  })
  t3 <- proc.time()[[3]]
  cat(sprintf("\n===== lin4 b=%d  r_max=%.2f  time rect %.1f  ratio %.1f  ratio-via-LA %.1f s\n",
    b, g$rmax, t1 - t0, t2 - t1, t3 - t2))
  cat("dim cvm rect:", dim(rect$cvm), " ratio:", dim(rat$cvm), "\n")
  cvr <- t(as.matrix(rect$cvm))
  cvz <- t(as.matrix(rat$cvm))
  out <- data.frame(m = seq_along(r), r = round(r, 2))
  for (m in seq_along(r)) {
    ## rect column m = alpha_m
    j <- which.min(cvr[, m])
    out$cv_rect[m] <- cvr[j, m]
    out$z_rect[m] <- g$rect$lambda[j] * (1 - g$rect$alpha[m])
    out$rpe_rect[m] <- rpe_of(cell_coef(rect$suni2D.fit, g$rect$lambda[j],
      g$rect$alpha[m]), d)
    ## ratio column of r_m
    col <- length(r) + 1L - m
    k <- which.min(cvz[, col])
    out$cv_ratio[m] <- cvz[k, col]
    out$z_ratio[m] <- z[k]
    out$rpe_ratio[m] <- rpe_of(cell_coef(rat$suni2D.fit, z[k],
      g$ratio$tau[k, col]), d)
    ## same grid, lambda-alpha solver
    cv <- as.numeric(via[[m]]$cvm)
    kk <- which.min(cv)
    out$cv_viaLA[m] <- cv[kk]
    out$rpe_viaLA[m] <- rpe_of(as.numeric(coef(via[[m]], s = "cv.min")[[1]]), d)
  }
  out$dcv_rect_ratio_e4 <- round(1e4 * (out$cv_rect - out$cv_ratio), 2)
  out$dcv_via_ratio_e4 <- round(1e4 * (out$cv_viaLA - out$cv_ratio), 2)
  print(format(out, digits = 4), row.names = FALSE)
  cat(sprintf("argmin column: rect %d  ratio %d  viaLA %d\n",
    which.min(out$cv_rect), which.min(out$cv_ratio), which.min(out$cv_viaLA)))
  cat(sprintf("cv.min rpe: rect %.4f  ratio %.4f  viaLA %.4f\n",
    out$rpe_rect[which.min(out$cv_rect)], out$rpe_ratio[which.min(out$cv_ratio)],
    out$rpe_viaLA[which.min(out$cv_viaLA)]))
}
