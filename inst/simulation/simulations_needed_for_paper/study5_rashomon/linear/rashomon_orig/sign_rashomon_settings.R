## Copied unchanged from inst/simulation/linear_sign_rashomon/sign_rashomon_settings.R (commit a50d434).
## Settings of the sign-Rashomon study.
##
## Every design has two sign-conflict blocks and three highly collinear
## blocks, all scaled to population signal variance one (sigma^2 = 1 / SNR):
##   conflict block: 4 equicorrelated predictors, rho = 0.5, coefficients
##     2 * (1, 1, 1, -1).  The -1 coefficient has a positive marginal slope
##     (0.5 * 2 * (2 - 1) > 0), so its univariate sign is wrong.
##   collinear block: 5 equicorrelated predictors, rho = 0.95, with
##     mixS: (1, .5, .5, .5, .5)  -- weak signals next to a strong one;
##     mixN: (1, .5, .5,  0,  0)  -- plus two nulls inside the block.
##   Every collinear-block marginal slope has the true sign (or is positive
##   for the nulls).  The remaining predictors are independent nulls.
##   mixD: mixS plus a "diffuse" block of 15 independent weak signals
##     (coefficient 0.4 before scaling), n = 500, p = 60.  Extra shrinkage
##     now has a cost, so it separates fixing signs by a larger zeta from
##     fixing them by the sign penalty.  mixD_E98: collinear blocks with
##     rho = 0.98 and equal coefficients (1, 1, 1, 1, 1).
## Within a design family the SNR variants share x, the noise draw and the
## folds (same seed), so SNR comparisons are paired.

confc <- function(c) list(size = 4L, rho = 0.5, coef = c * c(1, 1, 1, -1))
eqb <- function(rho, size = 5L, coef = rep(1, size)) list(size = size, rho = rho, coef = coef)
mixS <- function(n, p, snr, seed, ...) list(n = n, p = p, snr = snr, seed = seed,
  blocks = c(rep(list(confc(2)), 2), rep(list(eqb(0.95, coef = c(1, .5, .5, .5, .5))), 3)),
  family = "mixS", ...)
mixN <- function(n, p, snr, seed, ...) list(n = n, p = p, snr = snr, seed = seed,
  blocks = c(rep(list(confc(2)), 2), rep(list(eqb(0.95, coef = c(1, .5, .5, 0, 0))), 3)),
  family = "mixN", ...)

diffb <- function(k, a) list(size = k, rho = 0, coef = rep(a, k))
mixD <- function(n, p, snr, seed, rho = 0.95, coef = c(1, .5, .5, .5, .5), ...) list(n = n,
  p = p, snr = snr, seed = seed,
  blocks = c(rep(list(confc(2)), 2), rep(list(eqb(rho, coef = coef)), 3), list(diffb(15L, 0.4))),
  family = "mixD", ...)

designs <- list(
  mixS_snr1 = mixS(200L, 50L, 1, 41e6, sweep = "snr"),
  mixS_snr2 = mixS(200L, 50L, 2, 41e6, sweep = "snr"),
  mixS_snr5 = mixS(200L, 50L, 5, 41e6, sweep = "snr,dim,grid"),
  mixS_snr10 = mixS(200L, 50L, 10, 41e6, sweep = "snr"),
  mixS_snr20 = mixS(200L, 50L, 20, 41e6, sweep = "snr"),
  mixS_snr5_p100 = mixS(200L, 100L, 5, 41e6, sweep = "dim"),
  mixS_snr5_p200 = mixS(200L, 200L, 5, 41e6, sweep = "dim"),
  mixS_snr5_n100 = mixS(100L, 50L, 5, 41e6, sweep = "dim"),
  mixS_snr5_rect = mixS(200L, 50L, 5, 41e6, sweep = "grid", tau.grid = "rectangular"),
  mixN_snr2 = mixN(200L, 50L, 2, 42e6, sweep = "snr"),
  mixN_snr5 = mixN(200L, 50L, 5, 42e6, sweep = "snr"),
  mixN_snr10 = mixN(200L, 50L, 10, 42e6, sweep = "snr"),
  mixD_snr2 = mixD(500L, 60L, 2, 63e6, sweep = "snr"),
  mixD_snr5 = mixD(500L, 60L, 5, 63e6, sweep = "snr,dim"),
  mixD_snr10 = mixD(500L, 60L, 10, 63e6, sweep = "snr"),
  mixD_snr20 = mixD(500L, 60L, 20, 63e6, sweep = "snr"),
  mixD_snr5_n200 = mixD(200L, 60L, 5, 63e6, sweep = "dim"),
  mixD_E98_snr5 = mixD(500L, 60L, 5, 65e6, rho = 0.98, coef = rep(1, 5), sweep = "dim"),
  ## the default zeta grid (lambda.factor 1e-4) ends too early at high SNR in mixD
  ## (the tau = 0 row's CV minimum is the last zeta in 22% / 37% of replicates);
  ## same data with a grid down to 1e-6 zeta_max
  mixD_snr10_lf6 = mixD(500L, 60L, 10, 63e6, sweep = "grid", lambda.factor = 1e-6),
  mixD_snr20_lf6 = mixD(500L, 60L, 20, 63e6, sweep = "grid", lambda.factor = 1e-6)
)
## base sample size and dimension of each family (its SNR-sweep panel)
FAMILY_BASE <- list(mixS = c(n = 200L, p = 50L), mixN = c(n = 200L, p = 50L),
  mixD = c(n = 500L, p = 60L))
for (nm in names(designs)) designs[[nm]]$name <- nm
FORMAL_REPS <- 101:300   # replicates 1-24 were used to choose the designs
