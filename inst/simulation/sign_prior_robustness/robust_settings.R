## Settings of the sign-prior robustness study.
##
##   m1, m1_snr1   linear_tuned model 1 (Huang et al.): n = 100, p = 200,
##                 AR(1) rho = 0.5 among the 15 signals and among the 185
##                 nulls (independent of each other), coefficients 5 x 2.5,
##                 5 x 1.5, 5 x 0.5, all positive.  sigma = 1.5 (SNR 51) as in
##                 linear_tuned, and sigma = sqrt(signal variance) (SNR 1).
##                 Unlike linear_tuned, x is redrawn in every replicate.
##   m6, m6_snr10  linear_tuned model 6 (sign conflict): n = 200, p = 500,
##                 3 blocks of 4 equicorrelated (rho = 0.5) signals
##                 (1, 1, 1, -1); the -1 has a positive univariate slope.
##                 sigma = 2 (SNR 3) as in linear_tuned, and SNR 10.
##   boston, cps   semi-synthetic (inst/sign_prior_data/simulation): the real
##                 rows of BostonHousing2 / CPS1985 and their "sparse" truth
##                 (lasso 1-SE support refitted by OLS) at the real noise
##                 level.  A random half of the rows trains, the other half is
##                 the test set.  boston: p = 12, 8 signals, one with a wrong
##                 univariate sign (dis), SNR 3.4; cps: p = 15, 9 signals,
##                 SNR 0.52.
## Within m1 and within m6 the two SNR levels share x, the noise draw, the
## folds and the priors (same seed), so the SNR comparison is paired.

ar1_signal_null <- function(p, k, rho) {
  list(list(idx = seq_len(k), rho = rho, type = "ar1"),
    list(idx = (k + 1L):p, rho = rho, type = "ar1"))
}
eq_blocks <- function(sizes, rho) {
  start <- cumsum(c(1L, sizes))[seq_along(sizes)]
  lapply(seq_along(sizes), function(g) list(idx = start[g] + seq_len(sizes[g]) - 1L,
    rho = rho, type = "eq"))
}
signal_var <- function(beta, blocks) quad_form(matrix(beta), blocks)

m1_beta <- c(rep(2.5, 5), rep(1.5, 5), rep(0.5, 5), rep(0, 185))
m1_blocks <- ar1_signal_null(200L, 15L, 0.5)
m6_beta <- c(rep(c(1, 1, 1, -1), 3), rep(0, 488))
m6_blocks <- eq_blocks(c(4L, 4L, 4L), 0.5)

SETTINGS <- list(
  m1 = list(kind = "synthetic", n = 100L, p = 200L, blocks = m1_blocks, beta = m1_beta,
    sigma = 1.5, seed = 81e6),
  m1_snr1 = list(kind = "synthetic", n = 100L, p = 200L, blocks = m1_blocks, beta = m1_beta,
    sigma = sqrt(signal_var(m1_beta, m1_blocks)), seed = 81e6),
  m6 = list(kind = "synthetic", n = 200L, p = 500L, blocks = m6_blocks, beta = m6_beta,
    sigma = 2, seed = 86e6),
  m6_snr10 = list(kind = "synthetic", n = 200L, p = 500L, blocks = m6_blocks, beta = m6_beta,
    sigma = sqrt(signal_var(m6_beta, m6_blocks) / 10), seed = 86e6),
  boston = list(kind = "real", dataset = "BostonHousing2", seed = 91e6),
  cps = list(kind = "real", dataset = "CPS1985", seed = 92e6)
)
for (nm in names(SETTINGS)) SETTINGS[[nm]]$name <- nm
FORMAL_REPS <- 1:200

## The semi-synthetic designs: real_designs.rds holds, per dataset, x (all
## rows), the sparse truth beta, intercept a and sigma (from
## inst/sign_prior_data/simulation/make_sim_designs.R, "<dataset>_sparse_real").
load_real <- function(dir) readRDS(file.path(dir, "real_designs.rds"))
