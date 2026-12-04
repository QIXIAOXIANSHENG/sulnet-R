## Semi-synthetic designs for the sign-Rashomon study: Gaussian predictors
## whose correlation matrix is that of a real dataset, with random or
## data-derived coefficients. Only the correlation matrix and the standardized
## coefficients matter: every method compared is invariant to rescaling and
## shifting the columns of x (checked 2026-11-29).
##
## A design is list(name, n, snr, seed, Sigma, R = chol(Sigma), beta_raw, ...).
## The coefficients are scaled to population signal variance one
## (beta' Sigma beta = 1) and sigma^2 = 1 / SNR, as in the main study, so the
## prediction error (b - beta)' Sigma (b - beta) / sigma^2 is exact.
##
## Sourcing this file sources ../sign_rashomon_lib.R and extends quad_form()
## and design_data() to such designs; block designs work as before, so
## run_rep() and analyze_suni() run unchanged.
local({
  here <- if (exists("SS_DIR", envir = globalenv())) get("SS_DIR", envir = globalenv()) else {
    f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }
  assign("SS_DIR", here, envir = globalenv())
})
source(file.path(SS_DIR, "..", "sign_rashomon_lib.R"))

quad_form_blocks <- quad_form
quad_form <- function(D, blk) {
  if (is.matrix(blk)) {
    D <- as.matrix(D)
    return(colSums(D * (blk %*% D)))
  }
  quad_form_blocks(D, blk)
}

design_truth_ss <- function(des) {
  b <- des$beta_raw
  beta <- b / sqrt(drop(crossprod(b, des$Sigma %*% b)))
  marg <- drop(des$Sigma %*% beta)
  list(beta = beta, marginal = marg, blk = des$Sigma, sigma = 1 / sqrt(des$snr),
    conflict = which(beta != 0 & sign(marg) != sign(beta)))
}

design_data_blocks <- design_data
design_data <- function(des, rep, seed_base) {
  if (is.null(des$Sigma)) return(design_data_blocks(des, rep, seed_base))
  tr <- design_truth_ss(des)
  set.seed(seed_base + rep)
  n <- des$n
  p <- ncol(des$Sigma)
  x <- matrix(rnorm(n * p), n, p) %*% des$R
  y <- drop(x %*% tr$beta) + tr$sigma * rnorm(n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  c(tr, list(x = x, y = y, foldid = foldid))
}

## ---------------------------------------------------------------- Sigma
## Correlation matrix of a predictor matrix: constant columns dropped, at most
## max_p columns (a random subset otherwise), near-duplicate columns
## (|r| > 0.999) dropped, then columns dropped one at a time (the largest
## loading on the smallest eigenvector) until the smallest eigenvalue is at
## least min_eig. Returns the matrix and the kept column names.
real_sigma <- function(x, max_p = 100L, sub_p = 60L, seed = 1L, min_eig = 1e-4) {
  x <- as.matrix(x)
  keep <- apply(x, 2, function(v) stats::sd(v) > 0)
  x <- x[, keep, drop = FALSE]
  subset <- FALSE
  if (ncol(x) > max_p) {
    set.seed(seed)
    x <- x[, sort(sample.int(ncol(x), sub_p)), drop = FALSE]
    subset <- TRUE
  }
  S <- stats::cor(x)
  dup <- integer()
  for (j in seq_len(ncol(S))[-1L]) {
    if (any(abs(S[j, setdiff(seq_len(j - 1L), dup)]) > 0.999)) dup <- c(dup, j)
  }
  if (length(dup)) S <- S[-dup, -dup, drop = FALSE]
  repeat {
    e <- eigen(S, symmetric = TRUE)
    if (min(e$values) >= min_eig || ncol(S) <= 2L) break
    v <- abs(e$vectors[, ncol(S)])
    j <- max(which(v == max(v)))
    S <- S[-j, -j, drop = FALSE]
  }
  list(Sigma = S, cols = colnames(S), subset = subset, n_dup = length(dup),
    min_eig = min(eigen(S, symmetric = TRUE, only.values = TRUE)$values))
}

## Summary of a correlation matrix
sigma_info <- function(S) {
  r <- abs(S[upper.tri(S)])
  vif <- diag(solve(S))
  c(p = ncol(S), max_abs_r = max(r), share_r_gt_0.7 = mean(r > 0.7),
    share_r_gt_0.9 = mean(r > 0.9), max_vif = max(vif), median_vif = stats::median(vif),
    cond = kappa(S, exact = TRUE))
}

## ---------------------------------------------------------------- screen
## One replicate of the screen: adalasso_uni (honest CV) and uniLasso (no
## LOO), their metrics against the truth (cell_metrics), and the reversals
## that matter: signals whose OLS z-score |beta_j| / se_j is at least 1
## (se_j from the population design, se_j = sigma sqrt([Sigma^-1]_jj / n)).
SCREEN_COLS <- c(paste0("ada_", METRIC_NAMES), paste0("uni_", METRIC_NAMES),
  "ada_badtw_sig", "ada_badtw_null", "ada_rev_det", "ada_rev_z05", "ada_rev_tw",
  "ada_rev_notw", "uni_rev_det", "marg_wrong", "ref_is_ada")
screen_rep <- function(des, rep, zdet) {
  d <- design_data(des, rep, des$seed)
  ada <- ada_uni_cv(d$x, d$y, d$foldid)
  uni <- unilasso_cv(d$x, d$y, d$foldid, loo = FALSE)
  d$uni_slope <- first_uni(d$x, d$y)
  g <- ada$coef[-1L]
  W <- which(g != 0 & sign(g) != sign(d$beta))
  m <- cell_metrics(cbind(ada$coef, uni$coef), d, W = W)
  act <- d$beta != 0
  tw <- sign(g) * sign(d$uni_slope) < 0
  wrong <- g != 0 & sign(g) != sign(d$beta)
  rev <- act & sign(g) == -sign(d$beta)
  det <- act & zdet >= 1
  gu <- uni$coef[-1L]
  c(setNames(m[1, ], paste0("ada_", METRIC_NAMES)),
    setNames(m[2, ], paste0("uni_", METRIC_NAMES)),
    ada_badtw_sig = sum(tw & wrong & act), ada_badtw_null = sum(tw & wrong & !act),
    ada_rev_det = sum(rev & det), ada_rev_z05 = sum(rev & act & zdet >= 0.5),
    ada_rev_tw = sum(rev & tw), ada_rev_notw = sum(rev & !tw),
    uni_rev_det = sum(det & sign(gu) == -sign(d$beta)),
    marg_wrong = sum(sign(d$uni_slope[act]) != sign(d$beta[act])),
    ref_is_ada = as.numeric(min(ada$cvm) <= min(uni$cvm)))
}

## Population descriptors of a design
design_info <- function(des) {
  tr <- design_truth_ss(des)
  Om <- diag(solve(des$Sigma))
  z <- abs(tr$beta) / (tr$sigma * sqrt(Om / des$n))
  act <- tr$beta != 0
  list(z = z, info = c(n_sig = sum(act), n_conflict = length(tr$conflict),
    n_det = sum(act & z >= 1), n_det3 = sum(act & z >= 3),
    share_det = mean(z[act] >= 1)))
}
