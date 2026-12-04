## Data-derived prior weights for suni2D: beta = "lasso" or "ridge".
##
## Every variant is a cv.suni2D fit on exactly the data and the 10 CV folds
## of an archived replicate of the sign-prior studies (paper_notes), so it is
## paired with the archived baselines of the baseline panel
## (sign_baseline_panel/results). The first-stage lasso or ridge is tuned by
## CV on the same folds and refitted honestly in every training fold
## (cv.suni2D does this for a character beta).
##
## Variants:
##   uni           no prior: univariate slopes (the package default)
##   lasso_*       beta = "lasso"; predictors the lasso drops fall back to
##                 their univariate slope
##   ridge_*       beta = "ridge"; every predictor gets a prior
##   *_max / *_med / *_none   prior.anchor = "max" / "median" / "none"
##                 (none: the first-stage coefficient is used as it is)
##   *_sp          sign.penalty = "prior": tau acts only on the predictors
##                 the lasso kept
##   *_std         the first stage standardizes the predictors (the others
##                 follow suni2D's standardize = FALSE)
## The study ran before the ridge first stage standardized by default and
## before the 1e-5 weight floor in betaFIT (see README.md); the raw-scale
## ridge variants therefore set prior.control$standardize = FALSE explicitly.
## Round 2 (designed2 / semisynth2 / observed2, same replicates and folds):
##   *_1se         the first stage at lambda.1se
##   lasso_excl    predictors the lasso drops are excluded (zero = "exclude")
##   enet_*        beta = "enet", fixed relative lambda2 = 0.01
##   relaxed_*     beta = "relaxed": OLS / logistic refit of the lasso support
##   theory_*      the theory signs of the data set (prior.control$sign) with
##                 the lasso or ridge magnitudes (Studies 2 and 4 only)
## Formal run (designed_formal / semisynth_formal / robust_formal /
## observed_formal): the package defaults after the two rounds, on every
## replicate of the report (inst/simulation/paper_notes/linear_sign_rashomon.md)
##   suni2D_lasso, suni2D_relaxed, suni2D_enet, suni2D_ridge
##                 beta = "lasso" / "relaxed" / "enet" / "ridge" with no other
##                 argument: anchor "none" for the first three, "max" and a
##                 standardized first stage for the ridge
##   suni2D_theory_lasso   the theory signs with the lasso magnitudes
##                 (Studies 2 and 4)
## Scaled-fallback run (designed_scaled / semisynth_scaled / robust_scaled /
## observed_scaled, same replicates and folds as the formal run):
##   suni2D_lasso_scaled, suni2D_relaxed_scaled
##                 as suni2D_lasso / suni2D_relaxed with prior.control$zero =
##                 "scaled": a dropped predictor's univariate slope is
##                 multiplied by the median ratio of first-stage to univariate
##                 slope over the kept predictors

VARIANTS <- list(
  uni = list(),
  lasso_max = list(beta = "lasso", prior.anchor = "max"),
  lasso_max_sp = list(beta = "lasso", prior.anchor = "max", sign.penalty = "prior"),
  lasso_med = list(beta = "lasso", prior.anchor = "median"),
  lasso_none = list(beta = "lasso", prior.anchor = "none"),
  lasso_none_sp = list(beta = "lasso", prior.anchor = "none", sign.penalty = "prior"),
  ridge_max = list(beta = "ridge", prior.anchor = "max",
    prior.control = list(standardize = FALSE)),
  ridge_med = list(beta = "ridge", prior.anchor = "median",
    prior.control = list(standardize = FALSE)),
  ridge_none = list(beta = "ridge", prior.anchor = "none",
    prior.control = list(standardize = FALSE)),
  lasso_max_std = list(beta = "lasso", prior.anchor = "max",
    prior.control = list(standardize = TRUE)),
  ridge_max_std = list(beta = "ridge", prior.anchor = "max",
    prior.control = list(standardize = TRUE)),
  ## round 2
  lasso_none_1se = list(beta = "lasso", prior.anchor = "none",
    prior.control = list(s = "lambda.1se")),
  lasso_max_1se = list(beta = "lasso", prior.anchor = "max",
    prior.control = list(s = "lambda.1se")),
  ridge_1se = list(beta = "ridge", prior.anchor = "none",
    prior.control = list(s = "lambda.1se", standardize = FALSE)),
  lasso_excl = list(beta = "lasso", prior.anchor = "none",
    prior.control = list(zero = "exclude")),
  enet_none = list(beta = "enet", prior.anchor = "none"),
  enet_max = list(beta = "enet", prior.anchor = "max"),
  relaxed_none = list(beta = "relaxed", prior.anchor = "none"),
  relaxed_max = list(beta = "relaxed", prior.anchor = "max"),
  theory_lasso_none = list(beta = "lasso", prior.anchor = "none", theory = TRUE),
  theory_lasso_max = list(beta = "lasso", prior.anchor = "max", theory = TRUE),
  theory_ridge_none = list(beta = "ridge", prior.anchor = "none", theory = TRUE,
    prior.control = list(standardize = FALSE)),
  ## formal run: package defaults
  suni2D_lasso = list(beta = "lasso"),
  suni2D_relaxed = list(beta = "relaxed"),
  suni2D_enet = list(beta = "enet"),
  suni2D_ridge = list(beta = "ridge"),
  suni2D_theory_lasso = list(beta = "lasso", theory = TRUE),
  ## scaled fallback (zero = "scaled"): a predictor the lasso drops gets its
  ## univariate slope times kappa = median |b_j| / |u_j| over the kept ones
  suni2D_lasso_scaled = list(beta = "lasso", prior.control = list(zero = "scaled")),
  suni2D_relaxed_scaled = list(beta = "relaxed", prior.control = list(zero = "scaled"))
)
ROUND1 <- c("uni", "lasso_max", "lasso_max_sp", "lasso_med", "lasso_none", "lasso_none_sp",
  "ridge_max", "ridge_med", "ridge_none", "lasso_max_std", "ridge_max_std")
ROUND2 <- c("lasso_none_1se", "lasso_max_1se", "ridge_1se", "lasso_excl", "enet_none", "enet_max",
  "relaxed_none", "relaxed_max", "theory_lasso_none", "theory_lasso_max", "theory_ridge_none")
FORMAL_VARIANTS <- c("uni", "suni2D_lasso", "suni2D_relaxed", "suni2D_enet", "suni2D_ridge")
FORMAL_THEORY_VARIANTS <- c(FORMAL_VARIANTS, "suni2D_theory_lasso")
SCALED_VARIANTS <- c("suni2D_lasso_scaled", "suni2D_relaxed_scaled")
## Study 1 predictors have unit variances, so the *_std variants are skipped,
## and there are no theory signs
DESIGNED_VARIANTS <- setdiff(ROUND1, c("lasso_max_std", "ridge_max_std"))
SEMI_VARIANTS <- ROUND1
DESIGNED2_VARIANTS <- grep("^theory_", ROUND2, value = TRUE, invert = TRUE)
SEMI2_VARIANTS <- ROUND2

## Arguments of variant v for suni2D / cv.suni2D; foldid goes to the
## first-stage CV when the full-data fit is made outside cv.suni2D; sign is
## the data set's theory sign vector (theory_* variants).
variant_args <- function(v, foldid = NULL, sign = NULL) {
  a <- VARIANTS[[v]]
  theory <- isTRUE(a$theory)
  a$theory <- NULL
  if (!is.null(a$beta) && (!is.null(foldid) || theory)) {
    pc <- if (is.null(a$prior.control)) list() else a$prior.control
    if (!is.null(foldid)) pc$foldid <- foldid
    if (theory) {
      if (is.null(sign)) stop("variant ", v, " needs the theory signs")
      pc$sign <- sign
    }
    a$prior.control <- pc
  }
  a
}

## cv.suni2D of variant v; warnings are collected, not printed
fit_variant <- function(v, x, y, foldid, common, tau = NULL, sign = NULL) {
  warn <- character()
  cv <- withCallingHandlers(
    do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, method = "zeta_tau",
      tau = tau), common, variant_args(v, sign = sign))),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  cv$warnings <- unique(warn)
  cv
}

## Grid cell (zeta index k, tau column a) of a selection of a cv.suni2D
## object; for a position grid, column a = ncol(tau) - position.
cell_index <- function(cvfit, sel) {
  k <- match(sel$zeta, cvfit$zeta)
  a <- if (!is.null(sel$position)) ncol(as.matrix(cvfit$tau)) - sel$position else
    match(sel$tau, cvfit$tau)
  c(k = unname(k)[1L], a = unname(a)[1L])
}
## CV loss and (intercept, slopes) of a selection, read from the grid
cell_cvm <- function(cvfit, sel) {
  ka <- cell_index(cvfit, sel)
  cvfit$cvm[ka[["a"]], ka[["k"]]]
}
cell_coef <- function(cvfit, sel) {
  ka <- cell_index(cvfit, sel)
  f <- cvfit$suni2D.fit
  c(f$gamma0[ka[["k"]], ka[["a"]]], as.numeric(f$gamma[[ka[["a"]]]][, ka[["k"]]]))
}

## Summary of the full-data prior of a fit: number of nonzero first-stage
## coefficients and the selected first-stage lambda (NA without a prior)
prior_info <- function(cvfit) {
  pr <- cvfit$suni2D.fit$prior
  if (is.null(pr)) return(c(prior_nnz = NA_real_, prior_lambda = NA_real_, prior_kappa = NA_real_))
  ## first-stage support: the scaled fallbacks (zero = "scaled") are not counted
  c(prior_nnz = sum(pr$coef != 0) - length(pr$filled), prior_lambda = pr$lambda,
    prior_kappa = if (is.null(pr$kappa)) NA_real_ else pr$kappa)
}
