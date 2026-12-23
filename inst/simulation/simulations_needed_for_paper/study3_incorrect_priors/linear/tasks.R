## Study 3 (robustness to incorrect priors): task definitions for
## common/linear/run_linear.R. See README.md in this folder.
##
## Designs
##   B4_clean_positive, B6_clean_conflict, B6c_correlated_conflict
##       the matched baselines (n = 200, p = 500, s = 12, SNR 3): the same
##       data, noise and folds as the Study 2 baselines, whose core panel
##       (including the no-prior fit suni_uni) is reused for these replicates
##   cps   CPS1985 rows with the sparse semi-synthetic truth (267 training
##         rows, 15 predictors, 9 signals, SNR about 0.52), the data and prior
##         seeds of sign_prior_robustness (setting "cps"); fits the core panel
##   cps_ntgrid  the same CPS replicates on the archived negative-threshold
##         grid (lambda.factor 1e-4, ntau 20): reproduces the archived
##         robustness fits (sulnet 0.4.2) and checks the grid choice
## Prior scenarios: make_priors() of sign_prior_robustness/robust_lib.R with
## its rounding and sampling rules (true, half, flip25, flip50, flipall,
## true_noise, noise, random, flipall_noise, mix), drawn per replicate from
## seed 31e6 + rep (matched designs; the same subsets for B4, B6 and B6c) or
## 92e6 + 5e5 + rep (CPS, as archived), shared by every interface.
## Interfaces (every one on the same folds)
##   sign    directions only: prior d_j |cor(x_j, y)| on every predictor (d_j
##           the supplied sign, else the sample marginal sign), recomputed in
##           every training fold, prior.anchor = "median" (tau = 0 column =
##           the univariate guide)
##   max     directions and relevance: beta = the sign vector (0 = no
##           prior), prior.anchor = "max" (Algorithm 2)
##   max_sp  max with sign.penalty = "prior" (tau acts only on supplied
##           signs); skipped when every predictor has a sign (= max)
## Rules per fit: min, 1se, tau0 (the matching tau = 0 fit), tau0_1se, tauInf.

STUDY3_REPS <- 1:200
SCENARIOS <- c("true", "half", "flip25", "flip50", "flipall", "true_noise", "noise",
  "random", "flipall_noise", "mix")
INTERFACES <- c("sign", "max", "max_sp")
NT_GRID <- list(lambda.factor = 1e-4, tau.grid = "negative_threshold", ntau = 20L)

study_settings <- function() {
  st <- data.frame(
    setting = c("B4_clean_positive", "B6_clean_conflict", "B6c_correlated_conflict",
      "cps", "cps_ntgrid"),
    kind = c("matched", "matched", "matched", "real", "real"),
    covariance = c("clean", "clean", "correlated", NA, NA),
    pattern = c("positive", "conflict", "conflict", NA, NA),
    dataset = c(NA, NA, NA, "CPS1985", "CPS1985"),
    seed = c(NA, NA, NA, 92e6, 92e6),
    grid = c("rect", "rect", "rect", "rect", "nt"),
    n = 200L, p = 500L, snr = 3, k = 3L,
    stringsAsFactors = FALSE
  )
  st$cost <- ifelse(st$kind == "matched", 600, 60)
  for (j in which(st$kind == "real")) {
    dat <- real_designs()[[st$dataset[j]]]
    st$n[j] <- nrow(dat$x) %/% 2L
    st$p[j] <- ncol(dat$x)
    st$snr[j] <- var(drop(dat$x %*% dat$beta)) / dat$sigma^2
    st$k[j] <- NA_integer_
  }
  st
}

study_reps <- function(row) STUDY3_REPS

## make_priors() of sign_prior_robustness/robust_lib.R (unchanged)
make_priors <- function(st, seed) {
  set.seed(seed)
  p <- length(st)
  S <- which(st != 0)
  N <- which(st == 0)
  k <- length(S)
  pick <- function(v, m) v[sort(sample.int(length(v), m))]
  half <- pick(S, ceiling(k / 2))
  f25 <- pick(S, round(k / 4))
  f50 <- pick(S, round(k / 2))
  rN <- sample(c(-1, 1), length(N), TRUE)
  rS <- sample(c(-1, 1), k, TRUE)
  mixflip <- pick(half, round(length(half) / 3))
  mixN <- pick(N, min(k, length(N)))
  base <- double(p)
  noise <- replace(base, N, rN)
  m <- replace(base, half, st[half])
  m[mixflip] <- -st[mixflip]
  m[mixN] <- noise[mixN]
  list(
    true = st,
    half = replace(base, half, st[half]),
    flip25 = replace(st, f25, -st[f25]),
    flip50 = replace(st, f50, -st[f50]),
    flipall = -st,
    true_noise = st + noise,
    noise = noise,
    random = replace(noise, S, rS),
    flipall_noise = -st + noise,
    mix = m
  )
}

## Directions-only prior s_j |cor(x_j, y)| (sample marginal sign where s_j = 0)
sign_prior_fun <- function(s) {
  function(x, y) {
    r <- suppressWarnings(drop(stats::cor(x, y)))
    r[!is.finite(r)] <- 0
    ifelse(s != 0, s, sign(r)) * abs(r)
  }
}

## One suni2D fit per (interface, scenario); returns the selections, their
## metrics against the truth and the prior, and suni2D diagnostics
fit_interfaces <- function(d, pri, scenarios, interfaces, extra, rec, plain = FALSE) {
  sets <- list()
  prs <- list()
  if (plain) {
    s <- record(rec, "none", sel_suni(fit_suni_cv(d$x, d$y, d$foldid, extra = extra)))
    if (!is.null(s)) {
      sets[["none"]] <- s
      prs[["none"]] <- double(ncol(d$x))
    }
  }
  for (sc in scenarios) {
    pr <- pri[[sc]]
    for (ifc in interfaces) {
      if (ifc == "max_sp" && all(pr != 0)) next
      name <- paste(ifc, sc, sep = ":")
      fun <- switch(ifc,
        sign = function() cv_suni_foldprior(d$x, d$y, d$foldid, sign_prior_fun(pr),
          c(list(prior.anchor = "median"), extra)),
        max = function() fit_suni_cv(d$x, d$y, d$foldid, beta = pr,
          extra = c(list(prior.anchor = "max"), extra)),
        max_sp = function() fit_suni_cv(d$x, d$y, d$foldid, beta = pr,
          extra = c(list(prior.anchor = "max", sign.penalty = "prior"), extra)))
      s <- record(rec, name, sel_suni(fun()))
      if (!is.null(s)) {
        sets[[name]] <- s
        prs[[name]] <- pr
      }
    }
  }
  a <- assemble(lapply(sets, `[`, c("coef", "info")), ncol(d$x))
  metrics <- do.call(rbind, lapply(names(sets), function(nm) {
    cf <- sets[[nm]]$coef
    colnames(cf) <- paste(nm, colnames(cf), sep = ".")
    eval_coef(cf, d$truth, pr = prs[[nm]])
  }))
  list(metrics = metrics, info = a$info, coef = sparse_coef(a$coef),
    suni = lapply(lapply(sets, `[[`, "diag"), suni_diag_summary, truth = d$truth))
}

run_task <- function(row, rep) {
  if (row$kind == "matched") {
    d <- matched_data(row, rep)
    prior_seed <- 31e6 + rep
  } else {
    d <- real_data(row, rep)
    prior_seed <- row$seed + 5e5 + rep
  }
  st <- sign(d$truth$beta)
  pri <- make_priors(st, prior_seed)
  rec <- new_recorder()
  extra <- if (row$grid == "nt") NT_GRID else list()
  fits <- with_glmnet_control(fit_interfaces(d, pri, SCENARIOS, INTERFACES, extra, rec,
    plain = row$grid == "nt"))
  core <- NULL
  if (row$kind == "real" && row$grid == "rect") {
    panel <- fit_panel(d$x, d$y, d$foldid)
    core <- panel_result(panel, d$truth)
  }
  list(fits = fits, core = core, priors = Matrix::Matrix(do.call(cbind, pri), sparse = TRUE),
    prior_seed = prior_seed, truth = truth_summary(d$truth),
    seconds = rec$seconds, warnings = rec$warnings, errors = rec$errors)
}
