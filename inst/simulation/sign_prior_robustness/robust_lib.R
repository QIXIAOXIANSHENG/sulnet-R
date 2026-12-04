## Sign-prior robustness study: how does suni2D behave when the sign prior is
## partly or completely wrong, or covers irrelevant predictors?
##
## Every replicate fits, on the same data and the same 10 CV folds:
##   baselines   adalasso_uni (honest CV), uniLasso (with and without LOO),
##               lasso, plain suni2D (no prior);
##   suni2D      one fit per prior scenario x prior interface (see
##               make_priors() and fit_suni()).
## For every suni2D fit the whole zeta-tau grid is scored against the truth:
## test RPE and the sign of every coefficient in every cell, plus the CV error
## and its SE, so the summaries can ask where on the grid the error is
## acceptable and how the signs move along it.
##
## Gaussian only. Synthetic designs have a known covariance (exact RPE);
## semi-synthetic designs use the real predictor rows of a sign-prior dataset
## (inst/sign_prior_data) and score on the held-out half against the true mean.

N_FOLDS <- 10L
SULNET_LMR <- 1e-4
GLMNET_LMR <- 1e-4
ADA_LMR <- 1e-6
ADA_NLAMBDA <- 200L
NTAU <- 20L
TAU_GRID <- "negative_threshold"

SCENARIOS <- c("true", "half", "flip25", "flip50", "flipall", "true_noise", "noise",
  "random", "flipall_noise", "mix")
INTERFACES <- c("sign", "max", "max_sp")

## ---------------------------------------------------------------- designs
## Synthetic: blocks = list of list(idx, rho, type = "eq" | "ar1");
## predictors outside every block are independent N(0, 1).
ar1_matrix <- function(m, rho) rho^abs(outer(seq_len(m), seq_len(m), "-"))

gen_x <- function(n, p, blocks) {
  x <- matrix(rnorm(n * p), n, p)
  for (b in blocks) {
    if (b$type == "eq") {
      f <- rnorm(n)
      x[, b$idx] <- sqrt(b$rho) * f + sqrt(1 - b$rho) * x[, b$idx]
    } else {
      s <- sqrt(1 - b$rho^2)
      for (t in seq_along(b$idx)[-1L]) {
        x[, b$idx[t]] <- b$rho * x[, b$idx[t - 1L]] + s * x[, b$idx[t]]
      }
    }
  }
  x
}

## diag(D' Sigma D) for a p x K matrix D
quad_form <- function(D, blocks) {
  D <- as.matrix(D)
  ans <- colSums(D^2)
  for (b in blocks) {
    Db <- D[b$idx, , drop = FALSE]
    if (b$type == "eq") {
      ans <- ans + b$rho * (colSums(Db)^2 - colSums(Db^2))
    } else {
      if (is.null(b$S)) b$S <- ar1_matrix(length(b$idx), b$rho)
      ans <- ans + colSums(Db * (b$S %*% Db)) - colSums(Db^2)
    }
  }
  ans
}

## One replicate's data: x, y, foldid, beta (truth), sigma, and rpe_fun(coef),
## coef a (p + 1) x K matrix with the intercepts in row 1.
setting_data <- function(set, rep, real = NULL) {
  if (set$kind == "synthetic") {
    set.seed(set$seed + rep)
    x <- gen_x(set$n, set$p, set$blocks)
    z <- rnorm(set$n)
    foldid <- sample(rep(seq_len(N_FOLDS), length.out = set$n))
    beta <- set$beta
    sigma <- set$sigma
    y <- drop(x %*% beta) + sigma * z
    blocks <- lapply(set$blocks, function(b) {
      if (b$type == "ar1") b$S <- ar1_matrix(length(b$idx), b$rho)
      b
    })
    rpe_fun <- function(coef) {
      (coef[1L, ]^2 + quad_form(coef[-1L, , drop = FALSE] - beta, blocks)) / sigma^2
    }
    return(list(x = x, y = y, foldid = foldid, beta = beta, sigma = sigma,
      rpe_fun = rpe_fun, keep = seq_len(set$p)))
  }
  ## semi-synthetic: real rows, a random half for training, simulated y
  dat <- real[[set$dataset]]
  X <- dat$x
  N <- nrow(X)
  set.seed(set$seed + rep)
  ntr <- N %/% 2L
  train <- sort(sample.int(N, ntr))
  test <- setdiff(seq_len(N), train)
  mu <- dat$a + drop(X %*% dat$beta)
  y <- mu[train] + dat$sigma * rnorm(ntr)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = ntr))
  x <- X[train, , drop = FALSE]
  if (any(apply(x, 2L, function(v) all(v == v[1L])))) stop("constant training column")
  xte <- X[test, , drop = FALSE]
  mute <- mu[test]
  sigma <- dat$sigma
  rpe_fun <- function(coef) {
    pred <- sweep(xte %*% coef[-1L, , drop = FALSE], 2L, coef[1L, ], "+")
    colMeans((pred - mute)^2) / sigma^2
  }
  list(x = x, y = y, foldid = foldid, beta = dat$beta, sigma = sigma, rpe_fun = rpe_fun,
    keep = seq_len(ncol(X)))
}

## ---------------------------------------------------------------- priors
## Prior sign vectors (0 = no prior) built from the true signs st.  The random
## parts are drawn per replicate from their own seed and shared by the
## scenarios that use them (the same subsets and the same null signs), so the
## scenarios are paired.
##   true           true signs on every signal, none on the nulls
##   half           true signs on a random half of the signals only
##   flip25/flip50  every signal signed, a random 25% / 50% of them flipped
##   flipall        every signal signed with the wrong sign
##   true_noise     true signs on the signals + random signs on every null
##   noise          random signs on every null, none on the signals
##   random         random signs on every predictor
##   flipall_noise  wrong signs on every signal + random signs on every null
##   mix            the "half" signals, a third of them flipped, + random
##                  signs on as many nulls as there are signals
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

## ---------------------------------------------------------------- baselines
ada_path <- function(x, y, b, lambda = NULL) {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet::glmnet(xs, y, standardize = FALSE, lambda.min.ratio = ADA_LMR,
      nlambda = ADA_NLAMBDA)
  } else {
    glmnet::glmnet(xs, y, standardize = FALSE, lambda = lambda)
  }
  list(fit = fit, keep = keep, scale = scale)
}

ada_coef_path <- function(af, p) {
  cs <- as.matrix(coef(af$fit))
  out <- matrix(0, p + 1L, ncol(cs))
  out[1L, ] <- cs[1L, ]
  if (length(af$keep)) out[1L + af$keep, ] <- cs[1L + seq_along(af$keep), ] * af$scale
  out
}

first_uni <- function(x, y) drop(cov(x, y)) / apply(x, 2L, var)

## adalasso_uni with honest CV (univariate weights refitted in every fold)
ada_uni_cv <- function(x, y, foldid) {
  p <- ncol(x)
  full <- ada_path(x, y, first_uni(x, y))
  lambda <- full$fit$lambda
  nf <- max(foldid)
  cvraw <- matrix(NA_real_, nf, length(lambda))
  for (k in seq_len(nf)) {
    tr <- foldid != k
    af <- ada_path(x[tr, , drop = FALSE], y[tr], first_uni(x[tr, , drop = FALSE], y[tr]), lambda)
    xs <- x[!tr, af$keep, drop = FALSE] * rep(af$scale, each = sum(!tr))
    if (length(af$keep) < 2L) xs <- cbind(xs, 0)
    cvraw[k, ] <- colMeans((y[!tr] - predict(af$fit, xs, s = lambda))^2)
  }
  nk <- tabulate(foldid, nf)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(colSums(nk * sweep(cvraw, 2L, cvm)^2) / sum(nk) / (nf - 1))
  path <- ada_coef_path(full, p)
  i <- which.min(cvm)
  list(coef = path[, i], cvm = cvm[i], cvsd = cvsd[i])
}

unilasso_cv <- function(x, y, foldid, loo) {
  cv <- uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = loo,
    lambda.min.ratio = GLMNET_LMR)
  i <- which(cv$lambda == cv$lambda.min)[1L]
  list(coef = as.numeric(coef(cv, s = "lambda.min")), cvm = cv$cvm[i], cvsd = cv$cvsd[i])
}

lasso_cv <- function(x, y, foldid) {
  cv <- glmnet::cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR)
  i <- cv$index[1L]
  list(coef = as.numeric(coef(cv, s = "lambda.min")), cvm = cv$cvm[i], cvsd = cv$cvsd[i])
}

## ---------------------------------------------------------------- suni2D
SUNI_COMMON <- list(method = "zeta_tau", standardize = FALSE, lambda.factor = SULNET_LMR,
  tau.grid = TAU_GRID, ntau = NTAU)

## Sign-only prior: s_j |cor(x_j, y)|, with the sample marginal sign where
## s_j = 0.  A prior on every predictor with prior.anchor = "median" makes the
## package's rescaling factor exactly 1, so the first-stage weights are the
## univariate slopes with the prior's signs: the tau = 0 column is
## adalasso_uni whatever the signs, and tau anchors at the prior.
sign_prior_fun <- function(s) {
  function(x, y) {
    r <- suppressWarnings(drop(stats::cor(x, y)))
    r[!is.finite(r)] <- 0
    ifelse(s != 0, s, sign(r)) * abs(r)
  }
}

## cv.suni2D (zeta_tau) with a prior that every fit -- full data and each
## training fold -- computes from its own rows; the folds refit the full-data
## zeta and tau values.  Mirrors cv.suni2D and returns a "cv.suni2D" object.
cv_suni_foldprior <- function(x, y, foldid, prior_fun, args) {
  full <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = prior_fun(x, y)), args))
  zt.rows <- is.matrix(full$tau)
  fargs <- args
  fargs$tau.grid <- NULL
  fargs$ntau <- NULL
  if (zt.rows) {
    position <- rev(seq_len(ncol(full$tau))) - 1L
    fold.pen <- list(zeta = full$zeta, tau = unname(full$tau))
    pen <- list(pen1 = full$zeta, pen2 = position)
  } else {
    fold.pen <- list(zeta = full$zeta, tau = full$tau)
    pen <- list(pen1 = full$zeta, pen2 = full$tau)
  }
  outlist <- lapply(seq_len(max(foldid)), function(k) {
    tr <- foldid != k
    do.call(sulnet::suni2D, c(list(x = x[tr, , drop = FALSE], y = y[tr],
      beta = prior_fun(x[tr, , drop = FALSE], y[tr])), fold.pen, fargs))
  })
  cvs <- sulnet:::cv.sunipath(outlist, "zeta_tau", pen, x, y, foldid, "default")
  cvm <- cvs$cvm
  cvsd <- cvs$cvsd
  unc <- t(is.na(full$gamma0))
  cvm[unc] <- NA
  cvsd[unc] <- NA
  lamin <- sulnet:::getmin2D(pen$pen1, pen$pen2, cvm, cvsd, "zeta_tau")
  if (zt.rows) {
    to.cell <- function(sel) {
      k <- match(sel[[1L]], full$zeta)
      list(zeta = sel[[1L]], tau = unname(full$tau[k, match(sel[[2L]], pen$pen2)]),
        position = sel[[2L]])
    }
    lamin <- lapply(lamin, to.cell)
    amin <- match(lamin$cv.min$position, pen$pen2)
  } else {
    amin <- match(lamin$cv.min$tau, full$tau)
  }
  kmin <- match(lamin$cv.min$zeta, full$zeta)
  lamin$cv.1se <- sulnet:::get1seZT(full$zeta, full$tau, full$tau.sat,
    full$kappa, cvm, cvsd, kmin, amin)
  obj <- c(list(zeta = full$zeta, tau = full$tau, cvm = cvm, cvsd = cvsd,
    suni2D.fit = full), lamin)
  class(obj) <- "cv.suni2D"
  obj
}

## interface: "none" (plain suni2D), "sign" (sign-only prior, median anchor,
## per-fold), "max" (beta = the sign vector, 0 = no prior, prior.anchor =
## "max": the package interface; signed predictors also get the largest
## univariate weight), "max_sp" (the same with sign.penalty = "prior": tau acts
## only on the signed predictors).
fit_suni <- function(x, y, foldid, pr, interface) {
  switch(interface,
    none = do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid), SUNI_COMMON)),
    sign = cv_suni_foldprior(x, y, foldid, sign_prior_fun(pr),
      c(SUNI_COMMON, list(prior.anchor = "median"))),
    max = do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, beta = pr,
      prior.anchor = "max"), SUNI_COMMON)),
    max_sp = do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, beta = pr,
      prior.anchor = "max", sign.penalty = "prior"), SUNI_COMMON)),
    stop("unknown interface ", interface))
}

## ---------------------------------------------------------------- scoring
## Sign counts of a set of fitted coefficients (columns of coef, intercept in
## row 1) given the true signs st and the prior pr:
##   true / wrong     signals with the true / the opposite sign
##   ok_true          signals with a correct prior that have the true sign
##   bad_follow       signals with a wrong prior that take the prior's (wrong) sign
##   bad_true         signals with a wrong prior that keep the true sign
##   nopr_true        signals without a prior that have the true sign
##   fp               nonzero nulls
##   fp_pr            nonzero nulls that have a (random) prior
##   fp_follow        ... that take the prior's sign
##   viol             signed predictors estimated with the sign opposite to the prior
##   df               nonzero coefficients
COUNT_NAMES <- c("true", "wrong", "ok_true", "bad_follow", "bad_true", "nopr_true",
  "fp", "fp_pr", "fp_follow", "viol", "df")
sign_counts <- function(coef, st, pr) {
  G <- sign(coef[-1L, , drop = FALSE])
  sig <- st != 0
  okp <- sig & pr == st
  bad <- sig & pr == -st
  nop <- sig & pr == 0
  npr <- !sig & pr != 0
  hp <- pr != 0
  eq <- function(mask, target) {
    if (!any(mask)) return(integer(ncol(G)))
    as.integer(colSums(G[mask, , drop = FALSE] == target[mask]))
  }
  nz <- function(mask) {
    if (!any(mask)) return(integer(ncol(G)))
    as.integer(colSums(G[mask, , drop = FALSE] != 0))
  }
  cbind(true = eq(sig, st), wrong = eq(sig, -st), ok_true = eq(okp, st),
    bad_follow = eq(bad, pr), bad_true = eq(bad, st), nopr_true = eq(nop, st),
    fp = nz(!sig), fp_pr = nz(npr), fp_follow = eq(npr, pr), viol = eq(hp, -pr),
    df = as.integer(colSums(G != 0)))
}

## Every grid cell of a cv.suni2D fit: matrices nzeta x ntau (column a = tau
## column a: a = 1 is tau = Inf, a = ntau is tau = 0), the selected cells and
## the tau-saturation fraction frac = min(tau, tau_sat) / tau_sat.
grid_eval <- function(cv, d, pr) {
  fit <- cv$suni2D.fit
  nz <- length(fit$zeta)
  na <- length(fit$gamma)
  coef <- rbind(as.vector(fit$gamma0), do.call(cbind, lapply(fit$gamma, as.matrix)))
  ok <- !is.na(coef[1L, ])
  rpe <- rep(NA_real_, ncol(coef))
  rpe[ok] <- d$rpe_fun(coef[, ok, drop = FALSE])
  cnt <- matrix(NA_integer_, ncol(coef), length(COUNT_NAMES),
    dimnames = list(NULL, COUNT_NAMES))
  cnt[ok, ] <- sign_counts(coef[, ok, drop = FALSE], sign(d$beta), pr)
  taum <- if (is.matrix(fit$tau)) unname(fit$tau) else matrix(fit$tau, nz, na, byrow = TRUE)
  tsm <- matrix(fit$tau.sat, nz, na)
  frac <- ifelse(tsm > 0, pmin(taum, tsm) / tsm, 1)
  pos_of <- function(sel) {
    k <- match(sel$zeta, fit$zeta)
    a <- if (!is.null(sel$position)) na - sel$position else match(sel$tau, fit$tau)
    c(k = k, a = a)
  }
  sel <- rbind(cvmin = pos_of(cv$cv.min), cv1se = pos_of(cv$cv.1se))
  mat <- function(v) matrix(v, nz, na)
  list(zeta = fit$zeta, tau = taum, tau.sat = fit$tau.sat, kappa = fit$kappa,
    cvm = t(cv$cvm), cvsd = t(cv$cvsd), rpe = mat(rpe), frac = frac,
    counts = lapply(setNames(COUNT_NAMES, COUNT_NAMES), function(m) mat(cnt[, m])),
    sel = sel)
}

## ---------------------------------------------------------------- one rep
## fits: which (scenario, interface) suni2D fits to run; NULL = all, except
## max_sp where every predictor has a prior (it is then the max fit).
run_rep <- function(set, rep, real = NULL, fits = NULL) {
  d <- setting_data(set, rep, real)
  st <- sign(d$beta)
  pri <- make_priors(st, set$seed + 5e5 + rep)
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  tm <- c()
  timed <- function(name, expr) {
    t0 <- proc.time()[[3]]
    v <- expr
    tm[name] <<- proc.time()[[3]] - t0
    v
  }
  ## baselines
  bl <- list(
    adalasso_uni = timed("adalasso_uni", ada_uni_cv(d$x, d$y, d$foldid)),
    uniLasso = timed("uniLasso", unilasso_cv(d$x, d$y, d$foldid, loo = FALSE)),
    uniLasso_loo = timed("uniLasso_loo", unilasso_cv(d$x, d$y, d$foldid, loo = TRUE)),
    lasso = timed("lasso", lasso_cv(d$x, d$y, d$foldid))
  )
  bcoef <- sapply(bl, `[[`, "coef")
  base <- cbind(rpe = d$rpe_fun(bcoef), sign_counts(bcoef, st, double(length(st)))[,
    c("true", "wrong", "fp", "df")], cvm = sapply(bl, `[[`, "cvm"),
    cvsd = sapply(bl, `[[`, "cvsd"))
  rownames(base) <- names(bl)
  ## suni2D fits
  if (is.null(fits)) {
    fits <- c("none", unlist(lapply(SCENARIOS, function(s) {
      ifs <- INTERFACES
      if (all(pri[[s]] != 0)) ifs <- setdiff(ifs, "max_sp")
      paste(s, ifs, sep = ":")
    })))
  }
  warn <- list()
  out <- list()
  for (f in fits) {
    parts <- strsplit(f, ":", fixed = TRUE)[[1L]]
    pr <- if (f == "none") double(length(st)) else pri[[parts[1L]]]
    interface <- if (f == "none") "none" else parts[2L]
    w <- character()
    cv <- timed(f, withCallingHandlers(fit_suni(d$x, d$y, d$foldid, pr, interface),
      warning = function(wn) {
        w <<- c(w, conditionMessage(wn))
        invokeRestart("muffleWarning")
      }))
    out[[f]] <- grid_eval(cv, d, pr)
    if (length(w)) warn[[f]] <- unique(w)
  }
  list(setting = set$name, rep = rep, st = st, priors = pri, base = base, fits = out,
    n_signal = sum(st != 0), times = tm, warnings = warn)
}
