## Copied unchanged from inst/simulation/linear_sign_rashomon/sign_rashomon_lib.R (commit a50d434).
## Sign-Rashomon study: does suni2D, within one SE of the better baseline
## (adalasso_uni = tau 0 row, uniLasso = tau Inf row), remove adalasso_uni's
## wrong signs while keeping its prediction error?
##
## Designs are block-equicorrelated Gaussian designs with known covariance, so
## the prediction error of every fitted model is exact.

N_FOLDS <- 10L
SULNET_LMR <- 1e-4
GLMNET_LMR <- 1e-4
ADA_LMR <- 1e-6
ADA_NLAMBDA <- 200L

## ---------------------------------------------------------------- designs
## A design is list(name, n, p, snr, blocks), blocks being a list of
## list(size, rho, coef) placed consecutively from predictor 1 (coef padded
## with zeros to size).  Predictors outside the blocks are independent.

expand_blocks <- function(blocks, p) {
  start <- 1L
  out <- vector("list", length(blocks))
  for (g in seq_along(blocks)) {
    b <- blocks[[g]]
    idx <- start:(start + b$size - 1L)
    coef <- c(b$coef, double(b$size - length(b$coef)))
    out[[g]] <- list(idx = idx, rho = b$rho, coef = coef)
    start <- start + b$size
  }
  if (start - 1L > p) stop("blocks need more than p predictors")
  out
}

quad_form <- function(D, blk) {
  ## D: p x K matrix of differences; returns diag(D' Sigma D)
  D <- as.matrix(D)
  ans <- colSums(D^2)
  for (b in blk) {
    s <- colSums(D[b$idx, , drop = FALSE])
    s2 <- colSums(D[b$idx, , drop = FALSE]^2)
    ans <- ans + b$rho * (s^2 - s2)
  }
  ans
}

design_truth <- function(des) {
  p <- des$p
  blk <- expand_blocks(des$blocks, p)
  beta <- double(p)
  for (b in blk) beta[b$idx] <- b$coef
  beta <- beta / sqrt(quad_form(matrix(beta), blk))
  marg <- beta
  for (b in blk) marg[b$idx] <- (1 - b$rho) * beta[b$idx] + b$rho * sum(beta[b$idx])
  list(beta = beta, marginal = marg, blk = blk, sigma = 1 / sqrt(des$snr),
    conflict = which(beta != 0 & sign(marg) != sign(beta)))
}

design_data <- function(des, rep, seed_base) {
  tr <- design_truth(des)
  set.seed(seed_base + rep)
  n <- des$n
  p <- des$p
  x <- matrix(rnorm(n * p), n, p)
  for (b in tr$blk) {
    f <- rnorm(n)
    x[, b$idx] <- sqrt(b$rho) * f + sqrt(1 - b$rho) * x[, b$idx]
  }
  y <- drop(x %*% tr$beta) + tr$sigma * rnorm(n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  c(tr, list(x = x, y = y, foldid = foldid))
}

## ---------------------------------------------------------------- metrics
## coef: (p + 1) x K matrix, first row intercepts.  anchor: the full-data
## first-stage weights (univariate slopes); a "twist" is a nonzero estimate
## whose sign is opposite to its anchor (theta < 0), the only coefficients the
## tau penalty acts on.  A good twist has the true sign (e.g. a sign-conflict
## signal); a bad twist does not (a reversed signal or a null).
## W: indices of adalasso_uni's wrong nonzero signs, tracked cell by cell.
METRIC_NAMES <- c("rpe", "rev", "zero", "fp", "sign_acc", "df", "good_tw",
  "bad_tw", "conf_ok", "Wsig_true", "Wsig_zero", "Wnull_zero", "W_wrong", "new_wrong")
cell_metrics <- function(coef, d, anchor = NULL, W = integer()) {
  a0 <- coef[1L, ]
  G <- coef[-1L, , drop = FALSE]
  act <- d$beta != 0
  sb <- sign(d$beta)
  sg <- sign(G)
  rpe <- (a0^2 + quad_form(G - d$beta, d$blk)) / d$sigma^2
  wrongnz <- sg != 0 & sg != sb
  if (is.null(anchor)) anchor <- d$uni_slope
  tw <- sg * sign(anchor) < 0
  Ws <- W[act[W]]
  Wn <- W[!act[W]]
  out <- cbind(
    rpe = rpe,
    rev = colSums(sg[act, , drop = FALSE] == -sb[act]),
    zero = colSums(sg[act, , drop = FALSE] == 0),
    fp = colSums(sg[!act, , drop = FALSE] != 0),
    sign_acc = colMeans(sg == sb),
    df = colSums(sg != 0),
    good_tw = colSums(tw & !wrongnz),
    bad_tw = colSums(tw & wrongnz),
    conf_ok = if (length(d$conflict)) colSums(sg[d$conflict, , drop = FALSE] == sb[d$conflict]) else 0,
    Wsig_true = colSums(sg[Ws, , drop = FALSE] == sb[Ws]),
    Wsig_zero = colSums(sg[Ws, , drop = FALSE] == 0),
    Wnull_zero = colSums(sg[Wn, , drop = FALSE] == 0),
    W_wrong = colSums(wrongnz[W, , drop = FALSE]),
    new_wrong = colSums(wrongnz) - colSums(wrongnz[W, , drop = FALSE])
  )
  out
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

## Honest CV: the univariate weights are refitted in every training fold.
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
  path <- ada_coef_path(full, p)
  list(coef = path[, which.min(cvm)], path = path, lambda = lambda,
    cvm = cvm, imin = which.min(cvm))
}

unilasso_cv <- function(x, y, foldid, loo) {
  cv <- uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = loo,
    lambda.min.ratio = GLMNET_LMR)
  path <- as.matrix(coef(cv, s = cv$lambda))
  list(coef = as.numeric(coef(cv, s = "lambda.min")), path = path,
    lambda = cv$lambda, cvm = cv$cvm)
}

## ---------------------------------------------------------------- suni2D
## Coefficients of every grid cell as a (p + 1) x (nzeta * ntau) matrix,
## cell index = (a - 1) * nzeta + k for tau column a and zeta index k.
suni_cells <- function(fit) {
  nz <- length(fit$zeta)
  na <- length(fit$gamma)
  G <- do.call(cbind, lapply(fit$gamma, as.matrix))
  rbind(as.vector(fit$gamma0), G)
}

## Generalized anchored rule: the package's zeta-tau 1-SE rule (get1seZT)
## with the anchor cell (kr, ar) in place of the global minimum and a given
## loss threshold thr.  With the better baseline as anchor and thr = its
## cvm + cvsd this is get1seZT.
anchored_rule <- function(cvm, zeta, taum, frac, tsm, kappa, kr, ar, thr) {
  teff <- pmin(taum, tsm)
  zm <- matrix(zeta, nrow(taum), ncol(taum))
  negthr <- zm + kappa * teff
  ok <- !is.na(cvm) & cvm <= thr & zm >= zeta[kr] & negthr >= negthr[kr, ar]
  ok[kr, ar] <- TRUE
  cand <- which(ok, arr.ind = TRUE)
  best <- order(frac[cand], -zm[cand], taum[cand], decreasing = TRUE)[1L]
  cand[best, ]
}

## Analysis of one cv.suni2D fit against the truth.  base_ref: NULL for the
## plain fit, whose own tau = 0 / Inf rows are adalasso_uni / uniLasso; for
## the prior fit, list(cvm, se) of the plain fit's better baseline, so the
## 1-SE set is defined by the real baselines on the same folds, and the
## rules start from the prior fit's tau = 0 row minimum (adalasso_uni).
analyze_suni <- function(cv, d, base_ref = NULL) {
  fit <- cv$suni2D.fit
  nz <- length(fit$zeta)
  na <- length(fit$gamma)
  coef <- suni_cells(fit)
  ok <- !is.na(coef[1L, ])
  cvm <- t(cv$cvm)    # nzeta x ntau, column a = tau column a
  cvsd <- t(cv$cvsd)
  cell <- function(k, a) unname((a - 1L) * nz + k)
  kof <- function(i) (i - 1L) %% nz + 1L
  aof <- function(i) (i - 1L) %/% nz + 1L
  rowmin <- function(a) {
    v <- cvm[, a]
    if (all(is.na(v))) return(NA_integer_)
    which.min(v)       # first = largest zeta among ties
  }
  k_ada <- rowmin(na)  # tau = 0 column (last)
  k_uni <- rowmin(1L)  # tau = Inf column (first)
  i_ada <- cell(k_ada, na)
  ## adalasso_uni's (tau 0 row) wrong nonzero signs
  g_ada <- coef[-1L, i_ada]
  W <- which(g_ada != 0 & sign(g_ada) != sign(d$beta))
  met <- matrix(NA_real_, ncol(coef), length(METRIC_NAMES),
    dimnames = list(NULL, METRIC_NAMES))
  met[ok, ] <- cell_metrics(coef[, ok, drop = FALSE], d, anchor = d$uni_slope, W = W)
  ref_is_ada <- is.na(k_uni) || cvm[k_ada, na] <= cvm[k_uni, 1L]
  if (is.null(base_ref)) {
    ref <- if (ref_is_ada) c(k_ada, na) else c(k_uni, 1L)
    ref_cvm <- cvm[ref[1], ref[2]]
    ref_se <- cvsd[ref[1], ref[2]]
  } else {
    ref <- c(k_ada, na)
    ref_cvm <- base_ref$cvm
    ref_se <- base_ref$se
    ref_is_ada <- base_ref$ref_is_ada
  }
  thr <- ref_cvm + ref_se
  inR <- as.vector(!is.na(cvm) & cvm <= thr)
  taum <- if (is.matrix(fit$tau)) unname(fit$tau) else matrix(fit$tau, nz, na, byrow = TRUE)
  tsm <- matrix(fit$tau.sat, nz, na)
  frac <- ifelse(tsm > 0, pmin(taum, tsm) / tsm, 1)
  ## package selections
  pos_of <- function(sel) {
    k <- match(sel$zeta, fit$zeta)
    a <- if (!is.null(sel$position)) na - sel$position else match(sel$tau, fit$tau)
    cell(k, a)
  }
  anch <- function(mult) {
    ka <- anchored_rule(cvm, fit$zeta, taum, frac, tsm, fit$kappa,
      ref[1], ref[2], ref_cvm + mult * ref_se)
    cell(ka[1], ka[2])
  }
  ## check: with the plain fit, mult = 1 is the package rule
  if (is.null(base_ref)) {
    sa <- sulnet:::get1seZT(fit$zeta, fit$tau, fit$tau.sat, fit$kappa,
      cv$cvm, cv$cvsd, ref[1], ref[2])
    stopifnot(identical(pos_of(sa), anch(1)))
  }
  ## tau-only rule at the anchor zeta: largest tau within the threshold
  tau_only <- function(mult) {
    k <- ref[1]
    a_ok <- which(!is.na(cvm[k, ]) & cvm[k, ] <= ref_cvm + mult * ref_se)
    a_ok <- union(a_ok, ref[2])
    cell(k, a_ok[which.max(frac[k, a_ok] + 1e-9 * taum[k, a_ok] / max(taum[k, is.finite(taum[k, ])], 1))])
  }
  Ridx <- which(inR)
  if (!length(Ridx)) Ridx <- cell(ref[1], ref[2])
  pick <- function(keys) Ridx[do.call(order, lapply(keys, function(v) v[Ridx]))[1L]]
  ## adalasso_uni's own 1-SE rules: stay on the tau = 0 row and take the
  ## largest zeta within the threshold (lambda.1se on the adalasso_uni path)
  ada_se <- function(mult) {
    ks <- which(!is.na(cvm[, na]) & cvm[, na] <= ref_cvm + mult * ref_se)
    ks <- ks[ks <= k_ada]       # zeta at least the row minimum's
    cell(if (length(ks)) min(ks) else k_ada, na)
  }
  R0 <- intersect(which(inR), cell(seq_len(nz), na))
  if (!length(R0)) R0 <- i_ada
  pick0 <- function(keys) R0[do.call(order, lapply(keys, function(v) v[R0]))[1L]]
  rules <- c(
    ada0 = i_ada, uniInf = cell(k_uni, 1L),
    ada05 = ada_se(0.5), ada1 = ada_se(1),
    orc_tw0 = pick0(list(met[, "bad_tw"], -met[, "good_tw"], met[, "rpe"])),
    cvmin = pos_of(cv$cv.min), cv1se = pos_of(cv$cv.1se),
    anch1 = anch(1), anch05 = anch(0.5), anch0 = anch(0),
    tau1 = tau_only(1), tau0se = tau_only(0),
    orc_rev = pick(list(met[, "rev"], met[, "rpe"])),
    orc_tw = pick(list(met[, "bad_tw"], -met[, "good_tw"], met[, "rpe"])),
    orc_W = pick(list(-met[, "Wsig_true"], -met[, "Wnull_zero"], met[, "new_wrong"], met[, "rpe"]))
  )
  rmat <- cbind(met[rules, , drop = FALSE],
    cvm = cvm[cbind(kof(rules), aof(rules))],
    k = kof(rules), a = aof(rules),
    frac = frac[cbind(kof(rules), aof(rules))],
    zeta = fit$zeta[kof(rules)], tau = taum[cbind(kof(rules), aof(rules))])
  rownames(rmat) <- names(rules)
  ## the 1-SE set
  RM <- met[Ridx, , drop = FALSE]
  a0 <- met[i_ada, ]
  Rset <- c(
    size = length(Ridx), frac_grid = length(Ridx) / sum(ok),
    ref_is_ada = as.numeric(ref_is_ada),
    nW = length(W),
    share_fewer_rev = mean(RM[, "rev"] < a0["rev"]),
    share_fewer_badtw = mean(RM[, "bad_tw"] < a0["bad_tw"]),
    share_badtw0 = mean(RM[, "bad_tw"] == 0),
    share_Wsig_true = mean(RM[, "Wsig_true"] > 0),
    share_Wsig_fixed = if (a0["rev"] > 0) mean(RM[, "Wsig_zero"] + RM[, "Wsig_true"] == a0["rev"]) else NA,
    share_better = mean(RM[, "bad_tw"] < a0["bad_tw"] & RM[, "good_tw"] >= a0["good_tw"] &
      RM[, "new_wrong"] == 0),
    min_badtw = min(RM[, "bad_tw"]), max_Wsig_true = max(RM[, "Wsig_true"]),
    worst_rpe = max(RM[, "rpe"]),
    excess_uni = (cvm[k_uni, 1L] - cvm[k_ada, na]) / d$sigma^2,
    thr_se = ref_se / d$sigma^2, ref_cvm = ref_cvm, ref_se = ref_se
  )
  list(rules = rmat, Rset = Rset, W = W,
    rule_coef = coef[, rules],
    grid = list(cvm = cvm, cvsd = cvsd, frac = frac, zeta = fit$zeta,
      tau = taum, tau.sat = fit$tau.sat,
      met = lapply(setNames(colnames(met), colnames(met)), function(m) matrix(met[, m], nz, na))),
    coef_ada0 = coef[, i_ada], coef_uniInf = coef[, cell(k_uni, 1L)],
    tau0_path = coef[, cell(seq_len(nz), na)], inf_path = coef[, cell(seq_len(nz), 1L)])
}

## Endpoint check: suni2D row vs. the separately fitted baseline
endpoint_check <- function(coef_row_cv, path_row, base, d) {
  dcoef <- coef_row_cv - base$coef
  m_row <- cell_metrics(cbind(coef_row_cv, base$coef), d)
  orc_row <- min(cell_metrics(path_row[, !is.na(path_row[1L, ]), drop = FALSE], d)[, "rpe"])
  orc_base <- min(cell_metrics(base$path, d)[, "rpe"])
  c(
    rpe_suni = m_row[1, "rpe"], rpe_base = m_row[2, "rpe"],
    rev_suni = m_row[1, "rev"], rev_base = m_row[2, "rev"],
    zero_suni = m_row[1, "zero"], zero_base = m_row[2, "zero"],
    df_suni = m_row[1, "df"], df_base = m_row[2, "df"],
    sign_disagree = sum(sign(coef_row_cv[-1L]) != sign(base$coef[-1L])),
    dist = sqrt((dcoef[1L]^2 + quad_form(matrix(dcoef[-1L]), d$blk)) / d$sigma^2),
    oracle_suni = orc_row, oracle_base = orc_base
  )
}

## ---------------------------------------------------------------- true-sign prior
## suni2D with the true signs as the beta input but univariate magnitudes:
## prior p_j = s_j |cor(x_j, y)| for every predictor, s_j the true sign of a
## signal and the sample marginal sign of a null.  With prior.anchor =
## "median" and a prior on every predictor, the package's rescaling factor
## kappa / median|p| is exactly 1, so the first-stage weights are s_j |b_j|
## (b_j the univariate slope): tau = 0 is still adalasso_uni, and tau
## anchors the signals at their true signs.  Every training fold recomputes
## its own |cor| (honest first stage) and refits the full-data zeta and tau
## values, as cv.suni2D does; the selections mirror cv.suni2D.
cv_suni_prior <- function(x, y, foldid, s_true, tau.grid = "negative_threshold", ntau = 20L,
                          lambda.factor = SULNET_LMR) {
  pri <- function(xx, yy) {
    r <- drop(cor(xx, yy))
    s <- ifelse(s_true != 0, s_true, sign(r))
    s * abs(r)
  }
  common <- list(method = "zeta_tau", standardize = FALSE,
    lambda.factor = lambda.factor, prior.anchor = "median")
  full <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = pri(x, y),
    tau.grid = tau.grid, ntau = ntau), common))
  zt.rows <- is.matrix(full$tau)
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
      beta = pri(x[tr, , drop = FALSE], y[tr])), fold.pen, common))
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
  c(list(zeta = full$zeta, tau = full$tau, cvm = cvm, cvsd = cvsd,
    suni2D.fit = full), lamin)
}

## ---------------------------------------------------------------- one rep
run_rep <- function(des, rep, seed_base, tau.grid = "negative_threshold", ntau = 20L,
                    prior = FALSE, keep_grid = TRUE) {
  d <- design_data(des, rep, seed_base)
  lf <- if (is.null(des$lambda.factor)) SULNET_LMR else des$lambda.factor
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  tm <- c()
  t0 <- proc.time()[[3]]
  ada <- ada_uni_cv(d$x, d$y, d$foldid)
  tm["ada"] <- proc.time()[[3]] - t0
  t0 <- proc.time()[[3]]
  uni <- unilasso_cv(d$x, d$y, d$foldid, loo = FALSE)
  uniloo <- unilasso_cv(d$x, d$y, d$foldid, loo = TRUE)
  tm["uni"] <- proc.time()[[3]] - t0
  t0 <- proc.time()[[3]]
  warn <- character()
  cv <- withCallingHandlers(
    sulnet::cv.suni2D(d$x, d$y, foldid = d$foldid, method = "zeta_tau",
      standardize = FALSE, lambda.factor = lf, tau.grid = tau.grid,
      ntau = ntau),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  tm["suni"] <- proc.time()[[3]] - t0
  d$uni_slope <- first_uni(d$x, d$y)
  an <- analyze_suni(cv, d)
  base <- cell_metrics(cbind(ada$coef, uni$coef, uniloo$coef), d, W = an$W)
  pr <- NULL
  if (prior) {
    t0 <- proc.time()[[3]]
    warnp <- character()
    cvp <- withCallingHandlers(
      cv_suni_prior(d$x, d$y, d$foldid, sign(d$beta), tau.grid = tau.grid, ntau = ntau,
        lambda.factor = lf),
      warning = function(w) {
        warnp <<- c(warnp, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    tm["prior"] <- proc.time()[[3]] - t0
    anp <- analyze_suni(cvp, d, base_ref = list(cvm = an$Rset[["ref_cvm"]],
      se = an$Rset[["ref_se"]], ref_is_ada = an$Rset[["ref_is_ada"]]))
    pr <- list(rules = anp$rules, Rset = anp$Rset, W = anp$W,
      rule_coef = anp$rule_coef, grid = if (keep_grid) anp$grid,
      check_ada = endpoint_check(anp$coef_ada0, anp$tau0_path, ada, d),
      check_uni = endpoint_check(anp$coef_uniInf, anp$inf_path, uni, d),
      warnings = unique(warnp))
  }
  rownames(base) <- c("adalasso_uni", "uniLasso", "uniLasso_loo")
  ## sample marginal sign errors on the signals
  act <- which(d$beta != 0)
  b1 <- d$uni_slope
  list(
    design = des$name, rep = rep, base = base, rules = an$rules,
    Rset = an$Rset, grid = if (keep_grid) an$grid, W = an$W, prior = pr,
    rule_coef = an$rule_coef,
    base_coef = cbind(adalasso_uni = ada$coef, uniLasso = uni$coef, uniLasso_loo = uniloo$coef),
    beta = d$beta, marginal = d$marginal, uni_slope = b1,
    check_ada = endpoint_check(an$coef_ada0, an$tau0_path, ada, d),
    check_uni = endpoint_check(an$coef_uniInf, an$inf_path, uni, d),
    check_uniloo = endpoint_check(an$coef_uniInf, an$inf_path, uniloo, d),
    marg_wrong = sum(sign(b1[act]) != sign(d$beta[act])),
    n_conflict = length(d$conflict),
    times = tm, warnings = unique(warn)
  )
}
