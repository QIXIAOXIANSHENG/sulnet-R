## Copied from inst/simulation/linear_sign_rashomon/followup/followup_lib.R (commit a50d434).
## Only change: the header that sourced ../sign_rashomon_lib.R is removed (see
## study5_rashomon/linear/tasks.R).
## Follow-up to the sign-Rashomon study, on the same data and folds.
##   Q1  Does a longer zeta grid help?  The grid of the main study (100 values
##       down to lambda.factor * zeta_max) is extended with the same log
##       spacing down to 1e-6 * zeta_max, so every main-study cell is kept and
##       only cells with smaller zeta are added.
##   Q2  Along the whole grid, not only inside the 1-SE set, does a coefficient
##       that adalasso_uni reverses ever reach its true sign, and at what CV
##       error and prediction error?
##   Q3  prior.anchor = "max" versus "median".  (a) With a prior on every
##       predictor (the main study's true-sign prior) the anchor rescales all
##       full-data first-stage weights by one factor, which the data-derived
##       zeta and tau grids absorb; but each training fold has its own factor
##       (exactly 1 with "median", max|cor| / median|cor| with "max"), so the
##       CV differs.  (b) The package's usual call, beta = the true signs
##       (+1 / -1 on the signals, 0 = no prior on the nulls), where the anchor
##       sets how strongly the signals are weighted against the nulls, and a
##       control with the same support information but sample signs.
## Requires the main study's per-replicate files (MAIN_DIR) for the 1-SE
## threshold and the main-grid CV errors.

LF_LONG <- 1e-6

## Extend a decreasing geometric zeta grid with its own ratio down to
## to * zeta[1].
extend_zeta <- function(zeta, to = LF_LONG) {
  nz <- length(zeta)
  r <- zeta[nz] / zeta[nz - 1L]
  m <- ceiling(log(to * zeta[1L] / zeta[nz]) / log(r))
  if (m < 1L) return(zeta)
  c(zeta, zeta[nz] * r^seq_len(m))
}

## cv_suni_prior with a general prior function and anchor, and an optional
## zeta grid (the full-data fit's grid; the folds refit its zeta and tau).
cv_suni_prior2 <- function(x, y, foldid, prior_fun, anchor = "median",
                           tau.grid = "negative_threshold", ntau = 20L,
                           lambda.factor = SULNET_LMR, extend_to = NULL) {
  common <- list(method = "zeta_tau", standardize = FALSE,
    lambda.factor = lambda.factor, prior.anchor = anchor)
  full <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = prior_fun(x, y),
    tau.grid = tau.grid, ntau = ntau), common))
  if (!is.null(extend_to)) {
    full <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = prior_fun(x, y),
      zeta = extend_zeta(full$zeta, extend_to), tau.grid = tau.grid, ntau = ntau), common))
  }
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
      beta = prior_fun(x[tr, , drop = FALSE], y[tr])), fold.pen, common))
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

## Q2: fate of every reversed signal over a whole grid.
##   coef: (p + 1) x cells; cvm, rpe: nz x na (column a = tau column a,
##   a = 1 is tau = Inf, a = na is tau = 0); frac: nz x na saturation share.
##   W, k_ada, ref_cvm, ref_se: from the main study (adalasso_uni = the
##   tau = 0 row's CV choice on the main grid, and the 1-SE threshold).
reversal_paths <- function(coef, cvm, rpe, frac, zeta, d, W, k_ada, ref_cvm, ref_se,
                           nz_main = length(zeta)) {
  act <- d$beta != 0
  R <- W[act[W]]
  if (!length(R)) return(NULL)
  nz <- nrow(cvm)
  na <- ncol(cvm)
  cv <- as.vector(cvm)
  rp <- as.vector(rpe)
  fr <- as.vector(frac)
  valid <- !is.na(cv)
  kof <- (seq_along(cv) - 1L) %% nz + 1L
  aof <- (seq_along(cv) - 1L) %/% nz + 1L
  thr <- ref_cvm + ref_se
  i_ada <- (na - 1L) * nz + k_ada
  G <- coef[-1L, , drop = FALSE]
  sb <- sign(d$beta)
  S <- sign(G[R, , drop = FALSE]) == sb[R]          # true sign, |R| x cells
  S[, !valid] <- FALSE
  ex <- function(i) (cv[i] - ref_cvm) / ref_se
  sig <- do.call(rbind, lapply(seq_along(R), function(r) {
    j <- R[r]
    tru <- which(S[r, ])
    rowk <- (rev(seq_len(na)) - 1L) * nz + k_ada      # tau 0 -> Inf at adalasso_uni's zeta
    sk <- sign(G[j, rowk])
    fate <- if (any(sk == sb[j], na.rm = TRUE)) "true" else if (any(sk == 0, na.rm = TRUE)) "zero" else "wrong"
    best <- if (length(tru)) tru[which.min(cv[tru])] else NA_integer_
    data.frame(j = j, beta = d$beta[j], fixable = sign(d$uni_slope[j]) == sb[j],
      n_true = length(tru), share_true = length(tru) / sum(valid),
      any_true = length(tru) > 0,
      any_true_main = any(kof[tru] <= nz_main),
      any_true_ext = any(kof[tru] > nz_main),
      any_true_1se = any(cv[tru] <= thr),
      any_true_inf = any(aof[tru] == 1L),
      fate_tau_at_ada_zeta = fate,
      best_excess_se = if (length(tru)) ex(best) else NA_real_,
      best_drpe = if (length(tru)) rp[best] - rp[i_ada] else NA_real_,
      best_coef_ratio = if (length(tru)) G[j, best] / d$beta[j] else NA_real_,
      best_log10_zeta_ratio = if (length(tru)) log10(zeta[kof[best]] / zeta[k_ada]) else NA_real_,
      best_frac = if (length(tru)) fr[best] else NA_real_,
      best_in_ext = if (length(tru)) kof[best] > nz_main else NA,
      orc_drpe = if (length(tru)) min(rp[tru]) - rp[i_ada] else NA_real_)
  }))
  all_true <- which(colSums(S) == length(R))
  bestall <- if (length(all_true)) all_true[which.min(cv[all_true])] else NA_integer_
  rep <- c(nR = length(R), n_fixable = sum(sig$fixable),
    all_any = length(all_true) > 0,
    all_any_1se = any(cv[all_true] <= thr),
    all_best_excess_se = if (length(all_true)) ex(bestall) else NA_real_,
    all_best_drpe = if (length(all_true)) rp[bestall] - rp[i_ada] else NA_real_,
    all_orc_drpe = if (length(all_true)) min(rp[all_true]) - rp[i_ada] else NA_real_,
    rpe_ada = rp[i_ada])
  list(sig = sig, rep = rep)
}

lite_grid <- function(an, keep = c("rpe", "rev", "zero", "fp", "bad_tw", "good_tw",
                                   "conf_ok", "Wsig_true")) {
  g <- an$grid
  list(cvm = g$cvm, cvsd = g$cvsd, frac = g$frac, zeta = g$zeta, tau = g$tau,
    met = g$met[keep])
}

sign_raw <- function(coef, idx) {
  s <- sign(coef[1L + idx, , drop = FALSE]) + 1
  s[is.na(s)] <- 3
  matrix(as.raw(s), nrow(s))
}

## ---------------------------------------------------------------- one rep
run_rep_followup <- function(des, rep, seed_base, main, tau.grid = "negative_threshold",
                             ntau = 20L) {
  d <- design_data(des, rep, seed_base)
  d$uni_slope <- first_uni(d$x, d$y)
  lf0 <- if (is.null(des$lambda.factor)) SULNET_LMR else des$lambda.factor
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  tm <- c()
  quiet <- function(expr) withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"))
  ref <- list(cvm = main$Rset[["ref_cvm"]], se = main$Rset[["ref_se"]],
    ref_is_ada = main$Rset[["ref_is_ada"]])
  k_ada <- main$rules["ada0", "k"]
  common <- list(method = "zeta_tau", standardize = FALSE, lambda.factor = lf0,
    tau.grid = tau.grid, ntau = ntau)
  t0 <- proc.time()[[3]]
  ada <- ada_uni_cv(d$x, d$y, d$foldid)
  uni <- unilasso_cv(d$x, d$y, d$foldid, loo = FALSE)
  tm["base"] <- proc.time()[[3]] - t0

  ## ---- main grid: full-data refit (same cells as the main study's fit)
  t0 <- proc.time()[[3]]
  fit0 <- quiet(do.call(sulnet::suni2D, c(list(x = d$x, y = d$y), common)))
  coef0 <- suni_cells(fit0)
  nz0 <- length(fit0$zeta)
  rpe0 <- matrix(NA_real_, nz0, ncol(coef0) / nz0)
  ok0 <- !is.na(coef0[1L, ])
  rpe0[ok0] <- cell_metrics(coef0[, ok0, drop = FALSE], d)[, "rpe"]
  check_refit <- max(abs(rpe0 - main$grid$met$rpe), na.rm = TRUE)
  q2_main <- reversal_paths(coef0, main$grid$cvm, main$grid$met$rpe, main$grid$frac,
    fit0$zeta, d, main$W, k_ada, ref$cvm, ref$se)
  tm["refit"] <- proc.time()[[3]] - t0

  ## ---- Q1/Q2: plain fit on the extended zeta grid
  t0 <- proc.time()[[3]]
  zlong <- extend_zeta(fit0$zeta, LF_LONG)
  cvL <- quiet(do.call(sulnet::cv.suni2D, c(list(x = d$x, y = d$y, foldid = d$foldid,
    zeta = zlong), common)))
  anL <- analyze_suni(cvL, d)
  coefL <- suni_cells(cvL$suni2D.fit)
  q2_long <- reversal_paths(coefL, anL$grid$cvm, anL$grid$met$rpe, anL$grid$frac,
    cvL$suni2D.fit$zeta, d, main$W, k_ada, ref$cvm, ref$se, nz_main = nz0)
  shared <- seq_len(nz0)
  lf6 <- list(rules = anL$rules, Rset = anL$Rset, W = anL$W, grid = lite_grid(anL),
    nz_main = nz0, nzeta = length(zlong),
    shared_cvm_diff = max(abs(anL$grid$cvm[shared, ] - main$grid$cvm), na.rm = TRUE),
    check_ada = endpoint_check(anL$coef_ada0, anL$tau0_path, ada, d),
    check_uni = endpoint_check(anL$coef_uniInf, anL$inf_path, uni, d),
    signs = sign_raw(coefL, which(d$beta != 0)),
    R_coef = coefL[1L + main$W[d$beta[main$W] != 0], , drop = FALSE])
  tm["long"] <- proc.time()[[3]] - t0

  ## ---- Q1 for the true-sign prior (main-study prior, extended grid)
  t0 <- proc.time()[[3]]
  s_true <- sign(d$beta)
  pri_mag <- function(xx, yy) {
    r <- drop(cor(xx, yy))
    ifelse(s_true != 0, s_true, sign(r)) * abs(r)
  }
  cvpL <- quiet(cv_suni_prior2(d$x, d$y, d$foldid, pri_mag, "median", tau.grid, ntau, lf0,
    extend_to = LF_LONG))
  anpL <- analyze_suni(cvpL, d, base_ref = list(cvm = anL$Rset[["ref_cvm"]],
    se = anL$Rset[["ref_se"]], ref_is_ada = anL$Rset[["ref_is_ada"]]))
  prior_lf6 <- list(rules = anpL$rules, Rset = anpL$Rset,
    shared_cvm_diff = max(abs(t(cvpL$cvm)[shared, ] - main$prior$grid$cvm), na.rm = TRUE))
  tm["prior_long"] <- proc.time()[[3]] - t0

  ## ---- Q3: anchors and prior forms, main grid; 1-SE threshold = main baseline
  ##   p1max:      the main-study prior s_j |cor_j| on every predictor, "max"
  ##   sign_max:   beta = true signs (+1/-1 signals, 0 = no prior on nulls), "max"
  ##   sign_median the same with "median"
  ##   supp_max:   beta = sample marginal signs on the signals, 0 on the nulls,
  ##               "max": the support information of sign_max without the
  ##               true signs (control)
  t0 <- proc.time()[[3]]
  pri_sign <- function(xx, yy) s_true
  pri_supp <- function(xx, yy) {
    r <- drop(cor(xx, yy))
    ifelse(s_true != 0, sign(r), 0)
  }
  q3_one <- function(pf, an) {
    cvp <- quiet(cv_suni_prior2(d$x, d$y, d$foldid, pf, an, tau.grid, ntau, lf0))
    a <- analyze_suni(cvp, d, base_ref = ref)
    list(rules = a$rules, Rset = a$Rset, W = a$W,
      grid = list(cvm = a$grid$cvm, zeta = a$grid$zeta,
        met = a$grid$met[c("rpe", "rev", "bad_tw", "conf_ok")]),
      rule_coef = a$rule_coef,
      check_ada = endpoint_check(a$coef_ada0, a$tau0_path, ada, d))
  }
  q3 <- list(p1max = q3_one(pri_mag, "max"), sign_max = q3_one(pri_sign, "max"),
    sign_median = q3_one(pri_sign, "median"), supp_max = q3_one(pri_supp, "max"))
  ## p1max against the main-study prior fit (anchor "median"): same full-data
  ## path up to a common zeta scale; the folds' rescale factors differ
  px <- q3$p1max
  idn <- c(
    cvm_maxdiff = max(abs(px$grid$cvm - main$prior$grid$cvm), na.rm = TRUE),
    cvm_rel = max(abs(px$grid$cvm / main$prior$grid$cvm - 1), na.rm = TRUE),
    same_cells = mean(px$rules[, "k"] == main$prior$rules[, "k"] &
      px$rules[, "a"] == main$prior$rules[, "a"]),
    zeta_ratio_min = min(px$grid$zeta / main$prior$grid$zeta),
    zeta_ratio_max = max(px$grid$zeta / main$prior$grid$zeta))
  q3$p1max$grid <- NULL
  tm["q3"] <- proc.time()[[3]] - t0

  list(design = des$name, rep = rep, check_refit = check_refit,
    q2_main = q2_main, q2_long = q2_long, lf6 = lf6, prior_lf6 = prior_lf6,
    q3 = q3, identity = idn, times = tm)
}
