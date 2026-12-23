## Common method panel, selection rules and evaluation metrics of the linear
## paper simulations (Studies 1-5). See ../../README.md for the protocol and
## the study READMEs for what each study runs.
##
## Methods (every one fitted on the same training data and 10 CV folds; no
## random numbers are drawn by any fit):
##   lasso            cv.glmnet(lambda.min.ratio = 1e-4)
##   adalasso_uni     adaptive lasso, weights 1 / |univariate slope|
##   adalasso_lasso   adaptive lasso, weights 1 / |lasso coefficient| (the
##                    lasso at its CV minimum, refitted with an inner CV in
##                    every training fold)
##                    Both adaptive lassos: honest CV (the first stage is
##                    refitted on the training part of each fold), a path of
##                    200 lambdas down to 1e-6 lambda_max, the fold-weighted
##                    MSE and its fold-level SE (ada_cv of compare_linear.R).
##   uniLasso_loo     uniLasso::cv.uniLasso(loo = TRUE,  lambda.min.ratio = 1e-4)
##   uniLasso         uniLasso::cv.uniLasso(loo = FALSE, lambda.min.ratio = 1e-4)
##   asymLASSO        asymmetric lasso of Kawaguchi et al. (2021): a lasso on
##                    [X, -X] with lower limits 0 and penalty factors (t, 1 - t),
##                    t = 0.05, ..., 0.95 (asym_cv of linear_tuned)
##   suni_uni, suni_lasso, suni_enet, suni_ridge, suni_relaxed
##                    sulnet::cv.suni2D(method = "zeta_tau", standardize = FALSE,
##                    beta = NULL / "lasso" / "enet" / "ridge" / "relaxed"), every
##                    other argument at the sulnet 0.5.2 default (lambda.factor
##                    1e-4, 100 zeta x 20 tau rectangular grid, prior.control
##                    defaults, prior.anchor "max" for lasso / enet / ridge and
##                    "none" for relaxed). Character priors are refitted in every
##                    training fold (inner CV on the remaining folds); the folds
##                    refit the full-data zeta and tau values.
## glmnet.control(fdev = 0, devmax = 1) while the panel runs, as in every
## earlier linear study (the default would stop high-SNR paths early).
##
## Selection rules (columns "<method>.<rule>" of the coefficient matrix):
##   min        CV minimum (glmnet lambda.min; suni2D cv.min)
##   1se        glmnet lambda.1se (fold-level SE); adaptive lassos: largest
##              lambda within one fold-level SE of the minimum, on the path of
##              the CV-min first stage; asymLASSO: lambda.1se of the t chosen
##              by the CV minimum; suni2D: the package's sign-guided 1-SE rule
##              (cv.1se, per-observation SE, get1seZT)
##   tau0       suni2D only: CV minimum within the tau = 0 column (the
##              adaptive lasso with the guide's weights, same zeta grid)
##   tau0_1se   suni2D only: largest zeta within one SE of tau0, tau = 0
##   tauInf     suni2D only: CV minimum within the tau = Inf column (the
##              sign-constrained fit)

SULNET_EXPECTED <- "0.5.2"
SULNET_COMMIT <- "4a46968"

GLMNET_LMR <- 1e-4
ADA_LMR <- 1e-6
ADA_NLAMBDA <- 200L
ASYM_TAU <- seq(0.05, 0.95, by = 0.05)
SUNI_BASE <- list(method = "zeta_tau", standardize = FALSE)
SUNI_GUIDES <- list(uni = NULL, lasso = "lasso", enet = "enet", ridge = "ridge",
  relaxed = "relaxed")
BASELINE_METHODS <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso_loo",
  "uniLasso", "asymLASSO")
CORE_METHODS <- c(BASELINE_METHODS, paste0("suni_", names(SUNI_GUIDES)))
SUNI_RULES <- c("min", "1se", "tau0", "tau0_1se", "tauInf")
TAU_CATS <- c("compatible", "zero", "interior", "saturated")

## ------------------------------------------------------------ bookkeeping
## A recorder collects the elapsed seconds, warnings and errors of each fit.
new_recorder <- function() {
  e <- new.env()
  e$seconds <- numeric(0)
  e$warnings <- list()
  e$errors <- character(0)
  e
}
record <- function(rec, name, expr) {
  t0 <- proc.time()[["elapsed"]]
  w <- character(0)
  out <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      rec$errors[name] <- conditionMessage(e)
      NULL
    }),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond))
      invokeRestart("muffleWarning")
    }
  )
  rec$seconds[name] <- proc.time()[["elapsed"]] - t0
  if (length(w)) rec$warnings[[name]] <- unique(w)
  out
}
with_glmnet_control <- function(expr) {
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  expr
}

## A selection set: list(coef = (p + 1) x R matrix, intercept in row 1,
## columns = rules; info = data frame, one row per rule).
sel_info <- function(rule, pen1 = NA_real_, pen2 = NA_real_, i1 = NA_integer_,
                     n1 = NA_integer_, i2 = NA_integer_, n2 = NA_integer_,
                     cvm = NA_real_, cvsd = NA_real_, tau_sat = NA_real_,
                     frac = NA_real_, tau_cat = NA_character_, n_twist = NA_real_) {
  data.frame(rule = rule, pen1 = pen1, pen2 = pen2, i1 = i1, n1 = n1, i2 = i2,
    n2 = n2, cvm = cvm, cvsd = cvsd, tau_sat = tau_sat, frac = frac,
    tau_cat = tau_cat, n_twist = n_twist, stringsAsFactors = FALSE)
}
## Combine named selection sets into one coefficient matrix and info table
assemble <- function(sets, p) {
  sets <- sets[!vapply(sets, is.null, TRUE)]
  if (!length(sets)) {
    return(list(coef = matrix(0, p + 1L, 0L), info = sel_info(character(0))))
  }
  coef <- do.call(cbind, lapply(names(sets), function(m) {
    cm <- sets[[m]]$coef
    colnames(cm) <- paste(m, colnames(cm), sep = ".")
    cm
  }))
  info <- do.call(rbind, lapply(names(sets), function(m) {
    cbind(method = m, sets[[m]]$info, stringsAsFactors = FALSE)
  }))
  info$id <- paste(info$method, info$rule, sep = ".")
  rownames(info) <- NULL
  list(coef = coef, info = info)
}

## ------------------------------------------------------------ glmnet family
sel_glmnet <- function(cv) {
  rules <- c(min = "lambda.min", `1se` = "lambda.1se")
  coef <- vapply(rules, function(s) as.numeric(coef(cv, s = s)),
    numeric(length(as.numeric(coef(cv, s = "lambda.min")))))
  lam <- c(cv$lambda.min, cv$lambda.1se)
  i <- match(lam, cv$lambda)
  list(coef = coef, info = sel_info(names(rules), pen1 = lam, i1 = i,
    n1 = length(cv$lambda), cvm = cv$cvm[i], cvsd = cv$cvsd[i]))
}

## ------------------------------------------------------------ adaptive lasso
## (compare_linear.R / matched_sensitivity_lib.R)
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
ada_predict <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] * rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s)
}
ada_coef <- function(af, s, p) {
  cs <- as.numeric(coef(af$fit, s = s))
  b <- double(p)
  if (length(af$keep)) b[af$keep] <- cs[1L + seq_along(af$keep)] * af$scale
  c(cs[1L], b)
}
first_uni <- function(x, y, foldid = NULL) drop(stats::cov(x, y)) / apply(x, 2L, stats::var)
first_lasso <- function(x, y, foldid) {
  as.numeric(coef(glmnet::cv.glmnet(x, y, foldid = foldid,
    lambda.min.ratio = GLMNET_LMR), s = "lambda.min"))[-1L]
}
## Honest CV; returns the min and 1-SE selections of one second-stage path
ada_cv <- function(x, y, foldid, b, first) {
  p <- ncol(x)
  if (all(b == 0)) {
    cf <- c(mean(y), double(p))
    return(list(coef = cbind(min = cf, `1se` = cf),
      info = sel_info(c("min", "1se"), pen1 = Inf)))
  }
  full <- ada_path(x, y, b)
  lambda <- full$fit$lambda
  nfolds <- max(foldid)
  cvraw <- matrix(NA_real_, nfolds, length(lambda))
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    inner <- as.integer(factor(foldid[tr]))
    bk <- first(x[tr, , drop = FALSE], y[tr], inner)
    pred <- if (all(bk == 0)) {
      matrix(mean(y[tr]), sum(!tr), length(lambda))
    } else {
      ada_predict(ada_path(x[tr, , drop = FALSE], y[tr], bk, lambda),
        x[!tr, , drop = FALSE], lambda)
    }
    cvraw[k, ] <- colMeans((y[!tr] - pred)^2)
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(colSums(nk * sweep(cvraw, 2L, cvm)^2) / sum(nk) / (nfolds - 1L))
  imin <- which.min(cvm)
  i1 <- min(which(cvm <= cvm[imin] + cvsd[imin]))
  i <- c(imin, i1)
  list(coef = cbind(min = ada_coef(full, lambda[imin], p),
    `1se` = ada_coef(full, lambda[i1], p)),
    info = sel_info(c("min", "1se"), pen1 = lambda[i], i1 = i,
      n1 = length(lambda), cvm = cvm[i], cvsd = cvsd[i]))
}

## ------------------------------------------------------------ asymLASSO
## asym_cv of linear_tuned/fit_methods_tuned.R; the pair (t, lambda) with the
## smallest CV error (first t among ties), and lambda.1se at that t.
asym_cv <- function(x, y, foldid, taus = ASYM_TAU) {
  p <- ncol(x)
  xx <- cbind(x, -x)
  best <- NULL
  for (tk in taus) {
    cv <- glmnet::cv.glmnet(xx, y, foldid = foldid, lower.limits = 0,
      penalty.factor = rep(c(tk, 1 - tk), each = p), lambda.min.ratio = GLMNET_LMR)
    i <- match(cv$lambda.min, cv$lambda)
    if (is.null(best) || cv$cvm[i] < best$cvm) best <- list(cvm = cv$cvm[i], tau = tk, fit = cv)
  }
  cf <- function(s) {
    b <- as.numeric(coef(best$fit, s = s))
    c(b[1L], b[1L + seq_len(p)] - b[1L + p + seq_len(p)])
  }
  cv <- best$fit
  lam <- c(cv$lambda.min, cv$lambda.1se)
  i <- match(lam, cv$lambda)
  list(coef = cbind(min = cf("lambda.min"), `1se` = cf("lambda.1se")),
    info = sel_info(c("min", "1se"), pen1 = lam, pen2 = best$tau, i1 = i,
      n1 = length(cv$lambda), cvm = cv$cvm[i], cvsd = cv$cvsd[i]))
}

## ------------------------------------------------------------ suni2D
fit_suni_cv <- function(x, y, foldid, beta = NULL, extra = list()) {
  a <- c(list(x = x, y = y, foldid = foldid), SUNI_BASE, extra)
  if (!is.null(beta)) a$beta <- beta
  cv <- do.call(sulnet::cv.suni2D, a)
  if (length(cv$tau) == 1L && cv$tau == 0 && is.null(extra[["tau"]])) {
    # Zero saturation on the full data need not persist in every fold.
    a$zeta <- cv$zeta
    a$tau <- c(Inf, 0)
    cv$hard_endpoint <- do.call(sulnet::cv.suni2D, a)
  }
  cv
}

## cv.suni2D (zeta_tau) with a prior that every fit -- the full data and each
## training fold -- computes from its own rows (prior_fun(x, y)); the folds
## refit the full-data zeta and tau values. Mirrors cv.suni2D of sulnet 0.5.2
## (cv_suni_foldprior of sign_prior_robustness/robust_lib.R).
cv_suni_foldprior <- function(x, y, foldid, prior_fun, args = list()) {
  args <- c(SUNI_BASE, args)
  full <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = prior_fun(x, y)), args))
  zt.rows <- is.matrix(full$tau)
  fargs <- args
  fargs$tau.grid <- NULL
  fargs$ntau <- NULL
  fargs$zeta <- NULL
  fargs$tau <- NULL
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
  if (length(full$tau) == 1L && full$tau == 0 && is.null(args[["tau"]])) {
    zargs <- args[setdiff(names(args), names(SUNI_BASE))]
    zargs$tau <- c(Inf, 0)
    zargs$zeta <- full$zeta
    obj$hard_endpoint <- cv_suni_foldprior(x, y, foldid, prior_fun, zargs)
  }
  obj
}

## Selections of a cv.suni2D fit (rules SUNI_RULES) with, per selected cell,
## the tau-penalty category:
##   compatible  tau_sat(zeta) = 0: the tau = 0 fit already agrees with every
##               guide sign, so tau has no effect at this zeta
##   zero        tau = 0 (and tau_sat > 0)
##   interior    0 < tau < tau_sat(zeta)
##   saturated   tau >= tau_sat(zeta) > 0: the sign-constrained fit
## n_twist counts nonzero coefficients whose sign is opposite to the guide
## (the full-data first-stage weight), the only ones tau penalizes.
suni_cells <- function(fit) {
  rbind(as.vector(fit$gamma0), do.call(cbind, lapply(fit$gamma, as.matrix)))
}
sel_suni <- function(cv, rules = SUNI_RULES) {
  fit <- cv$suni2D.fit
  nz <- length(fit$zeta)
  na <- length(fit$gamma)
  cvm <- t(cv$cvm)
  cvsd <- t(cv$cvsd)
  taum <- if (is.matrix(fit$tau)) unname(fit$tau) else matrix(fit$tau, nz, na, byrow = TRUE)
  pos_of <- function(sel) {
    c(match(sel$zeta, fit$zeta),
      if (!is.null(sel$position)) na - sel$position else match(sel$tau, fit$tau))
  }
  a0 <- na
  if ("tauInf" %in% rules && !all(is.infinite(taum[, 1L])) && is.null(cv$hard_endpoint))
    stop("No constrained endpoint was fitted")
  if (any(c("tau0", "tau0_1se") %in% rules) && !all(taum[, na] == 0))
    stop("No zero endpoint was fitted")
  k0 <- which.min(cvm[, a0])
  thr0 <- cvm[k0, a0] + cvsd[k0, a0]
  ks <- which(!is.na(cvm[, a0]) & cvm[, a0] <= thr0)
  ks <- ks[ks <= k0]
  cells <- list(
    min = pos_of(cv$cv.min),
    `1se` = pos_of(cv$cv.1se),
    tau0 = c(k0, a0),
    tau0_1se = c(min(ks), a0),
    tauInf = c(which.min(cvm[, 1L]), 1L)
  )[rules]
  guide <- fit$beta
  coef <- vapply(cells, function(ka) {
    c(fit$gamma0[ka[1], ka[2]], as.numeric(fit$gamma[[ka[2]]][, ka[1]]))
  }, numeric(nrow(fit$gamma[[1L]]) + 1L))
  info <- do.call(rbind, lapply(names(cells), function(r) {
    k <- cells[[r]][1]
    a <- cells[[r]][2]
    tau <- taum[k, a]
    tsat <- fit$tau.sat[k]
    cat <- if (is.na(tsat)) NA_character_ else if (tsat <= 0) "compatible" else
      if (tau == 0) "zero" else if (tau >= tsat) "saturated" else "interior"
    g <- coef[-1L, r]
    sel_info(r, pen1 = fit$zeta[k], pen2 = tau, i1 = k, n1 = nz, i2 = a, n2 = na,
      cvm = cvm[k, a], cvsd = cvsd[k, a], tau_sat = tsat,
      frac = if (is.na(tsat)) NA_real_ else if (tsat > 0) min(tau, tsat) / tsat else 1,
      tau_cat = cat, n_twist = sum(sign(g) * sign(guide) < 0))
  }))
  ## the CV profile over tau: best CV error in each tau column minus the
  ## global minimum (rectangular grid: column a = tau value a)
  colmin <- apply(cvm, 2L, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
  diag <- list(
    tau_profile = colmin - min(colmin, na.rm = TRUE),
    tau = if (is.matrix(fit$tau)) NULL else fit$tau,
    tau_max_sat = max(fit$tau.sat, na.rm = TRUE),
    computed_fraction = mean(!is.na(cvm)),
    guide = guide,
    prior_lambda = if (!is.null(fit$prior)) fit$prior$lambda else NULL,
    prior_refit = if (!is.null(fit$prior$refit)) fit$prior$refit else NULL
  )
  if ("tauInf" %in% rules && !is.null(cv$hard_endpoint)) {
    hard <- sel_suni(cv$hard_endpoint, rules = "tauInf")
    coef[, "tauInf"] <- hard$coef[, 1L]
    info[info$rule == "tauInf", ] <- hard$info
    diag$hard_endpoint_separate <- TRUE
  }
  list(coef = coef, info = info, diag = diag)
}

## ------------------------------------------------------------ the panel
## Fits the methods (a subset of CORE_METHODS) and returns
##   coef  (p + 1) x K selections, colnames "<method>.<rule>"
##   info  one row per selection (penalties, grid positions, CV error, ...)
##   suni  per suni2D fit: diag of sel_suni (tau profile, guide, ...)
##   rec   recorder (seconds, warnings, errors per method)
fit_panel <- function(x, y, foldid, methods = CORE_METHODS, rec = new_recorder()) {
  p <- ncol(x)
  with_glmnet_control({
    sets <- list()
    lasso_cv <- NULL
    if (any(c("lasso", "adalasso_lasso") %in% methods)) {
      lasso_cv <- record(rec, "lasso", glmnet::cv.glmnet(x, y, foldid = foldid,
        lambda.min.ratio = GLMNET_LMR))
      if ("lasso" %in% methods && !is.null(lasso_cv)) sets$lasso <- sel_glmnet(lasso_cv)
    }
    if ("adalasso_uni" %in% methods) {
      sets$adalasso_uni <- record(rec, "adalasso_uni",
        ada_cv(x, y, foldid, first_uni(x, y), first_uni))
    }
    if ("adalasso_lasso" %in% methods) {
      sets$adalasso_lasso <- record(rec, "adalasso_lasso", {
        if (is.null(lasso_cv)) stop("the lasso first stage failed")
        ada_cv(x, y, foldid, as.numeric(coef(lasso_cv, s = "lambda.min"))[-1L],
          first_lasso)
      })
    }
    if ("uniLasso_loo" %in% methods) {
      sets$uniLasso_loo <- record(rec, "uniLasso_loo", sel_glmnet(
        uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = TRUE,
          lambda.min.ratio = GLMNET_LMR)))
    }
    if ("uniLasso" %in% methods) {
      sets$uniLasso <- record(rec, "uniLasso", sel_glmnet(
        uniLasso::cv.uniLasso(x, y, foldid = foldid, loo = FALSE,
          lambda.min.ratio = GLMNET_LMR)))
    }
    if ("asymLASSO" %in% methods) {
      sets$asymLASSO <- record(rec, "asymLASSO", asym_cv(x, y, foldid))
    }
    suni <- list()
    for (g in names(SUNI_GUIDES)) {
      m <- paste0("suni_", g)
      if (!m %in% methods) next
      s <- record(rec, m, sel_suni(fit_suni_cv(x, y, foldid, beta = SUNI_GUIDES[[g]])))
      if (!is.null(s)) {
        sets[[m]] <- s[c("coef", "info")]
        suni[[m]] <- s$diag
      }
    }
  })
  out <- assemble(sets, p)
  c(out, list(suni = suni, rec = rec))
}

## Fit one suni2D variant (prior studies); returns the selections or NULL
fit_suni_variant <- function(name, fun, rec, rules = SUNI_RULES) {
  s <- record(rec, name, sel_suni(fun(), rules))
  if (is.null(s)) return(NULL)
  s
}

## ------------------------------------------------------------ metrics
## coef: (p + 1) x K matrix (intercept in row 1). Returns a K x M matrix:
##   rpe           population excess prediction error
##                 (g0 - a0)^2 + (g - beta)' Sigma (g - beta), divided by
##                 sigma^2 (NA if Sigma is unknown); the expected squared
##                 error on a new noisy response, over sigma^2, is rpe + 1
##   rpe_test      the same from held-out rows and their true means
##   sse, rel_sse  ||g - beta||^2 and ||g - beta||^2 / ||beta||^2
##   intercept_sq  (g0 - a0)^2
##   support, tp, fp       selected predictors, selected signals, selected nulls
##   correct, omitted, reversed
##                 signals with the true sign, set to zero, with the wrong
##                 sign (they sum to s)
##   exact_signed  every signal with its true sign and every null zero
##   sign_acc      share of all p coordinates with sign(g) = sign(beta)
##   conflict_correct  conflict signals (wrong population marginal sign) with
##                 the true sign
## With a supplied sign vector pr (0 = no sign):
##   viol          signed predictors estimated with the opposite sign
##   ok_true, bad_follow, bad_true, nopr_true, fp_pr, fp_follow
##                 (sign_counts of sign_prior_robustness/robust_lib.R)
## With a favored set G (Study 4B):
##   fp_in_G, fp_out_G, fav_correct, fav_omitted, fav_reversed,
##   over_correct, over_omitted, over_reversed
eval_coef <- function(coef, truth, pr = NULL, G = NULL) {
  coef <- as.matrix(coef)
  B <- coef[-1L, , drop = FALSE]
  b0 <- coef[1L, ]
  beta <- truth$beta
  act <- beta != 0
  st <- sign(beta)
  D <- B - beta
  sg <- sign(B)
  cnt <- function(mask, target) {
    if (!any(mask)) return(rep(0, ncol(sg)))
    colSums(sg[mask, , drop = FALSE] == target[mask])
  }
  nz <- function(mask) {
    if (!any(mask)) return(rep(0, ncol(sg)))
    colSums(sg[mask, , drop = FALSE] != 0)
  }
  zero <- double(length(st))
  out <- list(
    rpe = if (!is.null(truth$quad)) {
      ((b0 - truth$a0)^2 + truth$quad(D)) / truth$sigma^2
    } else {
      rep(NA_real_, ncol(B))
    },
    rpe_test = if (!is.null(truth$test)) {
      pred <- sweep(truth$test$x %*% B, 2L, b0, "+")
      colMeans((pred - truth$test$mu)^2) / truth$sigma^2
    } else {
      rep(NA_real_, ncol(B))
    },
    sse = colSums(D^2),
    rel_sse = colSums(D^2) / sum(beta^2),
    intercept_sq = (b0 - truth$a0)^2,
    support = colSums(sg != 0),
    tp = nz(act),
    fp = nz(!act),
    correct = cnt(act, st),
    omitted = cnt(act, zero),
    reversed = cnt(act, -st)
  )
  out$exact_signed <- as.numeric(out$correct == sum(act) & out$fp == 0)
  out$sign_acc <- colMeans(sg == st)
  out$conflict_correct <- if (length(truth$conflict)) {
    cnt(seq_along(st) %in% truth$conflict, st)
  } else {
    rep(NA_real_, ncol(B))
  }
  if (!is.null(pr)) {
    hp <- pr != 0
    okp <- act & pr == st
    bad <- act & pr == -st
    nop <- act & pr == 0
    npr <- !act & hp
    out$viol <- cnt(hp, -pr)
    out$ok_true <- cnt(okp, st)
    out$bad_follow <- cnt(bad, pr)
    out$bad_true <- cnt(bad, st)
    out$nopr_true <- cnt(nop, st)
    out$fp_pr <- nz(npr)
    out$fp_follow <- cnt(npr, pr)
  }
  if (!is.null(G)) {
    inG <- seq_along(st) %in% G
    out$fp_in_G <- nz(!act & inG)
    out$fp_out_G <- nz(!act & !inG)
    out$fav_correct <- cnt(act & inG, st)
    out$fav_omitted <- cnt(act & inG, zero)
    out$fav_reversed <- cnt(act & inG, -st)
    out$over_correct <- cnt(act & !inG, st)
    out$over_omitted <- cnt(act & !inG, zero)
    out$over_reversed <- cnt(act & !inG, -st)
  }
  m <- do.call(cbind, out)
  rownames(m) <- colnames(coef)
  m
}

## Sign of every coefficient on the signals and on a set of tracked
## predictors, as a compact integer matrix (for sign transitions)
sign_matrix <- function(coef, idx) {
  s <- sign(as.matrix(coef)[1L + idx, , drop = FALSE])
  storage.mode(s) <- "integer"
  rownames(s) <- idx
  s
}

## Store coefficients compactly
sparse_coef <- function(coef) Matrix::Matrix(as.matrix(coef), sparse = TRUE)

## suni2D fit diagnostics against the truth: the guide vector itself is
## replaced by the number of signals whose guide sign is wrong
suni_diag_summary <- function(dg, truth) {
  act <- truth$beta != 0
  g <- dg$guide
  dg$guide <- NULL
  dg$guide_wrong_active <- sum(sign(g[act]) != sign(truth$beta[act]))
  dg$guide_wrong_conflict <- if (length(truth$conflict)) {
    sum(sign(g[truth$conflict]) != sign(truth$beta[truth$conflict]))
  } else {
    NA_real_
  }
  dg
}

## The saved form of a panel (or of any set of selections with info):
## metrics (K x M), info, sparse coefficients, suni2D diagnostics, timings,
## warnings and errors
panel_result <- function(panel, truth, pr = NULL, G = NULL) {
  list(
    metrics = eval_coef(panel$coef, truth, pr, G),
    info = panel$info,
    coef = sparse_coef(panel$coef),
    suni = lapply(panel$suni, suni_diag_summary, truth = truth),
    seconds = panel$rec$seconds,
    warnings = panel$rec$warnings,
    errors = panel$rec$errors
  )
}

## Truth summary saved with every replicate
truth_summary <- function(truth) {
  list(beta = Matrix::Matrix(truth$beta, sparse = TRUE), a0 = truth$a0,
    sigma = truth$sigma, conflict = truth$conflict, kind = truth$kind)
}

versions <- function() {
  c(R = paste(R.version$major, R.version$minor, sep = "."),
    sulnet = as.character(utils::packageVersion("sulnet")),
    sulnet_commit = SULNET_COMMIT,
    glmnet = as.character(utils::packageVersion("glmnet")),
    uniLasso = as.character(utils::packageVersion("uniLasso")),
    Matrix = as.character(utils::packageVersion("Matrix")))
}
