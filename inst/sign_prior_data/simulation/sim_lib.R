## Semi-synthetic simulation on the sign-prior datasets: the real predictor
## matrix of each dataset, a known coefficient vector built from that
## dataset's real response, and a simulated response. Sourced after
## inst/simulation/compare_linear.R, inst/true_data_argon/real_data_lib.R and
## inst/sign_prior_data/sign_data_lib.R.
##
## One replicate: a random half of the real rows is the training set, the
## response is simulated on it (gaussian: mu + sigma * N(0, 1); binomial:
## Bernoulli(plogis(eta))), every method is fitted with 10 shared CV folds,
## and its predictions on the other half are scored against the true mean,
## so the test error has no noise:
##   gaussian  RPE = mean((yhat - mu)^2) / sigma^2 over the test rows
##   binomial  excess deviance 2 * mean(KL(p, q)) and excess expected
##             misclassification over the Bayes rule
## The signs of every fitted coefficient are compared with the truth (and the
## theory prior of the dataset).

SIM_METHODS <- list(
  gaussian = c("lasso", "adalasso_uni", "adalasso_uni_1se", "adalasso_lasso", "uniLasso",
    "suni2D_zeta_tau", "suni2D_zeta_tau_std", "suni2D_sign", "suni2D_sign_max",
    "suni2D_true", "suni2D_true_max"),
  binomial = c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso",
    "suni2D_zeta_tau", "suni2D_zeta_tau_std", "suni2D_sign", "suni2D_sign_max",
    "suni2D_true", "suni2D_true_max")
)

## lasso (cv.glmnet as in the real-data rerun, also at lambda.1se), the oracle
## sign-prior fits (suni2D_true*: the sign-prior fits with prior = the true
## signs), and every other method through fit_sign_method().
sim_fit <- function(method, family, x, y, newx, foldid, prior, strue) {
  if (method == "lasso") {
    if (family == "gaussian") {
      ctrl <- glmnet::glmnet.control()
      glmnet::glmnet.control(fdev = 0, devmax = 1)
      on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
      cv <- glmnet::cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR)
    } else {
      cv <- glmnet::cv.glmnet(x, y, family = "binomial", foldid = foldid)
    }
    type <- if (family == "binomial") "link" else "response"
    at <- function(s) list(coef = as.numeric(coef(cv, s = s))[-1],
      pred = as.numeric(predict(cv, newx, s = s, type = type)))
    m <- at("lambda.min")
    o <- at("lambda.1se")
    return(list(coef = m$coef, pred = m$pred, coef_1se = o$coef, pred_1se = o$pred))
  }
  if (method == "suni2D_true") {
    return(fit_sign_method("suni2D_sign", family, x, y, newx, foldid, strue))
  }
  if (method == "suni2D_true_max") {
    return(fit_sign_method("suni2D_sign_max", family, x, y, newx, foldid, strue))
  }
  if (method == "suni2D_sign_sp") return(fit_sign_sp(family, x, y, newx, foldid, prior))
  if (method == "suni2D_true_sp") return(fit_sign_sp(family, x, y, newx, foldid, strue))
  fit_sign_method(method, family, x, y, newx, foldid, prior)
}

## Supplementary variants (run later on the same simulated data): the
## suni2D_sign_max fit with sign.penalty = "prior", so tau penalizes only the
## coefficients that have a supplied sign; the predictors without one keep
## their univariate first-stage weight and only the L1 penalty zeta.
SIM_METHODS_SP <- c("suni2D_sign_sp", "suni2D_true_sp")
fit_sign_sp <- function(family, x, y, newx, foldid, prior) {
  if (!any(prior != 0)) stop("no nonzero prior")
  if (family == "gaussian") {
    ctrl <- glmnet::glmnet.control()
    glmnet::glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  }
  common <- list(family = family, standardize = FALSE, prior.anchor = "max",
    sign.penalty = "prior")
  tau <- NULL
  if (family == "gaussian") {
    common$lambda.factor <- SUNI_LMR
  } else {
    f3 <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = prior, nzeta = 3, ntau = 3),
      common))
    tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
  }
  cvfit <- do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, beta = prior,
    method = "zeta_tau", tau = tau), common))
  at <- function(s) {
    pred <- if (family == "binomial") {
      predict(cvfit, newx, s = s, type = "link")
    } else {
      predict(cvfit, newx, s = s)
    }
    list(coef = as.numeric(coef(cvfit, s = s)[[1]])[-1], pred = as.numeric(pred[[1]]))
  }
  m <- at("cv.min")
  o <- at("cv.1se")
  list(coef = m$coef, pred = m$pred, coef_1se = o$coef, pred_1se = o$pred)
}

SIM_METRICS <- c("err", "err2", "wrong", "wrong_w", "zero_sig", "correct", "fp", "df",
  "viol", "mis_follow", "mis_true")

## One replicate of design des on dataset dat. Returns a data frame with one
## row per model (zeta_tau and lasso fits give "<method>" and "<method>@1se").
sim_rep <- function(des, dat, rep, methods = SIM_METHODS[[dat$family]]) {
  fam <- dat$family
  x <- dat$x
  N <- nrow(x)
  p <- ncol(x)
  set.seed(des$seed + rep)
  ntr <- N %/% 2
  train <- sort(sample.int(N, ntr))
  test <- setdiff(seq_len(N), train)
  eta <- des$a + drop(x %*% des$beta)
  if (fam == "gaussian") {
    y <- eta[train] + des$sigma * rnorm(ntr)
    foldid <- sample(rep(seq_len(N_FOLDS_SIM), length.out = ntr))
  } else {
    pr <- plogis(eta)
    y <- rbinom(ntr, 1, pr[train])
    foldid <- integer(ntr)
    foldid[order(y, runif(ntr))] <- rep_len(seq_len(N_FOLDS_SIM), ntr)
  }
  xtr <- x[train, , drop = FALSE]
  keep <- apply(xtr, 2, function(v) any(v != v[1]))
  xtr <- xtr[, keep, drop = FALSE]
  xte <- x[test, keep, drop = FALSE]
  if (fam == "gaussian") {
    ctr <- mean(y)
    sc <- stats::sd(y)
  } else {
    ctr <- 0
    sc <- 1
  }
  ys <- (y - ctr) / sc
  prior <- unname(dat$prior)
  st <- sign(des$beta)
  w <- abs(des$beta) * des$sdx
  mis <- prior != 0 & st != 0 & prior != st
  score <- function(pred, coef_kept) {
    b <- double(p)
    b[keep] <- coef_kept
    s <- sign(b)
    if (fam == "gaussian") {
      err <- mean((ctr + sc * pred - eta[test])^2) / des$sigma^2
      err2 <- NA_real_
    } else {
      q <- pmin(pmax(plogis(pred), 1e-12), 1 - 1e-12)
      pt <- pmin(pmax(pr[test], 1e-12), 1 - 1e-12)
      err <- 2 * mean(pt * log(pt / q) + (1 - pt) * log((1 - pt) / (1 - q)))
      err2 <- mean(pt * (pred < 0) + (1 - pt) * (pred > 0) + 0.5 * (pred == 0)) -
        mean(pmin(pt, 1 - pt))
    }
    wrong <- st != 0 & s == -st
    c(err = err, err2 = err2, wrong = sum(wrong),
      wrong_w = if (sum(w) > 0) sum(w[wrong]) / sum(w) else 0,
      zero_sig = sum(st != 0 & s == 0), correct = sum(st != 0 & s == st),
      fp = sum(st == 0 & s != 0), df = sum(s != 0),
      viol = sum(prior != 0 & s == -prior),
      mis_follow = sum(mis & s == prior), mis_true = sum(mis & s == st))
  }
  ## with a dense truth every predictor has a true sign, and suni2D_true_sp
  ## is suni2D_true_max
  if (all(st[keep] != 0)) methods <- setdiff(methods, "suni2D_true_sp")
  out <- list()
  for (m in methods) {
    t0 <- proc.time()[["elapsed"]]
    fit <- tryCatch(suppressWarnings(sim_fit(m, fam, xtr, ys, xte, foldid,
      prior[keep], st[keep])), error = function(e) conditionMessage(e))
    sec <- proc.time()[["elapsed"]] - t0
    if (is.character(fit)) {
      out[[length(out) + 1L]] <- data.frame(model = m, t(setNames(rep(NA_real_,
        length(SIM_METRICS)), SIM_METRICS)), seconds = sec, error = fit)
      next
    }
    out[[length(out) + 1L]] <- data.frame(model = m, t(score(fit$pred, fit$coef)),
      seconds = sec, error = NA_character_)
    if (!is.null(fit$pred_1se)) {
      out[[length(out) + 1L]] <- data.frame(model = paste0(m, "@1se"),
        t(score(fit$pred_1se, fit$coef_1se)), seconds = NA_real_, error = NA_character_)
    }
  }
  res <- do.call(rbind, out)
  cbind(design = des$id, rep = rep, res, stringsAsFactors = FALSE)
}
N_FOLDS_SIM <- 10L
