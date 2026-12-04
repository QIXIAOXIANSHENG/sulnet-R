## Baseline panel for the semi-synthetic simulation on the 22 sign-prior
## datasets (inst/sign_prior_data/simulation): 132 designs x replicates 1-100.
##
## One task = one replicate, regenerated exactly as sim_rep() does (training
## half, simulated response, folds, standardized response). Unlike the
## original run, which saved only test scores, every fit here also returns
## its coefficient vector (so the coefficient error can be computed) and the
## CV loss of its selected model, and every method is returned at both the
## CV minimum and the 1-SE choice:
##   baselines  lasso, adalasso_uni, adalasso_lasso, uniLasso (panel_lib.R)
##   suni2D     plain (suni2D_zeta_tau), theory signs with marginal weights
##              (suni2D_sign), theory signs with max weights (suni2D_sign_max)
##              and with tau on the signed predictors only (suni2D_sign_sp),
##              true signs with marginal / max weights (suni2D_true,
##              suni2D_true_max; simulation oracles)
## The suni2D fits are built exactly as fit_sign_method() / fit_sign_sp()
## build them; summarize_panel.R checks the test scores against the original
## archive.
SD <- file.path(ROOT, "sign_data")
for (f in c("inst/simulation/compare_linear.R", "inst/true_data_argon/real_data_lib.R",
  "inst/sign_prior_data/sign_data_lib.R", "inst/sign_prior_data/simulation/sim_lib.R")) {
  source(file.path(SD, f))
}
DESIGNS <- readRDS(file.path(SD, "results", "sim_designs.rds"))
SUNI_SIM <- c("suni2D_zeta_tau", "suni2D_sign", "suni2D_sign_max", "suni2D_sign_sp",
  "suni2D_true", "suni2D_true_max")

study_tasks <- function() {
  tk <- expand.grid(rep = 1:100, id = names(DESIGNS), stringsAsFactors = FALSE)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  idx <- read.csv(file.path(SD, "results", "sim_designs.csv"), stringsAsFactors = FALSE)
  np <- setNames(idx$n * idx$p, idx$id)
  tk$cost <- np[tk$id] * ifelse(grepl("^(GrowthData|HMDA|pension401k|equity)", tk$id), 50, 1)
  tk
}

.dat_cache <- new.env()
get_dat <- function(family, dataset) {
  key <- paste(family, dataset)
  if (is.null(.dat_cache[[key]])) {
    assign(key, readRDS(file.path(SD, "prepared_sign", family, paste0(dataset, ".rds"))),
      envir = .dat_cache)
  }
  .dat_cache[[key]]
}

## cv.suni2D object of one suni2D method (mirrors fit_sign_method / fit_sign_sp)
suni_cvfit <- function(method, family, x, y, foldid, prior) {
  common <- list(family = family, standardize = FALSE)
  beta_full <- NULL
  pf <- NULL
  if (method %in% c("suni2D_sign", "suni2D_true")) {
    pf <- sign_prior_fun(prior, family)
    common$prior.anchor <- "median"
    beta_full <- pf(x, y)
  } else if (method %in% c("suni2D_sign_max", "suni2D_true_max")) {
    common$prior.anchor <- "max"
    beta_full <- prior
  } else if (method == "suni2D_sign_sp") {
    if (!any(prior != 0)) stop("no nonzero prior")
    common$prior.anchor <- "max"
    common$sign.penalty <- "prior"
    beta_full <- prior
  } else {
    stopifnot(method == "suni2D_zeta_tau")
  }
  tau <- NULL
  if (family == "gaussian") {
    common$lambda.factor <- SUNI_LMR
  } else {
    f3 <- do.call(sulnet::suni2D, c(list(x = x, y = y, beta = beta_full, nzeta = 3, ntau = 3),
      common))
    tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
  }
  if (!is.null(pf)) {
    do.call(cv_suni2D_foldprior, c(list(x = x, y = y, foldid = foldid, prior_fun = pf,
      tau = tau), common))
  } else {
    do.call(sulnet::cv.suni2D, c(list(x = x, y = y, foldid = foldid, beta = beta_full,
      method = "zeta_tau", tau = tau), common))
  }
}

## CV loss of a selection of a cv.suni2D object
suni_cell_cvm <- function(cvfit, sel) {
  k <- match(sel$zeta, cvfit$zeta)
  a <- if (!is.null(sel$position)) ncol(as.matrix(cvfit$tau)) - sel$position else
    match(sel$tau, cvfit$tau)
  cvfit$cvm[a, k]
}

study_run <- function(tk) {
  des <- DESIGNS[[tk$id]]
  dat <- get_dat(des$family, des$dataset)
  fam <- dat$family
  ## --- the data of sim_rep(des, dat, rep)
  x <- dat$x
  N <- nrow(x)
  p <- ncol(x)
  set.seed(des$seed + tk$rep)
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
  ## --- scores of one selection: pred = linear predictor on xte (standardized
  ## response scale for gaussian), coef = (intercept, slopes on kept columns)
  score <- function(pred, coef) {
    b <- double(p)
    b[keep] <- coef[-1L]
    bo <- b * sc                     # original response units
    s <- sign(b)
    if (fam == "gaussian") {
      err <- mean((ctr + sc * pred - eta[test])^2) / des$sigma^2
      err2 <- NA_real_
      sse_std <- sum(((bo - des$beta) * des$sdx)^2) / des$sigma^2
    } else {
      q <- pmin(pmax(plogis(pred), 1e-12), 1 - 1e-12)
      pt <- pmin(pmax(pr[test], 1e-12), 1 - 1e-12)
      err <- 2 * mean(pt * log(pt / q) + (1 - pt) * log((1 - pt) / (1 - q)))
      err2 <- mean(pt * (pred < 0) + (1 - pt) * (pred > 0) + 0.5 * (pred == 0)) -
        mean(pmin(pt, 1 - pt))
      sse_std <- sum(((bo - des$beta) * des$sdx)^2)
    }
    wrong <- st != 0 & s == -st
    data.frame(err = err, err2 = err2, sse = sum((bo - des$beta)^2), sse_std = sse_std,
      wrong = sum(wrong), wrong_w = if (sum(w) > 0) sum(w[wrong]) / sum(w) else 0,
      zero_sig = sum(st != 0 & s == 0), correct = sum(st != 0 & s == st),
      fp = sum(st == 0 & s != 0), df = sum(s != 0), viol = sum(prior != 0 & s == -prior),
      mis_follow = sum(mis & s == prior), mis_true = sum(mis & s == st))
  }
  rows <- list()
  add <- function(method, rule, cvm, own_min, own_se, sc_df, seconds = NA_real_) {
    rows[[length(rows) + 1L]] <<- data.frame(method = method, rule = rule, cvm = cvm,
      own_min = own_min, own_se = own_se, sc_df, seconds = seconds, error = NA_character_)
  }
  ## --- baselines
  pan <- panel_all(xtr, ys, foldid, fam)
  cuts <- panel_cutoffs(pan)
  for (m in names(pan)) {
    f <- pan[[m]]
    if (!is.list(f)) {
      rows[[length(rows) + 1L]] <- data.frame(method = m, rule = c("min", "1se"), cvm = NA,
        own_min = NA, own_se = NA, score(rep(0, nrow(xte)), double(sum(keep) + 1L))[rep(1, 2), ] * NA,
        seconds = NA, error = f)
      next
    }
    sel <- panel_selections(f)
    for (rule in names(sel)) {
      cf <- sel[[rule]]$coef
      add(m, rule, sel[[rule]]$cvm, f$cvm[f$imin], f$cvsd[f$imin],
        score(drop(cf[1L] + xte %*% cf[-1L]), cf), if (rule == "min") f$seconds else NA)
    }
  }
  ## --- suni2D
  methods <- SUNI_SIM
  if (!any(prior[keep] != 0)) methods <- setdiff(methods, "suni2D_sign_sp")
  type <- "link"   # the fitted mean for gaussian, the log-odds for binomial
  for (m in methods) {
    pm <- if (m %in% c("suni2D_true", "suni2D_true_max")) st[keep] else prior[keep]
    t0 <- proc.time()[["elapsed"]]
    cvfit <- tryCatch(suppressWarnings(suni_cvfit(m, fam, xtr, ys, foldid, pm)),
      error = function(e) conditionMessage(e))
    sec <- proc.time()[["elapsed"]] - t0
    if (is.character(cvfit)) {
      rows[[length(rows) + 1L]] <- data.frame(method = m, rule = c("min", "1se"), cvm = NA,
        own_min = NA, own_se = NA, score(rep(0, nrow(xte)), double(sum(keep) + 1L))[rep(1, 2), ] * NA,
        seconds = sec, error = cvfit)
      next
    }
    kmin <- match(cvfit$cv.min$zeta, cvfit$zeta)
    amin <- if (!is.null(cvfit$cv.min$position)) ncol(as.matrix(cvfit$tau)) - cvfit$cv.min$position else
      match(cvfit$cv.min$tau, cvfit$tau)
    own_min <- cvfit$cvm[amin, kmin]
    own_se <- cvfit$cvsd[amin, kmin]
    for (rule in c("min", "1se")) {
      s <- if (rule == "min") "cv.min" else "cv.1se"
      cf <- as.numeric(coef(cvfit, s = s)[[1]])
      pred <- as.numeric(predict(cvfit, xte, s = s, type = type)[[1]])
      add(m, rule, suni_cell_cvm(cvfit, cvfit[[s]]), own_min, own_se, score(pred, cf),
        if (rule == "min") sec else NA)
    }
  }
  df <- do.call(rbind, rows)
  df <- cbind(df, membership(df$cvm, cuts))
  list(id = tk$id, rep = tk$rep, rows = df,
    cuts = data.frame(baseline = names(cuts$min), min = unname(cuts$min), se = unname(cuts$se)),
    global_min_ok = TRUE)
}
