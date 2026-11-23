## Reproducible oracle existence study. Run from the package root.
## Rscript inst/simulation/linear_rashomon_setting/rashomon.R screen
## Rscript inst/simulation/linear_rashomon_setting/rashomon.R refine
## Rscript inst/simulation/linear_rashomon_setting/rashomon.R confirm 1 100
## Optional disjoint ranges support independent R processes (no shared writes).
source("inst/simulation/linear_rashomon_setting/bootstrap.R")
OUT <- file.path(study_dir, "results")
dir.create(OUT, showWarnings = FALSE)
EPS <- 1e-12
MAXIT <- 10000000L
METHODS <- c("adalasso_uni", "unilasso", "unilasso_no_loo")
glmnet::glmnet.control(fdev = 0, devmax = 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

draw_data <- function(seed, b2, n = 100L, p = 20L, sigma = .5) {
  set.seed(seed)
  stopifnot(n %% 10L == 0L)
  x <- matrix(rnorm(n * p), n, p)
  x[, 2L] <- x[, 1L] + x[, 2L]
  colnames(x) <- paste0("X", seq_len(ncol(x)))
  truth <- c(1, b2, rep(0, p - 2L))
  y <- drop(x %*% truth) + rnorm(n, sd = sigma)
  fold_seed <- seed + 10000000L
  set.seed(fold_seed)
  foldid <- sample(rep(1:10, each = n / 10L))
  list(x = x, y = y, truth = truth, foldid = foldid,
       seed = seed, fold_seed = fold_seed, b2 = b2, n = n, p = p, sigma = sigma)
}
slopes <- function(x, y) drop(cov(x, y)) / apply(x, 2L, var)
logseq <- function(a, b, n) exp(seq(log(a), log(b), length.out = n))
cvstats <- function(loss) {
  m <- colMeans(loss)
  list(mean = m, se = sqrt(colSums(sweep(loss, 2L, m)^2) / 90))
}
metrics <- function(coef, truth) {
  if (is.null(dim(coef))) coef <- matrix(coef, ncol = 1L)
  selected <- abs(coef) > rep(1e-8 * pmax(1, apply(abs(coef), 2L, max)), each = length(truth))
  active <- truth != 0
  tp <- colSums(selected[active, , drop = FALSE])
  sc <- colSums((selected & sign(coef) == sign(truth))[active, , drop = FALSE])
  fp <- colSums(selected[!active, , drop = FALSE])
  fn <- sum(active) - tp
  ws <- tp - sc
  data.frame(TP = tp, FN = fn, FP = fp, SC = sc, WS = ws,
             TPR = tp / sum(active), H = fn + ws + fp,
             exact = fn + ws + fp == 0)
}

baseline_path <- function(x, y, method, lambda = NULL) {
  if (method == "adalasso_uni") {
    w <- abs(slopes(x, y))
    xx <- sweep(x, 2L, w, "*")
    if (is.null(lambda)) {
      xc <- scale(xx, scale = FALSE)
      top <- max(abs(drop(crossprod(xc, y - mean(y))) / nrow(x))) * (1 + 1e-9)
      lambda <- logseq(top, top * 1e-6, 201L)
    }
    fit <- glmnet::glmnet(xx, y, lambda = lambda, standardize = FALSE,
                          thresh = EPS, maxit = MAXIT)
    coefficient <- rbind(fit$a0, sweep(as.matrix(fit$beta), 1L, w, "*"))
  } else {
    loo <- method == "unilasso"
    info <- uniLasso::uniInfo(x, y, family = "gaussian", loo = loo)
    if (is.null(lambda)) {
      ff <- if (loo) info$F else sweep(sweep(x, 2L, info$beta, "*"), 2L, info$beta0, "+")
      top <- max(abs(drop(crossprod(scale(ff, scale = FALSE), y - mean(y))) / nrow(x))) * (1 + 1e-9)
      lambda <- logseq(top, top * 1e-6, 201L)
    }
    fit <- uniLasso::uniLasso(x, y, loo = loo, info = info, lambda = lambda,
                             standardize = FALSE, thresh = EPS, maxit = MAXIT)
    coefficient <- rbind(fit$a0, as.matrix(fit$beta))
  }
  if (fit$jerr != 0L || ncol(coefficient) != length(lambda)) stop("Incomplete baseline path")
  list(coef = coefficient, lambda = lambda)
}
baseline_cv <- function(d, method) {
  full <- baseline_path(d$x, d$y, method)
  loss <- matrix(NA_real_, 10L, length(full$lambda))
  for (k in 1:10) {
    tr <- d$foldid != k
    f <- baseline_path(d$x[tr, ], d$y[tr], method, full$lambda)
    pred <- cbind(1, d$x[!tr, ]) %*% f$coef
    loss[k, ] <- colMeans((d$y[!tr] - pred)^2)
  }
  cv <- cvstats(loss)
  i <- which.min(cv$mean)
  met <- metrics(full$coef[-1L, i], d$truth)
  list(table = cbind(method = method, lambda = full$lambda[i], CV = cv$mean[i],
                    SE = cv$se[i], met), coef = full$coef[, i],
       loss = loss[, i], grid = data.frame(lambda = full$lambda, CV = cv$mean, SE = cv$se),
       min_at_boundary = i %in% c(1L, length(full$lambda)))
}

suni_fit <- function(x, y, prior, zeta, tau, eps = EPS) {
  fit <- sulnet::suni2D(x, y, beta = prior, method = "zeta_tau",
                       zeta = zeta, tau = tau, standardize = FALSE,
                       eps = eps, maxit = MAXIT)
  if (fit$jerr != 0L || anyNA(fit$gamma0)) stop("Incomplete suni2D grid")
  list(coef = rbind(as.vector(fit$gamma0), do.call(cbind, lapply(fit$gamma, as.matrix))),
       beta = fit$beta, zeta = fit$zeta, tau = fit$tau, npass = fit$npass)
}
grid_scale <- function(d, prior) {
  ## Read the weights from the actual implementation, then use its KKT scale.
  probe <- suni_fit(d$x, d$y, prior, zeta = c(1, 0.1, 0.01), tau = 0)
  xc <- scale(d$x, scale = FALSE)
  ff <- sweep(xc, 2L, probe$beta, "*")
  yc <- d$y - mean(d$y)
  top <- max(abs(drop(crossprod(ff, yc)) / nrow(ff))) * (1 + 1e-9)
  ## For the nonnegative lasso RSS <= null RSS; Cauchy-Schwarz therefore
  ## bounds every residual correlation by sd_n(F_j)*sd_n(y).
  ## This upper bound guarantees saturation of tau for every zeta >= 0.
  bound <- max(sqrt(colMeans(ff^2))) * sqrt(mean(yc^2)) * (1 + 1e-6)
  c(zmax = top, tmax = bound)
}
make_grid <- function(scale, rule) {
  list(zeta = sort(unique(scale["zmax"] * rule$zrel), decreasing = TRUE),
       tau = sort(unique(scale["tmax"] * rule$trel), decreasing = TRUE))
}
suni_cv <- function(d, grid, prior = sign(d$truth), eps = EPS) {
  full <- suni_fit(d$x, d$y, prior, grid$zeta, grid$tau, eps)
  loss <- matrix(NA_real_, 10L, ncol(full$coef))
  for (k in 1:10) {
    tr <- d$foldid != k
    f <- suni_fit(d$x[tr, ], d$y[tr], prior, grid$zeta, grid$tau, eps)
    pred <- cbind(1, d$x[!tr, ]) %*% f$coef
    loss[k, ] <- colMeans((d$y[!tr] - pred)^2)
  }
  cv <- cvstats(loss)
  tab <- cbind(expand.grid(zeta = full$zeta, tau = full$tau), CV = cv$mean,
               SE = cv$se, metrics(full$coef[-1L, ], d$truth))
  list(table = tab, coef = full$coef, loss = loss, beta = full$beta,
       grid = grid, npass = full$npass)
}
compare_one <- function(base, su, truth) {
  b <- base$table
  t <- su$table
  fail <- b$WS >= 1L || b$FN >= ceiling(0.25 * sum(truth != 0))
  pred <- t$CV <= b$CV + b$SE
  pareto <- (t$SC > b$SC & t$TP >= b$TP) | (t$TP > b$TP & t$SC >= b$SC)
  qualify <- fail & pred & pareto & (t$FP <= b$FP | t$H < b$H)
  ids <- which(qualify)
  ## Prefer no FP increase, then minimum H, maximum SC and TP, lowest CV;
  ## at numerical ties prefer tau closest to the geometric center.
  rank_ids <- function(ids) ids[order(t$FP[ids] > b$FP, t$H[ids], -t$SC[ids],
                                    -t$TP[ids], signif(t$CV[ids], 8),
                                    abs(log10(pmax(t$tau[ids] / max(t$tau), 1e-10)) + 2.5))]
  best <- if (length(ids)) rank_ids(ids)[1L] else NA_integer_
  chosen <- NULL
  repairs <- c(wrong_to_correct = 0L, missed_to_correct = 0L)
  if (!is.na(best)) {
    diff <- su$loss[, best] - base$loss
    chosen <- cbind(t[best, ], difference = mean(diff), difference_SE = sd(diff) / sqrt(10))
    a <- base$coef[-1L]; c <- su$coef[-1L, best]
    a[abs(a) <= 1e-8 * max(1, abs(a))] <- 0
    c[abs(c) <= 1e-8 * max(1, abs(c))] <- 0
    correct <- truth != 0 & sign(c) == sign(truth)
    repairs <- c(wrong_to_correct = sum(correct & a != 0 & sign(a) != sign(truth)),
                 missed_to_correct = sum(correct & a == 0))
  }
  list(event = length(ids) > 0, fail = fail, strongest = any(qualify & t$FP <= b$FP),
       both_strict = any(qualify & t$SC > b$SC & t$TP > b$TP),
       qualifies = ids, best = best, chosen = chosen, repairs = repairs,
       coef = if (!is.na(best)) su$coef[, best] else NULL,
       fold_difference = if (!is.na(best)) su$loss[, best] - base$loss else NULL)
}
initial_rule <- list(zrel = logseq(1, 1e-5, 25L), trel = c(logseq(1, 1e-5, 25L), 0))
run_rep <- function(seed, b2, rule, file, keep_full = FALSE, n = 100L, p = 20L, sigma = .5) {
  if (file.exists(file)) return(invisible(readRDS(file)))
  warnings <- character()
  start <- proc.time()[3L]
  ans <- withCallingHandlers({
    d <- draw_data(seed, b2, n, p, sigma)
    baselines <- setNames(lapply(METHODS, function(m) baseline_cv(d, m)), METHODS)
    scale <- grid_scale(d, sign(d$truth))
    grid <- make_grid(scale, rule)
    su <- suni_cv(d, grid)
    comparisons <- lapply(baselines, compare_one, su = su, truth = d$truth)
    list(seed = seed, fold_seed = d$fold_seed, b2 = b2, n = n, p = p, sigma = sigma, foldid = d$foldid,
         truth = d$truth, marginal = slopes(d$x, d$y), baselines = baselines,
         comparisons = comparisons, scale = scale, rule = rule, suni = if (keep_full) su else su[c("table", "beta", "grid", "npass")])
  }, warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
  ans$warnings <- warnings
  ans$seconds <- proc.time()[3L] - start
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(ans, file)
  cat(basename(file), "seconds", round(ans$seconds, 2), "events",
      paste(vapply(ans$comparisons, function(v) as.integer(v$event), 1L), collapse = ","), "\n")
  flush.console()
  invisible(ans)
}
wilson <- function(k, n) {
  z <- qnorm(.975); p <- k/n
  center <- (p + z^2/(2*n))/(1 + z^2/n)
  half <- z * sqrt(p*(1-p)/n + z^2/(4*n^2))/(1 + z^2/n)
  c(low = center - half, high = center + half)
}
summarize_dir <- function(dir) {
  files <- list.files(dir, pattern = "[.]rds$", full.names = TRUE)
  z <- lapply(files, readRDS)
  tab <- do.call(rbind, lapply(METHODS, function(m) {
    event <- vapply(z, function(r) r$comparisons[[m]]$event, FALSE)
    k <- sum(event); n <- length(z)
    ci <- wilson(k, n)
    data.frame(method = m, n = n, failures = sum(vapply(z, function(r) r$comparisons[[m]]$fail, FALSE)),
               events = k, rate = k/n, low = ci[1], high = ci[2],
               strongest = sum(vapply(z, function(r) r$comparisons[[m]]$strongest, FALSE)),
               both_strict = sum(vapply(z, function(r) r$comparisons[[m]]$both_strict, FALSE)))
  }))
  write.csv(tab, file.path(dir, "summary.csv"), row.names = FALSE)
  print(tab, row.names = FALSE)
  invisible(tab)
}
main <- function() {
  args <- commandArgs(TRUE)
  mode <- if (length(args)) args[1L] else "screen"
  if (mode == "pilot") {
    run_rep(110001L, -.5, initial_rule, file.path(OUT, "pilot", "rep.rds"), TRUE)
  } else if (mode == "screen") {
    for (setting in c("start", "suppression")) {
      b2 <- if (setting == "start") -.5 else -.3
      seed0 <- if (setting == "start") 110000L else 120000L
      dir <- file.path(OUT, paste0("screen_", setting))
      for (i in 1:50) run_rep(seed0 + i, b2, initial_rule, file.path(dir, sprintf("rep_%03d.rds", i)), i == 1L)
      summarize_dir(dir)
    }
  } else if (mode == "refine") {
    source(file.path(study_dir, "refine.R"))
  } else if (mode == "screen_more") {
    settings <- data.frame(id = c("n300", "noise025", "n200_noise025"),
                           n = c(300L, 100L, 200L), sigma = c(.5, .25, .25),
                           seed0 = c(130000L, 140000L, 150000L))
    for (j in seq_len(nrow(settings))) {
      q <- settings[j, ]; dir <- file.path(OUT, paste0("screen_", q$id))
      for (i in 1:50) run_rep(q$seed0 + i, -.3, initial_rule,
                              file.path(dir, sprintf("rep_%03d.rds", i)), i == 1L,
                              n = q$n, sigma = q$sigma)
      summarize_dir(dir)
    }
  } else if (mode == "screen_final") {
    settings <- data.frame(id = c("n500_noise025", "n200_noise01"),
                           n = c(500L, 200L), sigma = c(.25, .1),
                           seed0 = c(160000L, 170000L))
    for (j in seq_len(nrow(settings))) {
      q <- settings[j, ]; dir <- file.path(OUT, paste0("screen_", q$id))
      for (i in 1:50) run_rep(q$seed0 + i, -.3, initial_rule,
                              file.path(dir, sprintf("rep_%03d.rds", i)), i == 1L,
                              n = q$n, sigma = q$sigma)
      summarize_dir(dir)
    }
  } else if (mode == "confirm") {
    freeze <- readRDS(file.path(OUT, "frozen_design.rds"))
    lo <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
    hi <- if (length(args) >= 3L) as.integer(args[3L]) else 100L
    dir <- file.path(OUT, "confirmation")
    for (i in lo:hi) run_rep(910000L + i, freeze$b2, freeze$rule,
                            file.path(dir, sprintf("rep_%03d.rds", i)), i == 1L,
                            n = freeze$n, p = freeze$p, sigma = freeze$sigma)
  } else if (mode == "summarize") {
    summarize_dir(file.path(OUT, "confirmation"))
  } else stop("Unknown mode")
}
if (sys.nframe() == 0L) main()
