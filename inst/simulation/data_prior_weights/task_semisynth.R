## Study 2 of the sign-prior report: real predictor rows of the 22
## sign-prior datasets with simulated outcomes
## (inst/sign_prior_data/simulation). Only the 66 realistic-noise designs,
## replicates PRIOR_REPS (1-30 by default). Each replicate is regenerated
## exactly as sim_rep() and sign_baseline_panel/task_semisynth22.R do
## (training half, simulated response, folds, standardized response), so
## the fits pair with the archived panel rows (semisynth22_rows.csv.gz).
## Grids as in the study: gaussian rectangular tau grid with lambda.factor
## SUNI_LMR; binomial tau = zeta_max * TAU_REL.
SD <- file.path(ROOT, "sign_data")
for (f in c("inst/simulation/compare_linear.R", "inst/true_data_argon/real_data_lib.R",
  "inst/sign_prior_data/sign_data_lib.R", "inst/sign_prior_data/simulation/sim_lib.R")) {
  source(file.path(SD, f))
}
DESIGNS <- readRDS(file.path(SD, "results", "sim_designs.rds"))
REAL_IDS <- grep("_real$", names(DESIGNS), value = TRUE)
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "1:30")))

study_tasks <- function() {
  tk <- expand.grid(rep = REPS, id = REAL_IDS, stringsAsFactors = FALSE)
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
  ## --- scores of one selection, as in task_semisynth22.R
  score <- function(pred, coef) {
    b <- double(p)
    b[keep] <- coef[-1L]
    bo <- b * sc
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
  common <- list(family = fam, standardize = FALSE)
  if (fam == "gaussian") common$lambda.factor <- SUNI_LMR
  rows <- list()
  priors <- list()
  warns <- list()
  for (v in SEMI_VARIANTS) {
    t0 <- proc.time()[["elapsed"]]
    cv <- tryCatch({
      tau <- NULL
      if (fam == "binomial") {
        ## the study's binomial tau grid, from zeta_max of the full-data fit
        ## with this variant's prior (the same first-stage folds)
        f3 <- suppressWarnings(do.call(sulnet::suni2D, c(list(x = xtr, y = ys, nzeta = 3, ntau = 3),
          common, variant_args(v, foldid, prior[keep]))))
        tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
      }
      fit_variant(v, xtr, ys, foldid, common, tau, prior[keep])
    }, error = function(e) conditionMessage(e))
    sec <- proc.time()[["elapsed"]] - t0
    if (is.character(cv)) {
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = c("min", "1se"),
        seconds = sec, error = cv)
      next
    }
    pi <- prior_info(cv)
    kmin <- cell_index(cv, cv$cv.min)
    own_min <- cv$cvm[kmin[["a"]], kmin[["k"]]]
    own_se <- cv$cvsd[kmin[["a"]], kmin[["k"]]]
    for (rule in c("min", "1se")) {
      sel <- cv[[if (rule == "min") "cv.min" else "cv.1se"]]
      cf <- cell_coef(cv, sel)
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = rule, cvm = cell_cvm(cv, sel),
        own_min = own_min, own_se = own_se, score(drop(cf[1L] + xte %*% cf[-1L]), cf),
        prior_nnz = pi[["prior_nnz"]], prior_lambda = pi[["prior_lambda"]], prior_kappa = pi[["prior_kappa"]],
        seconds = if (rule == "min") sec else NA_real_, error = NA_character_)
    }
    if (!is.null(cv$suni2D.fit$prior)) priors[[v]] <- cv$suni2D.fit$prior$coef
    if (length(cv$warnings)) warns[[v]] <- cv$warnings
  }
  cols <- unique(unlist(lapply(rows, names)))
  df <- do.call(rbind, lapply(rows, function(r) {
    for (m in setdiff(cols, names(r))) r[[m]] <- NA
    r[cols]
  }))
  list(id = tk$id, rep = tk$rep, rows = df, priors = priors, warnings = warns, keep = keep)
}
