## Study 4 of the sign-prior report: the 22 sign-prior datasets with their
## observed outcomes (inst/sign_prior_data), splits PRIOR_REPS (1-30 by
## default) of the 100 archived half-sample splits. Each split is prepared
## exactly as eval_sign_split() and sign_baseline_panel/task_observed.R do
## (constant training columns dropped, gaussian response standardized by the
## training mean and SD, the split's 10 folds), so the fits pair with the
## archived panel rows (observed_rows.csv.gz) and raw.csv. Grids as in the
## study: gaussian rectangular tau grid with lambda.factor SUNI_LMR; binomial
## tau = zeta_max * TAU_REL.
SD <- file.path(ROOT, "sign_data")
for (f in c("inst/simulation/compare_linear.R", "inst/true_data_argon/real_data_lib.R",
  "inst/sign_prior_data/sign_data_lib.R")) {
  source(file.path(SD, f))
}
DATA_DIR <- file.path(SD, "prepared_sign")
INDEX <- read.csv(file.path(DATA_DIR, "datasets.csv"), stringsAsFactors = FALSE)
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "1:30")))

study_tasks <- function() {
  tk <- do.call(rbind, lapply(seq_len(nrow(INDEX)), function(i) {
    data.frame(family = INDEX$family[i], id = INDEX$id[i], rep = REPS,
      cost = INDEX$ntrain[i] * INDEX$p[i] * if (INDEX$family[i] == "binomial") 20 else 1,
      stringsAsFactors = FALSE)
  }))
  tk$name <- sprintf("%s_s%03d", tk$id, tk$rep)
  tk
}

study_run <- function(tk) {
  dat <- load_prepared(DATA_DIR, tk$family, tk$id)
  fam <- dat$family
  sp <- dat$splits[[tk$rep]]
  train <- sp$train
  xtrain <- dat$x[train, , drop = FALSE]
  keep <- apply(xtrain, 2, function(v) any(v != v[1]))
  xtrain <- xtrain[, keep, drop = FALSE]
  xval <- dat$x[-train, keep, drop = FALSE]
  yval <- dat$y[-train]
  prior <- unname(dat$prior[keep])
  if (fam == "gaussian") {
    center <- mean(dat$y[train])
    scale <- sd(dat$y[train])
  } else {
    center <- 0
    scale <- 1
  }
  ytrain <- (dat$y[train] - center) / scale
  foldid <- sp$foldid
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
        f3 <- suppressWarnings(do.call(sulnet::suni2D, c(list(x = xtrain, y = ytrain, nzeta = 3,
          ntau = 3), common, variant_args(v, foldid, prior))))
        tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
      }
      fit_variant(v, xtrain, ytrain, foldid, common, tau, prior)
    }, error = function(e) conditionMessage(e))
    sec <- proc.time()[["elapsed"]] - t0
    if (is.character(cv)) {
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = c("min", "1se"),
        seconds = sec, error = cv)
      next
    }
    pi <- prior_info(cv)
    for (rule in c("min", "1se")) {
      sel <- cv[[if (rule == "min") "cv.min" else "cv.1se"]]
      cf <- cell_coef(cv, sel)
      link <- drop(cf[1L] + xval %*% cf[-1L])
      g <- cf[-1L]
      nz <- g != 0 & prior != 0
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = rule, cvm = cell_cvm(cv, sel),
        mse = if (fam == "gaussian") mean((center + scale * link - yval)^2) else NA_real_,
        misclass = if (fam == "binomial") mean(abs(yval - (1 + sign(link)) / 2)) else NA_real_,
        deviance = if (fam == "binomial") mean(-2 * (yval * link + plogis(-link, log.p = TRUE))) else NA_real_,
        support = sum(g != 0), signed_nonzero = sum(nz), violations = sum(nz & sign(g) == -prior),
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
  list(id = tk$id, rep = tk$rep, family = fam, rows = df, priors = priors, warnings = warns,
    keep = keep)
}
