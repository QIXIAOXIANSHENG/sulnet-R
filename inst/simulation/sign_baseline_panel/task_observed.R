## Baseline panel for the observed-outcome comparison on the 22 sign-prior
## datasets (inst/sign_prior_data): 100 random half-sample splits each.
##
## One task = one (dataset, split): the four baselines refitted on the split's
## training half with its 10 CV folds, exactly as eval_sign_split() prepares
## them (constant training columns dropped, gaussian response standardized by
## the training mean and SD), at the CV minimum and the 1-SE choice. Scores as
## in the original benchmark: held-out MSE (gaussian) or misclassification
## and deviance (binomial), support, signed predictors retained and prior
## violations; the coefficients are saved too. summarize_panel.R checks the
## CV-minimum scores against the original raw.csv.
SD <- file.path(ROOT, "sign_data")
for (f in c("inst/simulation/compare_linear.R", "inst/true_data_argon/real_data_lib.R",
  "inst/sign_prior_data/sign_data_lib.R")) {
  source(file.path(SD, f))
}
DATA_DIR <- file.path(SD, "prepared_sign")
INDEX <- read.csv(file.path(DATA_DIR, "datasets.csv"), stringsAsFactors = FALSE)

study_tasks <- function() {
  tk <- do.call(rbind, lapply(seq_len(nrow(INDEX)), function(i) {
    data.frame(family = INDEX$family[i], id = INDEX$id[i], b = 1:100,
      cost = INDEX$ntrain[i] * INDEX$p[i] * if (INDEX$family[i] == "binomial") 20 else 1,
      stringsAsFactors = FALSE)
  }))
  tk$name <- sprintf("%s_s%03d", tk$id, tk$b)
  tk
}

study_run <- function(tk) {
  dat <- load_prepared(DATA_DIR, tk$family, tk$id)
  family <- dat$family
  sp <- dat$splits[[tk$b]]
  train <- sp$train
  xtrain <- dat$x[train, , drop = FALSE]
  keep <- apply(xtrain, 2, function(v) any(v != v[1]))
  xtrain <- xtrain[, keep, drop = FALSE]
  xval <- dat$x[-train, keep, drop = FALSE]
  yval <- dat$y[-train]
  prior <- unname(dat$prior[keep])
  if (family == "gaussian") {
    center <- mean(dat$y[train])
    scale <- sd(dat$y[train])
  } else {
    center <- 0
    scale <- 1
  }
  ytrain <- (dat$y[train] - center) / scale
  set.seed(tk$b)
  pan <- panel_all(xtrain, ytrain, sp$foldid, family)
  cuts <- panel_cutoffs(pan)
  rows <- list()
  coefs <- list()
  for (m in names(pan)) {
    f <- pan[[m]]
    if (!is.list(f)) {
      rows[[length(rows) + 1L]] <- data.frame(method = m, rule = c("min", "1se"), cvm = NA,
        mse = NA, misclass = NA, deviance = NA, support = NA, signed_nonzero = NA,
        violations = NA, error = f)
      next
    }
    sel <- panel_selections(f)
    for (rule in names(sel)) {
      cf <- sel[[rule]]$coef
      link <- drop(cf[1L] + xval %*% cf[-1L])
      g <- cf[-1L]
      nz <- g != 0 & prior != 0
      rows[[length(rows) + 1L]] <- data.frame(method = m, rule = rule, cvm = sel[[rule]]$cvm,
        mse = if (family == "gaussian") mean((center + scale * link - yval)^2) else NA_real_,
        misclass = if (family == "binomial") mean(abs(yval - (1 + sign(link)) / 2)) else NA_real_,
        deviance = if (family == "binomial") mean(-2 * (yval * link + plogis(-link, log.p = TRUE))) else NA_real_,
        support = sum(g != 0), signed_nonzero = sum(nz), violations = sum(nz & sign(g) == -prior),
        error = NA_character_)
      coefs[[paste(m, rule)]] <- g
    }
  }
  df <- do.call(rbind, rows)
  df <- cbind(df, membership(df$cvm, cuts))
  list(family = tk$family, id = tk$id, split = tk$b, rows = df, kept = which(keep),
    coef = coefs,
    cuts = data.frame(baseline = names(cuts$min), min = unname(cuts$min), se = unname(cuts$se)))
}
