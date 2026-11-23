## Library of the November 2026 rerun of the real-data comparisons
## (inst/linear_true_data and inst/binomial_true_data) on Argon. See README.md.
##
## Sourced after inst/simulation/compare_linear.R, which supplies GLMNET_LMR,
## ADA_LMR, ADA_NLAMBDA and the honest-CV Gaussian adaptive lasso ada_cv().
##
## One task = one dataset, one random 50-50 split and one method. Every task is
## saved as its own file, so any number of jobs can share the work, and an
## evicted job loses at most the fits its workers were running.

## ---------------------------------------------------------------------------
## Methods
## ---------------------------------------------------------------------------
## Gaussian: fit_methods_tuned() of inst/simulation/linear_tuned, one method at
## a time. suni2D with standardize = FALSE (no suffix) and TRUE (suffix _std),
## lambda.factor = SUNI_LMR, default tau grid; uniLasso without (uniLasso) and
## with (uniLasso_loo) LOO; lasso; adaptive lassos with honest CV (the first
## stage is refitted in every CV fold). glmnet-based fits use a path down to
## GLMNET_LMR, and every fit runs with glmnet.control(fdev = 0, devmax = 1).
##
## Binomial: the tuned binomial pipeline (inst/simulation/binomial_tuned and
## binomial_sign_conflict) for suni2D (tau grid zmax * TAU_REL, which contains
## 0; default grids of the other two parameterizations), with
## standardize = FALSE and TRUE; uniLasso without and with LOO; lasso; the
## honest-CV adaptive lassos of inst/simulation/binomial_sensitivity
## (adalasso_uni, adalasso_lasso). The two naive adaptive lassos of the old
## binomial tables (full-data weights reused in every CV fold) are kept as
## adalasso_uni_naive and adalasso_lasso_naive; they are what the old
## binomial real-data results called adalasso_uni and adalasso_lasso.
## glmnet's default path and glmnet.control.
##
## All methods use cv.min (lambda.min) and the split's shared fold assignment.
SUNI_LMR <- 1e-4
TAU_REL <- c(1e3, 10^seq(0, -3, by = -0.25), 0)

suni_names <- c(
  "suni2D_zeta_tau", "suni2D_lambda_alpha", "suni2D_sum_rate",
  "suni2D_zeta_tau_std", "suni2D_lambda_alpha_std", "suni2D_sum_rate_std"
)
method_names_real <- list(
  gaussian = c(suni_names, "uniLasso", "uniLasso_loo", "lasso",
    "adalasso_uni", "adalasso_lasso"),
  binomial = c(suni_names, "uniLasso", "uniLasso_loo", "lasso",
    "adalasso_uni", "adalasso_lasso",
    "adalasso_uni_naive", "adalasso_lasso_naive")
)
## Methods shown in the boxplots (the naive binomial adalassos are saved but
## not drawn).
plot_methods_real <- c(suni_names, "uniLasso", "uniLasso_loo", "lasso",
  "adalasso_uni", "adalasso_lasso")

## Binomial adaptive lasso with honest CV: copied from
## inst/simulation/binomial_sensitivity/binom_sensitivity_lib.R. Weights
## 1 / |b_j| through the rescaled columns x_j |b_j| (standardize = FALSE), a
## path of ADA_NLAMBDA values down to ADA_LMR * lambda_max, and a CV in which
## the first stage is refitted on the training folds. CV loss: deviance.
ada_path_binom <- function(x, y, b, lambda = NULL) {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet(xs, y, family = "binomial", standardize = FALSE,
      lambda.min.ratio = ADA_LMR, nlambda = ADA_NLAMBDA)
  } else {
    glmnet(xs, y, family = "binomial", standardize = FALSE, lambda = lambda)
  }
  list(fit = fit, keep = keep, scale = scale)
}
ada_link_binom <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] * rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s, type = "link")
}
ada_coef_binom <- function(af, s, p) {
  out <- double(p)
  out[af$keep] <- as.numeric(coef(af$fit, s = s))[1L + seq_along(af$keep)] *
    af$scale
  out
}
ada_cv_binom <- function(x, y, newx, foldid, b, first) {
  p <- ncol(x)
  if (all(b == 0)) {
    return(list(coef = double(p), pred = rep(qlogis(mean(y)), nrow(newx))))
  }
  full <- ada_path_binom(x, y, b)
  lambda <- full$fit$lambda
  nfolds <- max(foldid)
  cvraw <- matrix(NA_real_, nfolds, length(lambda))
  for (k in seq_len(nfolds)) {
    tr <- foldid != k
    inner <- as.integer(factor(foldid[tr]))
    bk <- first(x[tr, , drop = FALSE], y[tr], inner)
    link <- if (all(bk == 0)) {
      matrix(qlogis(mean(y[tr])), sum(!tr), length(lambda))
    } else {
      ada_link_binom(ada_path_binom(x[tr, , drop = FALSE], y[tr], bk, lambda),
        x[!tr, , drop = FALSE], lambda)
    }
    cvraw[k, ] <- colMeans(-2 * (y[!tr] * link + plogis(-link, log.p = TRUE)))
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  lam <- lambda[which.min(cvm)]
  list(coef = ada_coef_binom(full, lam, p),
    pred = as.numeric(ada_link_binom(full, newx, lam)))
}

## Fit one method on (x, y) and predict newx. Returns the slopes (intercept
## dropped) and the predictions: fitted means for gaussian, linear predictors
## for binomial. Draws no random numbers.
fit_one_method <- function(method, family, x, y, newx, foldid) {
  p <- ncol(x)
  if (family == "gaussian") {
    ctrl <- glmnet.control()
    glmnet.control(fdev = 0, devmax = 1)
    on.exit(glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  }
  type <- if (family == "binomial") "link" else "response"
  glmnet_out <- function(cvfit) {
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min"))[-1],
      pred = as.numeric(predict(cvfit, newx, s = "lambda.min", type = type))
    )
  }

  if (method %in% suni_names) {
    std <- endsWith(method, "_std")
    suni_method <- sub("_std$", "", sub("^suni2D_", "", method))
    args <- list(x = x, y = y, foldid = foldid, method = suni_method,
      family = family, standardize = std)
    if (family == "gaussian") {
      args$lambda.factor <- SUNI_LMR
    } else if (suni_method == "zeta_tau") {
      ## zeta[1] of the default zeta grid is zmax * (1 + 1e-9)
      f3 <- suni2D(x, y, family = "binomial", nzeta = 3, ntau = 3,
        standardize = std)
      args$tau <- f3$zeta[1] / (1 + 1e-9) * TAU_REL
    }
    cvfit <- do.call(cv.suni2D, args)
    pred <- if (family == "binomial") {
      predict(cvfit, newx, s = "cv.min", type = "link")
    } else {
      predict(cvfit, newx, s = "cv.min")
    }
    return(list(
      coef = as.numeric(coef(cvfit, s = "cv.min")[[1]])[-1],
      pred = as.numeric(pred[[1]])
    ))
  }

  if (family == "gaussian") {
    first_uni <- function(x, y, foldid) drop(cov(x, y)) / apply(x, 2, var)
    first_lasso <- function(x, y, foldid) {
      as.numeric(coef(
        cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR),
        s = "lambda.min"
      ))[-1]
    }
    switch(method,
      uniLasso = glmnet_out(cv.uniLasso(x, y,
        foldid = foldid, loo = FALSE, lambda.min.ratio = GLMNET_LMR)),
      uniLasso_loo = glmnet_out(cv.uniLasso(x, y,
        foldid = foldid, loo = TRUE, lambda.min.ratio = GLMNET_LMR)),
      lasso = glmnet_out(
        cv.glmnet(x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR)),
      adalasso_uni = ada_cv(x, y, newx, foldid,
        first_uni(x, y, foldid), first_uni, "min"),
      adalasso_lasso = ada_cv(x, y, newx, foldid,
        first_lasso(x, y, foldid), first_lasso, "min"),
      stop("unknown gaussian method ", method)
    )
  } else {
    first_uni <- function(x, y, foldid) {
      uniFit(x, y, loo = FALSE, family = "binomial")$beta
    }
    first_lasso <- function(x, y, foldid) {
      as.numeric(coef(cv.glmnet(x, y, family = "binomial", foldid = foldid),
        s = "lambda.min"))[-1]
    }
    ## naive adaptive lasso of the old binomial tables
    naive <- function(b) {
      if (all(b == 0)) {
        return(list(coef = double(p), pred = rep(qlogis(mean(y)), nrow(newx))))
      }
      glmnet_out(cv.glmnet(x, y, family = "binomial", foldid = foldid,
        penalty.factor = 1 / abs(b), standardize = FALSE))
    }
    switch(method,
      uniLasso = glmnet_out(cv.uniLasso(x, y,
        family = "binomial", foldid = foldid, loo = FALSE)),
      uniLasso_loo = glmnet_out(cv.uniLasso(x, y,
        family = "binomial", foldid = foldid, loo = TRUE)),
      lasso = glmnet_out(cv.glmnet(x, y, family = "binomial", foldid = foldid)),
      adalasso_uni = ada_cv_binom(x, y, newx, foldid,
        first_uni(x, y, foldid), first_uni),
      adalasso_lasso = ada_cv_binom(x, y, newx, foldid,
        first_lasso(x, y, foldid), first_lasso),
      adalasso_uni_naive = naive(first_uni(x, y, foldid)),
      adalasso_lasso_naive = naive(first_lasso(x, y, foldid)),
      stop("unknown binomial method ", method)
    )
  }
}

## ---------------------------------------------------------------------------
## Reading the data (as in the old true_dataset.R scripts) and drawing the
## splits (as in their compare_real_data() / compare_real_data_binom()).
## ---------------------------------------------------------------------------
## Linear CSV: response "target", other columns expanded by model.matrix.
read_real_data <- function(path) {
  dat <- na.omit(read.csv(path))
  x <- model.matrix(target ~ ., data = dat)[, -1, drop = FALSE]
  list(x = x, y = dat$target)
}
## Linear high-dimensional .rds: X and y, plus X.test and y.test if supplied.
read_high_dim_data <- function(path) {
  dat <- readRDS(path)
  x <- dat[["X"]]
  y <- dat[["y"]]
  if (!is.null(dat[["X.test"]])) {
    stopifnot(
      ncol(dat[["X.test"]]) == ncol(x),
      identical(colnames(dat[["X.test"]]), colnames(x)),
      length(dat[["y.test"]]) == nrow(dat[["X.test"]])
    )
    x <- rbind(x, dat[["X.test"]])
    y <- c(y, dat[["y.test"]])
  }
  list(x = x, y = y)
}
## Binary CSV: 0/1 response "target"; text columns become treatment dummies.
read_binary_data <- function(path) {
  dat <- na.omit(read.csv(path))
  y <- dat$target
  dat$target <- NULL
  is_text <- vapply(dat, is.character, logical(1))
  x <- as.matrix(dat[!is_text])
  if (any(is_text)) {
    x <- cbind(x, model.matrix(~., data = dat[is_text])[, -1, drop = FALSE])
  }
  storage.mode(x) <- "double"
  stopifnot(all(y %in% c(0, 1)))
  list(x = x, y = as.numeric(y))
}

## nsplit random 50-50 splits; set the seed before calling.
## gaussian: floor(n / 2) training rows, folds sample(rep(1:nfolds)).
## binomial: half of each class (rounded down), folds stratified by class.
draw_splits <- function(y, family, nsplit = 100L, nfolds = 10L) {
  n <- length(y)
  if (family == "gaussian") {
    ntrain <- n %/% 2
    lapply(seq_len(nsplit), function(b) {
      list(
        train = sample(n, ntrain),
        foldid = sample(rep(seq_len(nfolds), length.out = ntrain))
      )
    })
  } else {
    class_rows <- split(seq_len(n), y)
    lapply(seq_len(nsplit), function(b) {
      train <- sort(unlist(lapply(class_rows, function(i) {
        i[sample.int(length(i), length(i) %/% 2)]
      }), use.names = FALSE))
      ntrain <- length(train)
      foldid <- integer(ntrain)
      foldid[order(y[train], runif(ntrain))] <- rep_len(seq_len(nfolds), ntrain)
      list(train = train, foldid = foldid)
    })
  }
}

## ---------------------------------------------------------------------------
## One split, one method
## ---------------------------------------------------------------------------
## Predictors constant on the training rows are dropped first (as before).
## gaussian: the methods are fitted to y standardized by the training mean and
## sd and the predictions are mapped back (scale_y = TRUE of the old script).
## Returns the criteria
##   gaussian  mse (validation mean squared error), support
##   binomial  misclass (yhat = 1{eta > 0}, eta = 0 counts half), deviance
##             (mean validation binomial deviance), support
## plus the fit's warnings, error message (NA criteria if the fit failed) and
## seconds.
crit_names_real <- list(
  gaussian = c("mse", "support"),
  binomial = c("misclass", "deviance", "support")
)

eval_method_split <- function(dat, b, method) {
  family <- dat$family
  sp <- dat$splits[[b]]
  train <- sp$train
  xtrain <- dat$x[train, , drop = FALSE]
  keep <- apply(xtrain, 2, function(v) any(v != v[1]))
  xtrain <- xtrain[, keep, drop = FALSE]
  xval <- dat$x[-train, keep, drop = FALSE]
  yval <- dat$y[-train]
  if (family == "gaussian") {
    center <- mean(dat$y[train])
    scale <- sd(dat$y[train])
  } else {
    center <- 0
    scale <- 1
  }
  ytrain <- (dat$y[train] - center) / scale

  msgs <- character()
  err <- NA_character_
  set.seed(b)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(
    withCallingHandlers(
      fit_one_method(method, family, xtrain, ytrain, xval, sp$foldid),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      err <<- conditionMessage(e)
      NULL
    }
  )
  seconds <- proc.time()[["elapsed"]] - t0

  crit <- setNames(rep(NA_real_, length(crit_names_real[[family]])),
    crit_names_real[[family]])
  if (!is.null(fit)) {
    if (family == "gaussian") {
      pred <- center + scale * fit$pred
      crit[["mse"]] <- mean((pred - yval)^2)
    } else {
      link <- fit$pred
      crit[["misclass"]] <- mean(abs(yval - (1 + sign(link)) / 2))
      crit[["deviance"]] <- mean(-2 * (yval * link +
        plogis(-link, log.p = TRUE)))
    }
    crit[["support"]] <- sum(fit$coef != 0)
    if (anyNA(crit)) err <- "non-finite fit"
  }
  tab <- table(msgs)
  list(
    crit = crit, error = err, seconds = seconds, p_kept = sum(keep),
    warnings = if (length(tab)) {
      head(data.frame(message = names(tab), count = as.integer(tab),
        row.names = NULL), 20L)
    }
  )
}

## ---------------------------------------------------------------------------
## Tasks, claims and saving (the scheme of
## inst/simulation/linear_sensitivity/sensitivity_lib.R)
## ---------------------------------------------------------------------------
task_file <- function(rep_dir, family, id, b, method) {
  file.path(rep_dir, family, id, sprintf("s%03d_%s.rds", b, method))
}

## A task is claimed by creating <file>.lock (atomic, also on NFS) with a file
## "owner" holding the run id "<JOB_ID>:<start time>-<pid>". An existing claim
## is taken over when it was made by an earlier run of the same job (an SGE job
## rescheduled after an all.q eviction keeps its JOB_ID) or is older than
## stale_hours. Returns TRUE if this run now owns the task.
claim_task <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id &&
      sub(":.*", "", owner) == run$job
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  }
  writeLines(run$id, owner_file)
  Sys.setFileTime(lock, Sys.time())
  TRUE
}

## Per-worker cache of the last datasets read.
.real_cache <- new.env()
load_prepared <- function(data_dir, family, id) {
  key <- paste(family, id)
  if (!is.null(.real_cache[[key]])) return(.real_cache[[key]])
  dat <- readRDS(file.path(data_dir, family, paste0(id, ".rds")))
  ## keep at most two datasets per worker
  old <- setdiff(ls(.real_cache), key)
  if (length(old) >= 2L) rm(list = old, envir = .real_cache)
  assign(key, dat, envir = .real_cache)
  dat
}

## Run one task: claim, fit, save (temporary file, then rename). A method that
## fails is saved with NA criteria and its error (deterministic failures are
## not retried); a failure to read the data or write the result is not saved,
## so the task stays open. Returns "ok", "skipped" or an error message.
run_task <- function(task, run = NULL, stale_hours = Inf, data_dir) {
  if (!is.null(run)) {
    if (!claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  tryCatch({
    dat <- load_prepared(data_dir, task$family, task$id)
    res <- eval_method_split(dat, task$b, task$method)
    if (!is.na(res$error)) {
      message(task$id, " split ", task$b, " ", task$method, ": ", res$error)
    }
    out <- c(list(family = task$family, dataset = dat$name, id = task$id,
      split = task$b, method = task$method), res,
      list(node = Sys.info()[["nodename"]], job = if (!is.null(run)) run$id))
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(out, tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s split %d %s: %s", task$id, task$b, task$method,
      conditionMessage(e))
  })
}
