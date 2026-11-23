## Matched Gaussian simulations for studying marginal-sign conflict.
##
## This file is self-contained apart from the sulnet, glmnet and uniLasso
## packages.  It is sourced by the simulation, summary and plotting scripts in
## this directory.  The designs have known block-diagonal covariance matrices,
## so prediction error is evaluated exactly under the population distribution.

N_FOLDS <- 10L
N_MAX <- 800L
P_MAX <- 2000L
RHO <- 0.5
N_ACTIVE_BLOCKS <- 3L
ACTIVE_PER_BLOCK <- 4L
CORRELATED_BLOCK_SIZE <- 10L

BASE_N <- 200L
BASE_P <- 500L
BASE_SNR <- 3

SNR_GRID <- c(0.1875, 0.375, 0.75, 1.5, 3, 6, 12, 24)
N_GRID <- c(75L, 100L, 150L, 200L, 300L, 500L, 800L)
P_GRID <- c(50L, 100L, 250L, 500L, 1000L, 2000L)

FACTORIAL_SNR <- c(1, 3, 12)
FACTORIAL_N <- c(100L, 200L, 500L)
FACTORIAL_P <- c(250L, 500L, 2000L)

SULNET_LMR <- 1e-4
GLMNET_LMR_MATCHED <- 1e-4
ADA_LMR_MATCHED <- 1e-6
ADA_NLAMBDA_MATCHED <- 200L

matched_method_names <- c(
  "suni2D", "uniLasso", "uniLasso_loo", "lasso",
  "adalasso_uni", "adalasso_lasso"
)

matched_criteria_names <- c(
  "rpe", "rr", "cov_error", "sse", "rel_sse", "intercept_sq",
  "support", "tp", "fp", "tpr", "fpr", "fdp", "sign",
  "active_sign", "neg", "conflict_recovery"
)

coefficient_patterns <- list(
  positive = c(1, 1, 1, 1),
  aligned = c(1, 1, -1, -1),
  conflict = c(1, 1, 1, -1)
)

covariance_designs <- c("clean", "correlated")

matched_scenarios <- local({
  z <- expand.grid(
    covariance = covariance_designs,
    pattern = names(coefficient_patterns),
    stringsAsFactors = FALSE
  )
  z$scenario <- paste(z$covariance, z$pattern, sep = "_")
  z$label <- paste(
    ifelse(z$covariance == "clean", "clean blocks", "correlated nulls"),
    c(positive = "all positive", aligned = "mixed signs, aligned",
      conflict = "sign conflict")[z$pattern],
    sep = ": "
  )
  z
})

format_snr_id <- function(x) {
  vapply(x, function(value) {
    out <- sprintf("%.4f", value)
    out <- sub("0+$", "", out)
    out <- sub("[.]$", "", out)
    gsub("[.]", "p", out)
  }, "")
}

make_setting_id <- function(scenario, n, p, snr) {
  sprintf("%s_n%d_p%d_snr%s", scenario, n, p, format_snr_id(snr))
}

## One row per plot membership.  A physical setting can belong to more than
## one sweep, so callers that run fits should deduplicate on id.
matched_setting_table <- function(
  scenarios = matched_scenarios$scenario,
  sweeps = c("snr", "n", "p", "factorial")
) {
  stopifnot(all(scenarios %in% matched_scenarios$scenario))
  stopifnot(all(sweeps %in% c("snr", "n", "p", "factorial")))
  one_scenario <- function(scenario) {
    z <- list()
    if ("snr" %in% sweeps) {
      z[[length(z) + 1L]] <- data.frame(
        sweep = "snr", n = BASE_N, p = BASE_P, snr = SNR_GRID
      )
    }
    if ("n" %in% sweeps) {
      z[[length(z) + 1L]] <- data.frame(
        sweep = "n", n = N_GRID, p = BASE_P, snr = BASE_SNR
      )
    }
    if ("p" %in% sweeps) {
      z[[length(z) + 1L]] <- data.frame(
        sweep = "p", n = BASE_N, p = P_GRID, snr = BASE_SNR
      )
    }
    if ("factorial" %in% sweeps) {
      f <- expand.grid(
        snr = FACTORIAL_SNR, n = FACTORIAL_N, p = FACTORIAL_P,
        KEEP.OUT.ATTRS = FALSE
      )
      f$sweep <- "factorial"
      z[[length(z) + 1L]] <- f[c("sweep", "n", "p", "snr")]
    }
    out <- do.call(rbind, z)
    out$scenario <- scenario
    out$id <- make_setting_id(scenario, out$n, out$p, out$snr)
    out
  }
  out <- do.call(rbind, lapply(scenarios, one_scenario))
  meta <- matched_scenarios[match(out$scenario, matched_scenarios$scenario), ]
  out$covariance <- meta$covariance
  out$pattern <- meta$pattern
  out$label <- meta$label
  rownames(out) <- NULL
  out[c(
    "scenario", "label", "covariance", "pattern", "sweep",
    "n", "p", "snr", "id"
  )]
}

active_indices <- function(covariance) {
  if (covariance == "clean") {
    seq_len(N_ACTIVE_BLOCKS * ACTIVE_PER_BLOCK)
  } else if (covariance == "correlated") {
    unlist(lapply(0:(N_ACTIVE_BLOCKS - 1L), function(g) {
      g * CORRELATED_BLOCK_SIZE + seq_len(ACTIVE_PER_BLOCK)
    }), use.names = FALSE)
  } else {
    stop("unknown covariance design: ", covariance)
  }
}

raw_signal_variance <- function(pattern) {
  b <- coefficient_patterns[[pattern]]
  if (is.null(b)) stop("unknown coefficient pattern: ", pattern)
  N_ACTIVE_BLOCKS * ((1 - RHO) * sum(b^2) + RHO * sum(b)^2)
}

population_beta <- function(covariance, pattern, p) {
  idx <- active_indices(covariance)
  if (p < max(idx)) stop("p is too small for all active variables")
  b <- double(p)
  b[idx] <- rep(coefficient_patterns[[pattern]], N_ACTIVE_BLOCKS)
  b / sqrt(raw_signal_variance(pattern))
}

population_marginal <- function(covariance, beta) {
  p <- length(beta)
  out <- beta
  if (covariance == "clean") {
    for (g in 0:(N_ACTIVE_BLOCKS - 1L)) {
      idx <- g * ACTIVE_PER_BLOCK + seq_len(ACTIVE_PER_BLOCK)
      out[idx] <- (1 - RHO) * beta[idx] + RHO * sum(beta[idx])
    }
  } else if (covariance == "correlated") {
    stopifnot(p %% CORRELATED_BLOCK_SIZE == 0L)
    for (g in 0:(p / CORRELATED_BLOCK_SIZE - 1L)) {
      idx <- g * CORRELATED_BLOCK_SIZE + seq_len(CORRELATED_BLOCK_SIZE)
      out[idx] <- (1 - RHO) * beta[idx] + RHO * sum(beta[idx])
    }
  } else {
    stop("unknown covariance design: ", covariance)
  }
  out
}

## Draw a prefix-consistent design.  Shared block factors are generated before
## idiosyncratic entries and at their maximum dimensions, so changing n or p
## only takes a prefix of the same replicate-level random array.
draw_design <- function(covariance, b, n, p) {
  stopifnot(n <= N_MAX, p <= P_MAX, p %% 10L == 0L)
  seed_offset <- if (covariance == "clean") 11000000L else 12000000L
  set.seed(seed_offset + as.integer(b))
  if (covariance == "clean") {
    shared <- matrix(rnorm(N_MAX * N_ACTIVE_BLOCKS), N_MAX, N_ACTIVE_BLOCKS)
    z <- matrix(rnorm(N_MAX * p), N_MAX, p)
    for (g in 0:(N_ACTIVE_BLOCKS - 1L)) {
      idx <- g * ACTIVE_PER_BLOCK + seq_len(ACTIVE_PER_BLOCK)
      z[, idx] <- sqrt(RHO) * shared[, g + 1L] +
        sqrt(1 - RHO) * z[, idx]
    }
  } else if (covariance == "correlated") {
    nblocks_max <- P_MAX / CORRELATED_BLOCK_SIZE
    shared <- matrix(rnorm(N_MAX * nblocks_max), N_MAX, nblocks_max)
    z <- matrix(rnorm(N_MAX * p), N_MAX, p)
    for (g in 0:(p / CORRELATED_BLOCK_SIZE - 1L)) {
      idx <- g * CORRELATED_BLOCK_SIZE + seq_len(CORRELATED_BLOCK_SIZE)
      z[, idx] <- sqrt(RHO) * shared[, g + 1L] +
        sqrt(1 - RHO) * z[, idx]
    }
  } else {
    stop("unknown covariance design: ", covariance)
  }
  z[seq_len(n), , drop = FALSE]
}

draw_noise <- function(b, n) {
  set.seed(13000000L + as.integer(b))
  rnorm(N_MAX)[seq_len(n)]
}

draw_matched_foldid <- function(b, n, nfolds = N_FOLDS) {
  set.seed(14000000L + 1000L * as.integer(b) + as.integer(n))
  sample(rep(seq_len(nfolds), length.out = n))
}

matched_setting_data <- function(setting, b) {
  covariance <- as.character(setting$covariance)
  pattern <- as.character(setting$pattern)
  n <- as.integer(setting$n)
  p <- as.integer(setting$p)
  snr <- as.numeric(setting$snr)
  x <- draw_design(covariance, b, n, p)
  beta <- population_beta(covariance, pattern, p)
  marginal <- population_marginal(covariance, beta)
  sigma <- 1 / sqrt(snr)
  active <- which(beta != 0)
  conflict <- active[sign(marginal[active]) != sign(beta[active])]
  list(
    x = x,
    y = drop(x %*% beta) + sigma * draw_noise(b, n),
    beta = beta,
    marginal = marginal,
    conflict = conflict,
    sigma = sigma,
    snr = snr,
    foldid = draw_matched_foldid(b, n),
    covariance = covariance,
    pattern = pattern
  )
}

population_quadratic <- function(delta, covariance) {
  p <- length(delta)
  if (covariance == "clean") {
    ans <- sum(delta^2)
    for (g in 0:(N_ACTIVE_BLOCKS - 1L)) {
      idx <- g * ACTIVE_PER_BLOCK + seq_len(ACTIVE_PER_BLOCK)
      ans <- ans - sum(delta[idx]^2) +
        (1 - RHO) * sum(delta[idx]^2) + RHO * sum(delta[idx])^2
    }
    ans
  } else if (covariance == "correlated") {
    stopifnot(p %% CORRELATED_BLOCK_SIZE == 0L)
    sum(vapply(0:(p / CORRELATED_BLOCK_SIZE - 1L), function(g) {
      idx <- g * CORRELATED_BLOCK_SIZE + seq_len(CORRELATED_BLOCK_SIZE)
      (1 - RHO) * sum(delta[idx]^2) + RHO * sum(delta[idx])^2
    }, 0.0))
  } else {
    stop("unknown covariance design: ", covariance)
  }
}

matched_evaluate <- function(coef, d) {
  stopifnot(nrow(coef) == length(d$beta) + 1L)
  out <- matrix(
    NA_real_, nrow = ncol(coef), ncol = length(matched_criteria_names),
    dimnames = list(colnames(coef), matched_criteria_names)
  )
  truth <- d$beta
  active <- truth != 0
  negative <- truth < 0
  for (j in seq_len(ncol(coef))) {
    if (anyNA(coef[, j])) next
    intercept <- unname(coef[1L, j])
    estimate <- coef[-1L, j]
    delta <- estimate - truth
    cov_error <- population_quadratic(delta, d$covariance)
    pred_error <- intercept^2 + cov_error
    selected <- estimate != 0
    tp <- sum(selected & active)
    fp <- sum(selected & !active)
    support <- sum(selected)
    vals <- c(
      rpe = pred_error / d$sigma^2,
      rr = pred_error,
      cov_error = cov_error,
      sse = sum(delta^2),
      rel_sse = sum(delta^2) / sum(truth^2),
      intercept_sq = intercept^2,
      support = support,
      tp = tp,
      fp = fp,
      tpr = tp / sum(active),
      fpr = fp / sum(!active),
      fdp = if (support) fp / support else 0,
      sign = mean(sign(estimate) == sign(truth)),
      active_sign = mean(sign(estimate[active]) == sign(truth[active])),
      neg = if (any(negative)) {
        mean(estimate[negative] < 0)
      } else {
        NA_real_
      },
      conflict_recovery = if (length(d$conflict)) {
        mean(sign(estimate[d$conflict]) == sign(truth[d$conflict]))
      } else {
        NA_real_
      }
    )
    out[j, ] <- vals[matched_criteria_names]
  }
  out
}

matched_ada_path <- function(x, y, b, lambda = NULL) {
  keep <- which(b != 0)
  scale <- abs(b[keep])
  xs <- x[, keep, drop = FALSE] * rep(scale, each = nrow(x))
  if (length(keep) < 2L) xs <- cbind(xs, 0)
  fit <- if (is.null(lambda)) {
    glmnet::glmnet(
      xs, y, standardize = FALSE, lambda.min.ratio = ADA_LMR_MATCHED,
      nlambda = ADA_NLAMBDA_MATCHED
    )
  } else {
    glmnet::glmnet(xs, y, standardize = FALSE, lambda = lambda)
  }
  list(fit = fit, keep = keep, scale = scale)
}

matched_ada_predict <- function(af, newx, s) {
  xs <- newx[, af$keep, drop = FALSE] *
    rep(af$scale, each = nrow(newx))
  if (length(af$keep) < 2L) xs <- cbind(xs, 0)
  predict(af$fit, xs, s = s)
}

matched_ada_coef <- function(af, s, p) {
  cs <- as.numeric(coef(af$fit, s = s))
  b <- double(p)
  if (length(af$keep)) {
    b[af$keep] <- cs[1L + seq_along(af$keep)] * af$scale
  }
  c(cs[1L], b)
}

## Honest outer CV for the adaptive-lasso second stage.  A lasso first stage is
## itself cross-validated on the remaining nine folds in each outer split.
matched_ada_cv <- function(x, y, foldid, b, first, s = c("min", "1se")) {
  s <- match.arg(s)
  p <- ncol(x)
  if (all(b == 0)) {
    return(list(
      coef = c(mean(y), double(p)), lambda = Inf,
      cvm = var(y), cvsd = NA_real_
    ))
  }
  full <- matched_ada_path(x, y, b)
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
      matched_ada_predict(
        matched_ada_path(x[tr, , drop = FALSE], y[tr], bk, lambda),
        x[!tr, , drop = FALSE], lambda
      )
    }
    cvraw[k, ] <- colMeans((y[!tr] - pred)^2)
  }
  nk <- tabulate(foldid, nfolds)
  cvm <- colSums(nk * cvraw) / sum(nk)
  cvsd <- sqrt(
    colSums(nk * sweep(cvraw, 2L, cvm)^2) /
      sum(nk) / (nfolds - 1L)
  )
  idmin <- which.min(cvm)
  id <- if (s == "min") {
    idmin
  } else {
    min(which(cvm <= cvm[idmin] + cvsd[idmin]))
  }
  list(
    coef = matched_ada_coef(full, lambda[id], p),
    lambda = lambda[id], cvm = cvm[id], cvsd = cvsd[id]
  )
}

matched_suni_diagnostics <- function(cvfit, sigma) {
  zeta <- cvfit$zeta
  tau <- cvfit$tau
  cvm <- cvfit$cvm
  cvsd <- cvfit$cvsd
  selected <- cvfit$cv.min
  selected_1se <- cvfit$cv.1se
  iz <- which.min(abs(zeta - selected$zeta))
  it <- which.min(abs(tau - selected$tau))
  iz1 <- which.min(abs(zeta - selected_1se$zeta))
  it1 <- which.min(abs(tau - selected_1se$tau))
  row_min <- apply(cvm, 1L, function(x) {
    if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  })
  global <- cvm[it, iz]
  threshold <- global + cvsd[it, iz]
  ntau <- length(tau)
  strength <- function(index) {
    if (ntau <= 1L) 0 else (ntau - index) / (ntau - 1L)
  }
  vector <- c(
    zeta = selected$zeta,
    tau = selected$tau,
    tau_over_zeta = if (selected$zeta > 0) {
      selected$tau / selected$zeta
    } else {
      Inf
    },
    log10_tau_over_zeta = if (selected$zeta > 0 && selected$tau > 0) {
      log10(selected$tau / selected$zeta)
    } else {
      -Inf
    },
    negative_to_positive_penalty = if (selected$zeta > 0) {
      1 + selected$tau / selected$zeta
    } else {
      Inf
    },
    tau_rank = it,
    tau_strength = strength(it),
    tau_at_weakest = as.numeric(it == ntau),
    tau_at_strongest = as.numeric(it == 1L),
    zeta_1se = selected_1se$zeta,
    tau_1se = selected_1se$tau,
    tau_1se_over_zeta = if (selected_1se$zeta > 0) {
      selected_1se$tau / selected_1se$zeta
    } else {
      Inf
    },
    tau_1se_rank = it1,
    tau_1se_strength = strength(it1),
    cvm = global / sigma^2,
    cvsd = cvsd[it, iz] / sigma^2,
    weak_tau_excess = (row_min[ntau] - global) / sigma^2,
    strong_tau_excess = (row_min[1L] - global) / sigma^2,
    weak_tau_within_1se = as.numeric(row_min[ntau] <= threshold),
    strong_tau_within_1se = as.numeric(row_min[1L] <= threshold),
    computed_fraction = mean(!is.na(cvm))
  )
  profile <- (row_min - global) / sigma^2
  names(profile) <- sprintf("tau_rank_%02d", seq_along(profile))
  list(vector = vector, profile = profile)
}

matched_screen_diagnostics <- function(b, truth, conflict) {
  active <- truth != 0
  selected <- b != 0
  support <- sum(selected)
  fp <- sum(selected & !active)
  negative <- truth < 0
  c(
    support = support,
    tp = sum(selected & active),
    fp = fp,
    tpr = mean(selected[active]),
    fdp = if (support) fp / support else 0,
    neg = if (any(negative)) mean(b[negative] < 0) else NA_real_,
    conflict_selected = if (length(conflict)) {
      mean(selected[conflict])
    } else {
      NA_real_
    },
    conflict_sign = if (length(conflict)) {
      mean(sign(b[conflict]) == sign(truth[conflict]))
    } else {
      NA_real_
    }
  )
}

matched_fit_methods <- function(x, y, foldid, sigma, s = c("min", "1se")) {
  s <- match.arg(s)
  s_glmnet <- paste0("lambda.", s)
  s_suni <- paste0("cv.", s)
  p <- ncol(x)
  na_fit <- list(coef = rep(NA_real_, p + 1L), detail = NULL)
  seconds <- setNames(rep(NA_real_, length(matched_method_names)),
    matched_method_names)
  errors <- setNames(rep(NA_character_, length(matched_method_names)),
    matched_method_names)
  timed <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    out <- tryCatch(force(expr), error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      na_fit
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    out
  }
  glmnet_coef <- function(fit, select) {
    as.numeric(coef(fit, s = select))
  }
  first_uni <- function(x, y, foldid) {
    drop(cov(x, y)) / apply(x, 2L, var)
  }
  first_lasso <- function(x, y, foldid) {
    as.numeric(coef(glmnet::cv.glmnet(
      x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR_MATCHED
    ), s = s_glmnet))[-1L]
  }

  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(
    fdev = ctrl$fdev, devmax = ctrl$devmax
  ), add = TRUE)

  fits <- list()
  fits$suni2D <- timed("suni2D", {
    cvfit <- sulnet::cv.suni2D(
      x, y, foldid = foldid, method = "zeta_tau",
      standardize = FALSE, lambda.factor = SULNET_LMR
    )
    list(
      coef = as.numeric(coef(cvfit, s = s_suni)[[1L]]),
      detail = c(
        matched_suni_diagnostics(cvfit, sigma),
        list(univariate = cvfit$suni2D.fit$beta)
      )
    )
  })
  fits$uniLasso <- timed("uniLasso", {
    cvfit <- uniLasso::cv.uniLasso(
      x, y, foldid = foldid, loo = FALSE,
      lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(coef = glmnet_coef(cvfit, s_glmnet), detail = NULL)
  })
  fits$uniLasso_loo <- timed("uniLasso_loo", {
    cvfit <- uniLasso::cv.uniLasso(
      x, y, foldid = foldid, loo = TRUE,
      lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(coef = glmnet_coef(cvfit, s_glmnet), detail = NULL)
  })
  lasso_obj <- timed("lasso", {
    cvfit <- glmnet::cv.glmnet(
      x, y, foldid = foldid, lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(
      coef = glmnet_coef(cvfit, s_glmnet),
      detail = list(lambda = cvfit[[s_glmnet]])
    )
  })
  fits$lasso <- lasso_obj
  fits$adalasso_uni <- timed("adalasso_uni", {
    afit <- matched_ada_cv(
      x, y, foldid, first_uni(x, y, foldid), first_uni, s
    )
    list(coef = afit$coef, detail = afit[c("lambda", "cvm", "cvsd")])
  })
  fits$adalasso_lasso <- timed("adalasso_lasso", {
    if (anyNA(lasso_obj$coef)) stop("the lasso first stage failed")
    afit <- matched_ada_cv(
      x, y, foldid, lasso_obj$coef[-1L], first_lasso, s
    )
    list(coef = afit$coef, detail = afit[c("lambda", "cvm", "cvsd")])
  })

  fits <- fits[matched_method_names]
  coef <- do.call(cbind, lapply(fits, `[[`, "coef"))
  colnames(coef) <- matched_method_names
  list(
    coef = coef,
    details = lapply(fits, `[[`, "detail"),
    first_lasso = lasso_obj$coef[-1L],
    seconds = seconds,
    errors = errors
  )
}

matched_suni_post_diagnostics <- function(detail, estimate, truth, conflict) {
  if (is.null(detail) || is.null(detail$univariate) || anyNA(estimate)) {
    return(c(
      prior_wrong_active = NA_real_, prior_wrong_conflict = NA_real_,
      theta_negative_support = NA_real_, theta_negative_active = NA_real_,
      theta_negative_conflict = NA_real_
    ))
  }
  prior <- detail$univariate
  active <- truth != 0
  selected <- estimate != 0
  theta_negative <- estimate * prior < 0
  c(
    prior_wrong_active = mean(sign(prior[active]) != sign(truth[active])),
    prior_wrong_conflict = if (length(conflict)) {
      mean(sign(prior[conflict]) != sign(truth[conflict]))
    } else {
      NA_real_
    },
    theta_negative_support = if (any(selected)) {
      mean(theta_negative[selected])
    } else {
      0
    },
    theta_negative_active = mean(theta_negative[active]),
    theta_negative_conflict = if (length(conflict)) {
      mean(theta_negative[conflict])
    } else {
      NA_real_
    }
  )
}

matched_rep_file <- function(rep_dir, id, b) {
  file.path(rep_dir, sprintf("%s_b%03d.rds", id, b))
}

matched_claim_task <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(
      readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) ""
    )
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

matched_run_task <- function(task, run = NULL, stale_hours = Inf) {
  if (!is.null(run)) {
    if (!matched_claim_task(task$file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(task$file)) {
    return("skipped")
  }
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    d <- matched_setting_data(task, task$b)
    warnings <- character()
    fit <- withCallingHandlers(
      matched_fit_methods(d$x, d$y, d$foldid, d$sigma, s = "min"),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    criteria <- matched_evaluate(fit$coef, d)
    suni_post <- matched_suni_post_diagnostics(
      fit$details$suni2D, fit$coef[-1L, "suni2D"], d$beta, d$conflict
    )
    first_lasso <- matched_screen_diagnostics(
      fit$first_lasso, d$beta, d$conflict
    )
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      setting = as.list(task[c(
        "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id"
      )]),
      b = task$b,
      criteria = criteria,
      method_seconds = fit$seconds,
      errors = fit$errors,
      warnings = unique(warnings),
      suni = list(
        diagnostics = c(fit$details$suni2D$vector, suni_post),
        tau_profile = fit$details$suni2D$profile
      ),
      first_lasso = first_lasso,
      seconds = proc.time()[["elapsed"]] - t0,
      versions = c(
        R = paste(R.version$major, R.version$minor, sep = "."),
        sulnet = as.character(utils::packageVersion("sulnet")),
        glmnet = as.character(utils::packageVersion("glmnet")),
        uniLasso = as.character(utils::packageVersion("uniLasso"))
      ),
      node = Sys.info()[["nodename"]]
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$id, task$b, conditionMessage(e))
  })
}
