## Local search for Gaussian designs in which the extra suni2D penalty on
## coefficients opposing their marginal sign improves over both endpoints:
## adalasso_uni (weak tau) and uniLasso without LOO (strong tau).
##
## The completed linear_matched_sensitivity study is only sourced for its
## honest-CV adaptive-lasso and suni2D diagnostic helpers; its files and
## results are never changed.
##
## Usage from the package root:
##   Rscript inst/simulation/linear_negativity_search/negativity_penalty_search.R \
##     screen 1:6 8
##   Rscript inst/simulation/linear_negativity_search/negativity_penalty_search.R \
##     confirm 101:130 8 hybrid_a10_c1_m2_n150_p200_snr3
##
## The third argument is the number of local PSOCK workers. The optional
## fourth argument is a comma-separated list of candidate ids. With no ids,
## all candidates are run. One RDS is written per candidate-replicate, so an
## interrupted invocation resumes without recomputing finished fits.

suppressPackageStartupMessages({
  library(glmnet)
  library(sulnet)
  library(uniLasso)
})

SEARCH_DIR <- "inst/simulation/linear_negativity_search"
SOURCE_LIB <- file.path(
  "inst", "simulation", "linear_matched_sensitivity",
  "matched_sensitivity_lib.R"
)
source(SOURCE_LIB)

search_candidates <- function() {
  hybrid <- function(id, active_per_block, conflict_blocks, negative_magnitude,
                     n = 150L, p = 200L, snr = 3, rho = 0.5,
                     block_size = 20L, active_blocks = 3L) {
    data.frame(
      id = id, family = "hybrid", n = n, p = p, snr = snr,
      rho = rho, block_size = block_size,
      active_blocks = active_blocks, active_per_block = active_per_block,
      conflict_blocks = conflict_blocks,
      negative_magnitude = negative_magnitude,
      beta_magnitude = NA_real_, sigma = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  zou <- function(id, n, p = 4L, beta_magnitude = 5.6, sigma = 1.5) {
    data.frame(
      id = id, family = "zou", n = n, p = p,
      snr = NA_real_, rho = NA_real_, block_size = 4L,
      active_blocks = 1L, active_per_block = 3L,
      conflict_blocks = 0L, negative_magnitude = NA_real_,
      beta_magnitude = beta_magnitude, sigma = sigma,
      stringsAsFactors = FALSE
    )
  }
  dense <- function(id, negative_magnitude, n = 150L, p = 200L,
                    snr = 100, rho = 0.5, active = 30L,
                    conflicts = 1L) {
    data.frame(
      id = id, family = "dense", n = n, p = p, snr = snr,
      rho = rho, block_size = p, active_blocks = 1L,
      active_per_block = active, conflict_blocks = conflicts,
      negative_magnitude = negative_magnitude,
      beta_magnitude = NA_real_, sigma = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, list(
    ## The exact covariance and coefficients supplied by the user, plus two
    ## nearby signal magnitudes and an independent-noise extension.
    zou("zou_exact_n60", 60L),
    zou("zou_exact_n100", 100L),
    zou("zou_half_n100", 100L, beta_magnitude = 2.8),
    zou("zou_exact_n100_p100", 100L, p = 100L),

    ## Four active variables per block, but only one of three blocks contains
    ## a marginal-sign conflict. Six correlated nulls share each active block.
    hybrid("hybrid_a4_c1_m0p5_n150_p200_snr3", 4L, 1L, 0.5,
      block_size = 10L),
    hybrid("hybrid_a4_c1_m1_n150_p200_snr3", 4L, 1L, 1,
      block_size = 10L),
    hybrid("hybrid_a4_c2_m1_n150_p200_snr3", 4L, 2L, 1,
      block_size = 10L),

    ## Ten signals and ten correlated nulls per active block. With nine +1
    ## coefficients, a -1, -2, or -3 coefficient still has a positive
    ## population marginal slope. Only the indicated number of blocks conflict.
    hybrid("hybrid_a10_c1_m1_n150_p200_snr3", 10L, 1L, 1),
    hybrid("hybrid_a10_c1_m2_n150_p200_snr3", 10L, 1L, 2),
    hybrid("hybrid_a10_c1_m3_n150_p200_snr3", 10L, 1L, 3),
    hybrid("hybrid_a10_c2_m2_n150_p200_snr3", 10L, 2L, 2),
    hybrid("hybrid_a10_c3_m2_n150_p200_snr3", 10L, 3L, 2),

    ## Sample size, ambient dimension, SNR, and correlation checks around the
    ## most promising structural choice.
    hybrid("hybrid_a10_c1_m2_n100_p200_snr3", 10L, 1L, 2, n = 100L),
    hybrid("hybrid_a10_c1_m2_n200_p200_snr3", 10L, 1L, 2, n = 200L),
    hybrid("hybrid_a10_c1_m2_n150_p500_snr3", 10L, 1L, 2, p = 500L),
    hybrid("hybrid_a10_c1_m2_n150_p200_snr1", 10L, 1L, 2, snr = 1),
    hybrid("hybrid_a10_c1_m2_n150_p200_snr6", 10L, 1L, 2, snr = 6),
    hybrid("hybrid_a10_c1_m2_n150_p200_snr3_r0p7", 10L, 1L, 2,
      rho = 0.7),

    ## Model-4-like dense equicorrelation. All p variables share the same
    ## factor, so every null has a stable positive population marginal slope.
    ## One or two of 30 active coefficients are negative, but their marginal
    ## slopes remain positive because of the other positive signals.
    dense("dense_a30_c1_m2_n150_p200_snr6", 2, snr = 6),
    dense("dense_a30_c1_m2_n150_p200_snr24", 2, snr = 24),
    dense("dense_a30_c1_m2_n150_p200_snr100", 2, snr = 100),
    dense("dense_a30_c1_m2_n150_p200_snr1000", 2, snr = 1000),
    dense("dense_a30_c1_m5_n150_p200_snr100", 5, snr = 100),
    dense("dense_a30_c2_m2_n150_p200_snr100", 2, snr = 100,
      conflicts = 2L),
    dense("dense_a30_c1_m2_n200_p500_snr100", 2, n = 200L, p = 500L,
      snr = 100),
    dense("dense_a30_c1_m2_n200_p500_snr1000", 2, n = 200L, p = 500L,
      snr = 1000),
    dense("dense_a30_c1_m0p5_n200_p500_snr1000", 0.5, n = 200L,
      p = 500L, snr = 1000),
    dense("dense_a30_c1_m1_n200_p500_snr1000", 1, n = 200L, p = 500L,
      snr = 1000),
    dense("dense_a30_c1_m1_n300_p1000_snr1000", 1, n = 300L,
      p = 1000L, snr = 1000),
    dense("dense_a30_c1_m0p5_n300_p1000_snr10000", 0.5, n = 300L,
      p = 1000L, snr = 10000),
    dense("dense_a30_c1_m1_n300_p1000_snr10000", 1, n = 300L,
      p = 1000L, snr = 10000),
    dense("dense_a30_c1_m2_n300_p1000_snr10000", 2, n = 300L,
      p = 1000L, snr = 10000)
  ))
}

search_block_variance <- function(beta, rho, block_size) {
  stopifnot(length(beta) %% block_size == 0L)
  sum(vapply(seq.int(1L, length(beta), by = block_size), function(start) {
    idx <- start:(start + block_size - 1L)
    (1 - rho) * sum(beta[idx]^2) + rho * sum(beta[idx])^2
  }, 0.0))
}

search_block_quadratic <- function(delta, rho, block_size) {
  search_block_variance(delta, rho, block_size)
}

search_hybrid_population <- function(candidate) {
  p <- as.integer(candidate$p)
  q <- as.integer(candidate$block_size)
  n_active_blocks <- as.integer(candidate$active_blocks)
  a <- as.integer(candidate$active_per_block)
  n_conflict <- as.integer(candidate$conflict_blocks)
  rho <- as.numeric(candidate$rho)
  stopifnot(
    p %% q == 0L, a <= q, n_active_blocks <= p / q,
    n_conflict <= n_active_blocks, rho >= 0, rho < 1
  )
  beta <- double(p)
  conflict <- integer()
  for (g in seq_len(n_active_blocks)) {
    start <- (g - 1L) * q + 1L
    idx <- start + seq_len(a) - 1L
    beta[idx] <- 1
    if (g <= n_conflict) {
      beta[idx[a]] <- -as.numeric(candidate$negative_magnitude)
      conflict <- c(conflict, idx[a])
    }
  }
  beta <- beta / sqrt(search_block_variance(beta, rho, q))
  marginal <- double(p)
  for (start in seq.int(1L, p, by = q)) {
    idx <- start:(start + q - 1L)
    marginal[idx] <- (1 - rho) * beta[idx] + rho * sum(beta[idx])
  }
  stopifnot(all(marginal[conflict] > 0), all(beta[conflict] < 0))
  list(
    beta = beta, marginal = marginal, conflict = conflict,
    sigma = 1 / sqrt(as.numeric(candidate$snr))
  )
}

search_dense_population <- function(candidate) {
  p <- as.integer(candidate$p)
  active <- as.integer(candidate$active_per_block)
  n_conflict <- as.integer(candidate$conflict_blocks)
  rho <- as.numeric(candidate$rho)
  stopifnot(active <= p, n_conflict <= active, rho >= 0, rho < 1)
  beta <- double(p)
  beta[seq_len(active)] <- 1
  conflict <- (active - n_conflict + 1L):active
  beta[conflict] <- -as.numeric(candidate$negative_magnitude)
  raw_variance <- (1 - rho) * sum(beta^2) + rho * sum(beta)^2
  beta <- beta / sqrt(raw_variance)
  marginal <- (1 - rho) * beta + rho * sum(beta)
  stopifnot(all(marginal[conflict] > 0), all(beta[conflict] < 0))
  list(
    beta = beta, marginal = marginal, conflict = conflict,
    sigma = 1 / sqrt(as.numeric(candidate$snr))
  )
}

search_zou_population <- function(candidate) {
  p <- as.integer(candidate$p)
  stopifnot(p >= 4L)
  rho1 <- -0.39
  rho2 <- 0.23
  C11 <- matrix(rho1, 3L, 3L)
  diag(C11) <- 1
  C <- rbind(
    cbind(C11, matrix(rho2, 3L, 1L)),
    cbind(matrix(rho2, 1L, 3L), 1)
  )
  Sigma <- diag(p)
  Sigma[1:4, 1:4] <- C
  beta <- double(p)
  beta[1:3] <- as.numeric(candidate$beta_magnitude)
  list(
    beta = beta,
    marginal = drop(Sigma %*% beta),
    conflict = integer(),
    sigma = as.numeric(candidate$sigma), Sigma = Sigma
  )
}

search_population <- function(candidate) {
  if (candidate$family == "hybrid") {
    search_hybrid_population(candidate)
  } else if (candidate$family == "dense") {
    search_dense_population(candidate)
  } else if (candidate$family == "zou") {
    search_zou_population(candidate)
  } else {
    stop("unknown family: ", candidate$family)
  }
}

search_draw_data <- function(candidate, b) {
  pop <- search_population(candidate)
  n <- as.integer(candidate$n)
  p <- as.integer(candidate$p)
  ## Candidate-specific offsets prevent the same random design from being
  ## reused accidentally while keeping every candidate-replicate reproducible.
  id_code <- sum(utf8ToInt(candidate$id) * seq_along(utf8ToInt(candidate$id)))
  set.seed(21000000L + 10000L * as.integer(b) + id_code)
  if (candidate$family %in% c("hybrid", "dense")) {
    q <- as.integer(candidate$block_size)
    rho <- as.numeric(candidate$rho)
    x <- matrix(rnorm(n * p), n, p)
    shared <- matrix(rnorm(n * (p / q)), n, p / q)
    for (g in seq_len(p / q)) {
      idx <- (g - 1L) * q + seq_len(q)
      x[, idx] <- sqrt(rho) * shared[, g] + sqrt(1 - rho) * x[, idx]
    }
  } else {
    x <- matrix(rnorm(n * p), n, p)
    x[, 1:4] <- x[, 1:4, drop = FALSE] %*% chol(pop$Sigma[1:4, 1:4])
  }
  y <- drop(x %*% pop$beta) + pop$sigma * rnorm(n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  c(pop, list(x = x, y = y, foldid = foldid))
}

search_first_uni <- function(x, y, foldid) {
  drop(cov(x, y)) / apply(x, 2L, var)
}

search_fit_methods <- function(d) {
  p <- ncol(d$x)
  method_names <- c("suni2D", "uniLasso", "adalasso_uni")
  seconds <- setNames(rep(NA_real_, length(method_names)), method_names)
  errors <- setNames(rep(NA_character_, length(method_names)), method_names)
  fits <- list()
  timed <- function(name, expr) {
    t0 <- proc.time()[["elapsed"]]
    ans <- tryCatch(force(expr), error = function(e) {
      errors[[name]] <<- conditionMessage(e)
      list(coef = rep(NA_real_, p + 1L), detail = NULL)
    })
    seconds[[name]] <<- proc.time()[["elapsed"]] - t0
    ans
  }
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(
    fdev = ctrl$fdev, devmax = ctrl$devmax
  ), add = TRUE)

  fits$suni2D <- timed("suni2D", {
    cvfit <- sulnet::cv.suni2D(
      d$x, d$y, foldid = d$foldid, method = "zeta_tau",
      standardize = FALSE, lambda.factor = SULNET_LMR
    )
    list(
      coef = as.numeric(coef(cvfit, s = "cv.min")[[1L]]),
      detail = c(
        matched_suni_diagnostics(cvfit, d$sigma),
        list(univariate = cvfit$suni2D.fit$beta)
      )
    )
  })
  fits$uniLasso <- timed("uniLasso", {
    cvfit <- uniLasso::cv.uniLasso(
      d$x, d$y, foldid = d$foldid, loo = FALSE,
      lambda.min.ratio = GLMNET_LMR_MATCHED
    )
    list(
      coef = as.numeric(coef(cvfit, s = "lambda.min")), detail = NULL
    )
  })
  fits$adalasso_uni <- timed("adalasso_uni", {
    b <- search_first_uni(d$x, d$y, d$foldid)
    afit <- matched_ada_cv(
      d$x, d$y, d$foldid, b, search_first_uni, s = "min"
    )
    list(
      coef = afit$coef, detail = afit[c("lambda", "cvm", "cvsd")]
    )
  })
  fits <- fits[method_names]
  coef <- do.call(cbind, lapply(fits, `[[`, "coef"))
  colnames(coef) <- method_names
  list(coef = coef, details = lapply(fits, `[[`, "detail"),
    seconds = seconds, errors = errors)
}

search_quadratic <- function(delta, candidate, d) {
  if (candidate$family %in% c("hybrid", "dense")) {
    search_block_quadratic(
      delta, as.numeric(candidate$rho), as.integer(candidate$block_size)
    )
  } else {
    drop(crossprod(delta, d$Sigma %*% delta))
  }
}

search_evaluate <- function(coef, candidate, d) {
  criteria <- c(
    "rpe", "rel_sse", "support", "tp", "fp", "tpr", "fpr", "fdp",
    "active_sign", "conflict_recovery", "opposing_nulls"
  )
  out <- matrix(
    NA_real_, nrow = ncol(coef), ncol = length(criteria),
    dimnames = list(colnames(coef), criteria)
  )
  active <- d$beta != 0
  for (j in seq_len(ncol(coef))) {
    if (anyNA(coef[, j])) next
    estimate <- coef[-1L, j]
    selected <- estimate != 0
    tp <- sum(selected & active)
    fp <- sum(selected & !active)
    support <- sum(selected)
    delta <- estimate - d$beta
    out[j, ] <- c(
      rpe = (coef[1L, j]^2 + search_quadratic(delta, candidate, d)) /
        d$sigma^2,
      rel_sse = sum(delta^2) / sum(d$beta^2),
      support = support,
      tp = tp,
      fp = fp,
      tpr = tp / sum(active),
      fpr = fp / sum(!active),
      fdp = if (support) fp / support else 0,
      active_sign = mean(sign(estimate[active]) == sign(d$beta[active])),
      conflict_recovery = if (length(d$conflict)) {
        mean(sign(estimate[d$conflict]) == sign(d$beta[d$conflict]))
      } else {
        NA_real_
      },
      opposing_nulls = sum(
        selected & !active & estimate * d$marginal < 0
      )
    )
  }
  out
}

search_rep_file <- function(out_dir, id, b) {
  file.path(out_dir, "reps", sprintf("%s_b%04d.rds", id, b))
}

search_run_task <- function(task) {
  if (file.exists(task$file)) return("skipped")
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    d <- search_draw_data(task$candidate, task$b)
    warnings <- character()
    fit <- withCallingHandlers(
      search_fit_methods(d),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    criteria <- search_evaluate(fit$coef, task$candidate, d)
    suni_post <- matched_suni_post_diagnostics(
      fit$details$suni2D, fit$coef[-1L, "suni2D"], d$beta, d$conflict
    )
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(list(
      candidate = as.list(task$candidate), b = task$b,
      criteria = criteria, coef = fit$coef,
      marginal = d$marginal, beta = d$beta,
      suni = list(
        diagnostics = c(fit$details$suni2D$vector, suni_post),
        tau_profile = fit$details$suni2D$profile
      ),
      method_seconds = fit$seconds, errors = fit$errors,
      warnings = unique(warnings),
      seconds = proc.time()[["elapsed"]] - t0
    ), tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("%s replicate %d: %s", task$candidate$id, task$b,
      conditionMessage(e))
  })
}

search_mean_se <- function(x) {
  ok <- is.finite(x)
  n <- sum(ok)
  c(
    mean = if (n) mean(x[ok]) else NA_real_,
    se = if (n > 1L) sd(x[ok]) / sqrt(n) else NA_real_, n = n
  )
}

search_summarize <- function(out_dir, candidates) {
  files <- list.files(file.path(out_dir, "reps"), pattern = "[.]rds$",
    full.names = TRUE)
  if (!length(files)) return(invisible(NULL))
  saved <- lapply(files, readRDS)
  method_rows <- list()
  paired_rows <- list()
  tau_rows <- list()
  audit_rows <- list()
  for (candidate in candidates$id) {
    z <- Filter(function(x) identical(x$candidate$id, candidate), saved)
    if (!length(z)) next
    meta <- candidates[candidates$id == candidate, , drop = FALSE]
    rep_ids <- vapply(z, `[[`, 0L, "b")
    audit_rows[[length(audit_rows) + 1L]] <- data.frame(
      id = candidate,
      n_files = length(z),
      n_unique_reps = length(unique(rep_ids)),
      min_rep = min(rep_ids),
      max_rep = max(rep_ids),
      method_error_reps = sum(vapply(
        z, function(x) any(!is.na(x$errors)), FALSE
      )),
      warning_reps = sum(vapply(
        z, function(x) length(x$warnings) > 0L, FALSE
      )),
      incomplete_grid_reps = sum(vapply(z, function(x) {
        x$suni$diagnostics[["computed_fraction"]] < 1
      }, FALSE))
    )
    methods <- rownames(z[[1L]]$criteria)
    criteria <- colnames(z[[1L]]$criteria)
    for (method in methods) for (criterion in criteria) {
      v <- vapply(z, function(x) x$criteria[method, criterion], 0.0)
      s <- search_mean_se(v)
      method_rows[[length(method_rows) + 1L]] <- data.frame(
        id = candidate, method = method, criterion = criterion,
        mean = s["mean"], se = s["se"], n_reps = s["n"]
      )
    }
    for (endpoint in c("adalasso_uni", "uniLasso")) {
      for (criterion in criteria) {
        v <- vapply(z, function(x) {
          x$criteria["suni2D", criterion] - x$criteria[endpoint, criterion]
        }, 0.0)
        s <- search_mean_se(v)
        paired_rows[[length(paired_rows) + 1L]] <- data.frame(
          id = candidate, endpoint = endpoint, criterion = criterion,
          mean_difference = s["mean"], se_difference = s["se"],
          n_reps = s["n"], win_rate = mean(v < 0, na.rm = TRUE)
        )
      }
    }
    diag_names <- names(z[[1L]]$suni$diagnostics)
    tau <- do.call(rbind, lapply(z, function(x) x$suni$diagnostics[diag_names]))
    for (diagnostic in diag_names) {
      s <- search_mean_se(tau[, diagnostic])
      tau_rows[[length(tau_rows) + 1L]] <- data.frame(
        id = candidate, diagnostic = diagnostic,
        mean = s["mean"], se = s["se"], n_reps = s["n"]
      )
    }
  }
  method <- do.call(rbind, method_rows)
  paired <- do.call(rbind, paired_rows)
  tau <- do.call(rbind, tau_rows)
  audit <- do.call(rbind, audit_rows)
  method <- merge(method, candidates, by = "id", all.x = TRUE, sort = FALSE)
  paired <- merge(paired, candidates, by = "id", all.x = TRUE, sort = FALSE)
  tau <- merge(tau, candidates, by = "id", all.x = TRUE, sort = FALSE)
  write.csv(method, file.path(out_dir, "method_summary.csv"), row.names = FALSE)
  write.csv(paired, file.path(out_dir, "paired_summary.csv"), row.names = FALSE)
  write.csv(tau, file.path(out_dir, "tau_summary.csv"), row.names = FALSE)
  write.csv(audit, file.path(out_dir, "audit_summary.csv"), row.names = FALSE)

  rpe <- paired[paired$criterion == "rpe", ]
  wide <- reshape(
    rpe[c("id", "endpoint", "mean_difference", "se_difference", "win_rate")],
    idvar = "id", timevar = "endpoint", direction = "wide"
  )
  tau_strength <- tau[tau$diagnostic == "tau_strength",
    c("id", "mean", "se")]
  names(tau_strength)[-1L] <- c("tau_strength_mean", "tau_strength_se")
  rank <- merge(wide, tau_strength, by = "id", all.x = TRUE, sort = FALSE)
  rank$worst_endpoint_rpe_difference <- pmax(
    rank$mean_difference.adalasso_uni,
    rank$mean_difference.uniLasso
  )
  rank <- rank[order(rank$worst_endpoint_rpe_difference), ]
  write.csv(rank, file.path(out_dir, "candidate_rank.csv"), row.names = FALSE)
  invisible(list(
    method = method, paired = paired, tau = tau, audit = audit, rank = rank
  ))
}

search_main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  phase <- if (length(args) >= 1L) args[1L] else "screen"
  reps <- eval(parse(text = if (length(args) >= 2L) args[2L] else "1:6"))
  ncores <- as.integer(if (length(args) >= 3L) args[3L] else "1")
  requested <- if (length(args) >= 4L && nzchar(args[4L])) {
    strsplit(args[4L], ",", fixed = TRUE)[[1L]]
  } else {
    NULL
  }
  candidates <- search_candidates()
  if (!is.null(requested)) {
    missing <- setdiff(requested, candidates$id)
    if (length(missing)) stop("unknown candidate ids: ", paste(missing,
      collapse = ", "))
    candidates <- candidates[match(requested, candidates$id), , drop = FALSE]
  }
  out_dir <- file.path(SEARCH_DIR, "results", phase)
  dir.create(file.path(out_dir, "reps"), recursive = TRUE,
    showWarnings = FALSE)
  write.csv(candidates, file.path(out_dir, "candidates.csv"), row.names = FALSE)
  versions <- data.frame(
    component = c("R", "sulnet", "glmnet", "uniLasso"),
    version = c(
      paste(R.version$major, R.version$minor, sep = "."),
      as.character(utils::packageVersion("sulnet")),
      as.character(utils::packageVersion("glmnet")),
      as.character(utils::packageVersion("uniLasso"))
    )
  )
  write.csv(versions, file.path(out_dir, "versions.csv"), row.names = FALSE)
  tasks <- unlist(lapply(seq_len(nrow(candidates)), function(i) {
    lapply(reps, function(b) list(
      candidate = candidates[i, , drop = FALSE], b = as.integer(b),
      file = search_rep_file(out_dir, candidates$id[i], b)
    ))
  }), recursive = FALSE)
  tasks <- Filter(function(task) !file.exists(task$file), tasks)
  message(sprintf(
    "%s: %d candidates, %d requested replicates, %d tasks to run",
    phase, nrow(candidates), length(reps), length(tasks)
  ))
  if (length(tasks)) {
    if (ncores <= 1L) {
      status <- lapply(tasks, search_run_task)
    } else {
      cl <- parallel::makeCluster(ncores,
        outfile = file.path(out_dir, "workers.log"))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      root <- normalizePath(getwd(), winslash = "/")
      script <- normalizePath(file.path(SEARCH_DIR,
        "negativity_penalty_search.R"), winslash = "/")
      parallel::clusterCall(cl, function(root, script) {
        setwd(root)
        source(script)
        NULL
      }, root, script)
      status <- parallel::parLapplyLB(cl, tasks, search_run_task)
    }
    status <- unlist(status)
    bad <- status[!status %in% c("ok", "skipped")]
    message(sprintf("finished: %d ok, %d skipped, %d failed",
      sum(status == "ok"), sum(status == "skipped"), length(bad)))
    if (length(bad)) message(paste(bad, collapse = "\n"))
  }
  summary <- search_summarize(out_dir, candidates)
  if (!is.null(summary)) print(summary$rank, row.names = FALSE)
}

if (sys.nframe() == 0L) search_main()
