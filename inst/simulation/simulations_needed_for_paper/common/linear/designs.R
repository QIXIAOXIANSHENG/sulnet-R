## Data generators of the linear paper simulations (Studies 1-5).
##
## Every generator returns one replicate as
##   list(x, y, foldid, truth)
## with truth = list(beta, a0, sigma, quad, test, conflict, marginal, kind):
##   beta      true slopes (length p); a0 the true intercept (0 when the
##             predictors have mean zero)
##   sigma     noise standard deviation
##   quad      function(D) returning diag(D' Sigma D) for a p x K matrix D,
##             Sigma the population covariance of the predictors (NULL when it
##             is unknown, as for the real-row designs)
##   test      list(x, mu): held-out rows and their true conditional means,
##             for finite-test prediction error (NULL if there are none)
##   conflict  signals whose population marginal slope has the wrong sign
##   marginal  population marginal slopes Sigma beta (NULL if unknown)
##
## The archived designs are reproduced exactly, with their original seeds and
## random-number order:
##   matched     inst/simulation/linear_matched_sensitivity/matched_sensitivity_lib.R
##               (draw_design, draw_noise, draw_matched_foldid). The only
##               change is the number of active blocks k (sparsity s = 4k):
##               for k <= 3 the original draws are used unchanged; for k > 3
##               the extra block factors of the clean design are drawn after
##               every original draw, so the baseline k = 3 is identical.
##   linear_tuned models 1-10
##               inst/simulation/linear_tuned/linear_tuned_simulation.R
##               (model_data, rep_data; models 1-5 read the Windows-made data
##               cache that the archived run used, copied to data/).
##   real rows   inst/simulation/sign_prior_robustness/robust_lib.R
##               (setting_data, semi-synthetic branch).
## Study 5 uses the generators of inst/simulation/linear_sign_rashomon, which
## its own code sources (study5_rashomon/linear/rashomon_orig/).

DESIGN_DATA_DIR <- file.path(PAPER_COMMON_DIR, "data")
N_FOLDS <- 10L

## ------------------------------------------------------------ covariance
## quad_blocks(): diag(D' Sigma D) for Sigma = identity except for the given
## blocks: list(idx, rho, type = "eq" | "ar1"), equicorrelated or AR(1).
quad_blocks <- function(blocks) {
  blocks <- lapply(blocks, function(b) {
    if (b$type == "ar1" && is.null(b$S)) {
      b$S <- b$rho^abs(outer(seq_along(b$idx), seq_along(b$idx), "-"))
    }
    b
  })
  function(D) {
    D <- as.matrix(D)
    ans <- colSums(D^2)
    for (b in blocks) {
      Db <- D[b$idx, , drop = FALSE]
      if (b$type == "eq") {
        ans <- ans + b$rho * (colSums(Db)^2 - colSums(Db^2))
      } else {
        ans <- ans + colSums(Db * (b$S %*% Db)) - colSums(Db^2)
      }
    }
    ans
  }
}
quad_dense <- function(S) function(D) {
  D <- as.matrix(D)
  colSums(D * (S %*% D))
}
## Sigma %*% beta under the block representation
marginal_blocks <- function(beta, blocks) {
  out <- beta
  for (b in blocks) {
    if (b$type == "eq") {
      out[b$idx] <- (1 - b$rho) * beta[b$idx] + b$rho * sum(beta[b$idx])
    } else {
      S <- b$rho^abs(outer(seq_along(b$idx), seq_along(b$idx), "-"))
      out[b$idx] <- drop(S %*% beta[b$idx])
    }
  }
  out
}
conflict_of <- function(beta, marginal) {
  which(beta != 0 & sign(marginal) != sign(beta))
}

## ===================================================================
## Matched block designs (B4-B6, Study 2, Studies 3-4)
## ===================================================================
MATCHED_N_MAX <- 800L
MATCHED_P_MAX <- 2000L
MATCHED_RHO <- 0.5
MATCHED_BLOCK <- 4L          # signals per active block
MATCHED_CORR_BLOCK <- 10L    # block size of the correlated-null design
MATCHED_BASE_BLOCKS <- 3L    # active blocks of the archived study (s = 12)
MATCHED_PATTERNS <- list(
  positive = c(1, 1, 1, 1),
  aligned = c(1, 1, -1, -1),
  conflict = c(1, 1, 1, -1)
)

matched_active <- function(covariance, k) {
  if (covariance == "clean") {
    seq_len(k * MATCHED_BLOCK)
  } else if (covariance == "correlated") {
    unlist(lapply(seq_len(k) - 1L, function(g) {
      g * MATCHED_CORR_BLOCK + seq_len(MATCHED_BLOCK)
    }), use.names = FALSE)
  } else {
    stop("unknown covariance design: ", covariance)
  }
}

matched_blocks <- function(covariance, p, k) {
  if (covariance == "clean") {
    lapply(seq_len(k) - 1L, function(g) {
      list(idx = g * MATCHED_BLOCK + seq_len(MATCHED_BLOCK), rho = MATCHED_RHO,
        type = "eq")
    })
  } else {
    stopifnot(p %% MATCHED_CORR_BLOCK == 0L)
    lapply(seq_len(p / MATCHED_CORR_BLOCK) - 1L, function(g) {
      list(idx = g * MATCHED_CORR_BLOCK + seq_len(MATCHED_CORR_BLOCK),
        rho = MATCHED_RHO, type = "eq")
    })
  }
}

## Archived draw_design() with k active blocks. Clean design: the three
## original block factors, then the idiosyncratic entries, then (k > 3 only)
## the extra block factors. Correlated design: unchanged (it already draws a
## factor for every block of ten).
matched_x <- function(covariance, b, n, p, k = MATCHED_BASE_BLOCKS) {
  stopifnot(n <= MATCHED_N_MAX, p <= MATCHED_P_MAX, p %% 10L == 0L)
  stopifnot(max(matched_active(covariance, k)) <= p)
  seed_offset <- if (covariance == "clean") 11000000L else 12000000L
  set.seed(seed_offset + as.integer(b))
  N <- MATCHED_N_MAX
  if (covariance == "clean") {
    shared <- matrix(rnorm(N * MATCHED_BASE_BLOCKS), N, MATCHED_BASE_BLOCKS)
    z <- matrix(rnorm(N * p), N, p)
    if (k > MATCHED_BASE_BLOCKS) {
      extra <- k - MATCHED_BASE_BLOCKS
      shared <- cbind(shared, matrix(rnorm(N * extra), N, extra))
    }
    for (g in seq_len(k) - 1L) {
      idx <- g * MATCHED_BLOCK + seq_len(MATCHED_BLOCK)
      z[, idx] <- sqrt(MATCHED_RHO) * shared[, g + 1L] +
        sqrt(1 - MATCHED_RHO) * z[, idx]
    }
  } else if (covariance == "correlated") {
    nblocks_max <- MATCHED_P_MAX / MATCHED_CORR_BLOCK
    shared <- matrix(rnorm(N * nblocks_max), N, nblocks_max)
    z <- matrix(rnorm(N * p), N, p)
    for (g in 0:(p / MATCHED_CORR_BLOCK - 1L)) {
      idx <- g * MATCHED_CORR_BLOCK + seq_len(MATCHED_CORR_BLOCK)
      z[, idx] <- sqrt(MATCHED_RHO) * shared[, g + 1L] +
        sqrt(1 - MATCHED_RHO) * z[, idx]
    }
  } else {
    stop("unknown covariance design: ", covariance)
  }
  z[seq_len(n), , drop = FALSE]
}

matched_noise <- function(b, n) {
  set.seed(13000000L + as.integer(b))
  rnorm(MATCHED_N_MAX)[seq_len(n)]
}

matched_foldid <- function(b, n) {
  set.seed(14000000L + 1000L * as.integer(b) + as.integer(n))
  sample(rep(seq_len(N_FOLDS), length.out = n))
}

## Population coefficients scaled to unit signal variance gamma' Sigma gamma = 1
matched_beta <- function(covariance, pattern, p, k = MATCHED_BASE_BLOCKS) {
  pat <- MATCHED_PATTERNS[[pattern]]
  if (is.null(pat)) stop("unknown coefficient pattern: ", pattern)
  idx <- matched_active(covariance, k)
  b <- double(p)
  b[idx] <- rep(pat, k)
  raw_var <- k * ((1 - MATCHED_RHO) * sum(pat^2) + MATCHED_RHO * sum(pat)^2)
  b / sqrt(raw_var)
}

## setting: list or one-row data frame with covariance, pattern, n, p, snr, k
matched_data <- function(setting, b) {
  covariance <- as.character(setting$covariance)
  pattern <- as.character(setting$pattern)
  n <- as.integer(setting$n)
  p <- as.integer(setting$p)
  snr <- as.numeric(setting$snr)
  k <- if (is.null(setting$k)) MATCHED_BASE_BLOCKS else as.integer(setting$k)
  x <- matched_x(covariance, b, n, p, k)
  beta <- matched_beta(covariance, pattern, p, k)
  blocks <- matched_blocks(covariance, p, k)
  marginal <- marginal_blocks(beta, blocks)
  sigma <- 1 / sqrt(snr)
  y <- drop(x %*% beta) + sigma * matched_noise(b, n)
  list(
    x = x, y = y, foldid = matched_foldid(b, n),
    truth = list(beta = beta, a0 = 0, sigma = sigma, quad = quad_blocks(blocks),
      test = NULL, conflict = conflict_of(beta, marginal), marginal = marginal,
      kind = "population")
  )
}

## Archived setting id (s = 12) and the new ids of the sparsity sweep
matched_id <- function(covariance, pattern, n, p, snr, k = MATCHED_BASE_BLOCKS) {
  fmt <- function(v) {
    out <- sub("[.]$", "", sub("0+$", "", sprintf("%.4f", v)))
    gsub("[.]", "p", out)
  }
  id <- sprintf("%s_%s_n%d_p%d_snr%s", covariance, pattern, as.integer(n),
    as.integer(p), fmt(snr))
  ifelse(k == MATCHED_BASE_BLOCKS, id, sprintf("%s_s%d", id, MATCHED_BLOCK * k))
}

## ===================================================================
## B1: independent Gaussian predictors, heterogeneous random coefficients
## ===================================================================
## n = 200, p = 500, s = 12, SNR 3. In every replicate: x, then the 12 nonzero
## magnitudes U(0.5, 1.5) and signs (+/-1 with equal probability) of
## predictors 1-12, then the noise and the folds. gamma' gamma = 1.
b1_data <- function(setting, b) {
  n <- setting$n
  p <- setting$p
  s <- setting$s
  set.seed(21000000L + as.integer(b))
  x <- matrix(rnorm(n * p), n, p)
  mag <- runif(s, 0.5, 1.5)
  sgn <- sample(c(-1, 1), s, replace = TRUE)
  beta <- c(mag * sgn, double(p - s))
  beta <- beta / sqrt(sum(beta^2))
  sigma <- 1 / sqrt(setting$snr)
  y <- drop(x %*% beta) + sigma * rnorm(n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  list(x = x, y = y, foldid = foldid,
    truth = list(beta = beta, a0 = 0, sigma = sigma, quad = quad_blocks(list()),
      test = NULL, conflict = integer(), marginal = beta, kind = "population"))
}

## ===================================================================
## B2: modified linear_tuned model 1
## ===================================================================
## n = 100, p = 200; predictors 1-15 (signals) and 16-200 (nulls) are two
## independent AR(1) blocks with rho = 0.5; coefficients 5 x 2.5, 5 x 1.5,
## 5 x 0.5, scaled to unit signal variance; SNR 3. x is redrawn in every
## replicate (gen_x of sign_prior_robustness/robust_lib.R), then the noise and
## the folds.
gen_x_blocks <- function(n, p, blocks) {
  x <- matrix(rnorm(n * p), n, p)
  for (b in blocks) {
    if (b$type == "eq") {
      f <- rnorm(n)
      x[, b$idx] <- sqrt(b$rho) * f + sqrt(1 - b$rho) * x[, b$idx]
    } else {
      s <- sqrt(1 - b$rho^2)
      for (t in seq_along(b$idx)[-1L]) {
        x[, b$idx[t]] <- b$rho * x[, b$idx[t - 1L]] + s * x[, b$idx[t]]
      }
    }
  }
  x
}
b2_data <- function(setting, b) {
  n <- setting$n
  p <- setting$p
  blocks <- list(list(idx = 1:15, rho = 0.5, type = "ar1"),
    list(idx = 16:p, rho = 0.5, type = "ar1"))
  quad <- quad_blocks(blocks)
  beta <- c(rep(2.5, 5), rep(1.5, 5), rep(0.5, 5), double(p - 15))
  beta <- beta / sqrt(quad(matrix(beta)))
  sigma <- 1 / sqrt(setting$snr)
  set.seed(22000000L + as.integer(b))
  x <- gen_x_blocks(n, p, blocks)
  y <- drop(x %*% beta) + sigma * rnorm(n)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = n))
  marginal <- marginal_blocks(beta, blocks)
  list(x = x, y = y, foldid = foldid,
    truth = list(beta = beta, a0 = 0, sigma = sigma, quad = quad,
      test = NULL, conflict = conflict_of(beta, marginal), marginal = marginal,
      kind = "population"))
}

## ===================================================================
## linear_tuned models 1-10 (B3 = model 5, B7 = model 10, supplement)
## ===================================================================
## Copied from inst/simulation/binomial_simulation_setup.R (used by models
## 7-10 for x, xtest and the coefficients; the binomial responses it draws are
## discarded but keep the random-number order).
simulate_binomial <- function(n = 200L, p = 1000L,
                              beta_active = rep(c(1, -1), 5),
                              active = seq_along(beta_active),
                              design = c("ar1", "independent", "equicor", "block"),
                              rho = 0.5, block_size = 20L,
                              intercept = 0, prevalence = NULL,
                              signal_sd = NULL, trials = 1L,
                              n_test = 2000L, seed = NULL) {
  design <- match.arg(design)
  if (!is.null(seed)) set.seed(seed)
  beta <- numeric(p)
  beta[active] <- beta_active
  if (length(active)) {
    sigma <- switch(design,
      independent = diag(length(active)),
      ar1 = rho ^ abs(outer(active, active, "-")),
      equicor = matrix(rho, length(active), length(active)),
      block = rho * outer((active - 1L) %/% block_size,
                          (active - 1L) %/% block_size, "=="))
    diag(sigma) <- 1
    variance <- drop(crossprod(beta_active, sigma %*% beta_active))
  } else {
    variance <- 0
  }
  if (!is.null(signal_sd)) {
    beta <- beta * signal_sd / sqrt(variance)
    variance <- signal_sd ^ 2
  }
  if (!is.null(prevalence)) stop("prevalence is not used by the linear models")
  draw_x <- function(m) {
    x <- matrix(rnorm(m * p), nrow = m, ncol = p)
    if (design == "ar1" && p > 1L) {
      for (j in 2:p) x[, j] <- rho * x[, j - 1L] + sqrt(1 - rho^2) * x[, j]
    } else if (design == "equicor") {
      x <- sqrt(1 - rho) * x + sqrt(rho) * rnorm(m)
    } else if (design == "block") {
      for (start in seq.int(1L, p, by = block_size)) {
        idx <- seq.int(start, min(start + block_size - 1L, p))
        x[, idx] <- sqrt(1 - rho) * x[, idx, drop = FALSE] + sqrt(rho) * rnorm(m)
      }
    }
    x
  }
  draw_data <- function(m) {
    x <- draw_x(m)
    eta <- as.vector(intercept + x %*% beta)
    prob <- plogis(eta)
    y <- rbinom(m, size = trials, prob = prob)
    list(x = x, y = y, prob = prob, eta = eta)
  }
  train <- draw_data(n)
  test <- if (n_test > 0L) draw_data(n_test) else NULL
  list(train = train, test = test, beta = beta, intercept = intercept,
       support = which(beta != 0),
       settings = list(n = n, p = p, design = design, rho = rho,
                       block_size = block_size, trials = trials,
                       signal_sd = sqrt(variance), prevalence = prevalence))
}

LT_CONFLICT <- list(
  "7" = list(design = "block", rho = 0.5, block_size = 10L,
    beta = rep(c(1, 1, 1, -1), 3), active = c(1:4, 11:14, 21:24)),
  "8" = list(design = "block", rho = 0.7, block_size = 10L,
    beta = rep(c(1, 1, 1, -1.5), 3), active = c(1:4, 11:14, 21:24)),
  "9" = list(design = "block", rho = 0.8, block_size = 10L,
    beta = rep(c(2, 2, -2), 3), active = c(1:3, 11:13, 21:23)),
  "10" = list(design = "ar1", rho = 0.8, block_size = 10L,
    beta = rep(c(1, 1, 1, -1.5), 3), active = c(1:4, 101:104, 201:204))
)
LT_CONFLICT_SNR <- 3

## Population covariance of linear_tuned model k, as a quad function and the
## marginal slopes Sigma beta.
lt_population <- function(k, p) {
  ar1 <- function(m, rho) rho^abs(outer(seq_len(m), seq_len(m), "-"))
  if (k %in% 1:2) {
    rho <- c(0.5, 0.95)[k]
    blocks <- list(list(idx = 1:15, rho = rho, type = "ar1"),
      list(idx = 16:p, rho = rho, type = "ar1"))
    return(list(quad = quad_blocks(blocks),
      marg = function(beta) marginal_blocks(beta, blocks)))
  }
  if (k == 3) {
    S <- diag(p)
    for (g in 0:2) {
      idx <- 5L * g + 1:5
      S[idx, idx] <- 1
      diag(S)[idx] <- 1.01
    }
    return(list(quad = quad_dense(S), marg = function(beta) drop(S %*% beta)))
  }
  if (k == 4) {
    blocks <- list(list(idx = seq_len(p), rho = 0.5, type = "eq"))
    return(list(quad = quad_blocks(blocks),
      marg = function(beta) marginal_blocks(beta, blocks)))
  }
  if (k == 5) {
    S <- ar1(p, 0.8)
    return(list(quad = quad_dense(S), marg = function(beta) drop(S %*% beta)))
  }
  if (k == 6) {
    blocks <- lapply(0:2, function(g) list(idx = 4L * g + 1:4, rho = 0.5, type = "eq"))
    return(list(quad = quad_blocks(blocks),
      marg = function(beta) marginal_blocks(beta, blocks)))
  }
  m <- LT_CONFLICT[[as.character(k)]]
  if (m$design == "block") {
    blocks <- lapply(seq.int(1L, p, by = m$block_size), function(start) {
      list(idx = seq.int(start, min(start + m$block_size - 1L, p)), rho = m$rho,
        type = "eq")
    })
    return(list(quad = quad_blocks(blocks),
      marg = function(beta) marginal_blocks(beta, blocks)))
  }
  S <- ar1(p, m$rho)
  list(quad = quad_dense(S), marg = function(beta) drop(S %*% beta))
}

## Models 1-5: the archived data cache (made on Windows with R 4.5.0;
## MASS::mvrnorm can differ between platforms), list(shared, reps).
LT_CACHE <- new.env()
lt_cache <- function(k) {
  key <- as.character(k)
  if (is.null(LT_CACHE[[key]])) {
    f <- file.path(DESIGN_DATA_DIR, sprintf("linear_tuned_m%d.rds", k))
    if (!file.exists(f)) stop("missing data cache ", f)
    LT_CACHE[[key]] <- readRDS(f)
  }
  LT_CACHE[[key]]
}

lt_draw_foldid <- function(n) sample(rep(seq_len(N_FOLDS), length.out = n))

## rep_data() of linear_tuned_simulation.R for models 6-10 (models 5 and
## below come from the cache)
lt_rep_data <- function(k, b) {
  if (k == 6) {
    n <- 200; ntest <- 100; p <- 500; rho <- 0.5; sigma <- 2
    gen <- function(m) {
      z <- matrix(rnorm(m * p), m)
      for (g in 0:2) {
        idx <- 4 * g + 1:4
        z[, idx] <- sqrt(rho) * rnorm(m) + sqrt(1 - rho) * z[, idx]
      }
      z
    }
    gamma <- c(rep(c(1, 1, 1, -1), 3), rep(0, p - 12))
    set.seed(b)
    x <- gen(n)
    xtest <- gen(ntest)
    y <- drop(x %*% gamma) + sigma * rnorm(n)
    return(list(x = x, xtest = xtest, y = y, gamma = gamma, sigma = sigma,
      foldid = lt_draw_foldid(n)))
  }
  if (as.character(k) %in% names(LT_CONFLICT)) {
    m <- LT_CONFLICT[[as.character(k)]]
    d <- simulate_binomial(n = 400, p = 1000, beta_active = m$beta,
      active = m$active, design = m$design, rho = m$rho,
      block_size = m$block_size, n_test = 100, seed = b)
    sigma <- d$settings$signal_sd / sqrt(LT_CONFLICT_SNR)
    y <- drop(d$train$x %*% d$beta) + sigma * rnorm(400)
    return(list(x = d$train$x, xtest = d$test$x, y = y, gamma = d$beta,
      sigma = sigma, foldid = lt_draw_foldid(400)))
  }
  stop("lt_rep_data() covers models 6-10")
}

## One replicate of linear_tuned model k (b = 1..200 for models 1-5)
lt_data <- function(setting, b) {
  k <- as.integer(setting$model)
  d <- if (k <= 5) {
    cache <- lt_cache(k)
    if (b > length(cache$reps)) stop("model ", k, " has only ", length(cache$reps),
      " cached replicates")
    c(cache$reps[[b]], cache$shared)
  } else {
    lt_rep_data(k, b)
  }
  p <- ncol(d$x)
  pop <- lt_population(k, p)
  beta <- as.numeric(d$gamma)
  marginal <- pop$marg(beta)
  list(x = d$x, y = as.numeric(d$y), foldid = d$foldid,
    truth = list(beta = beta, a0 = 0, sigma = as.numeric(d$sigma), quad = pop$quad,
      test = list(x = d$xtest, mu = drop(d$xtest %*% beta)),
      conflict = conflict_of(beta, marginal), marginal = marginal,
      kind = "population"))
}

## ===================================================================
## Real-row semi-synthetic designs (BostonHousing2, CPS1985)
## ===================================================================
## setting_data() of sign_prior_robustness/robust_lib.R: a random half of the
## real rows trains (set.seed(seed + rep)), y = mu + sigma * N(0, 1) on them,
## then the folds; the other half is the test set scored against the true
## mean. Seeds: BostonHousing2 91e6, CPS1985 92e6 (the robustness study).
REAL_DESIGNS <- NULL
real_designs <- function() {
  if (is.null(REAL_DESIGNS)) {
    REAL_DESIGNS <<- readRDS(file.path(DESIGN_DATA_DIR, "real_designs.rds"))
  }
  REAL_DESIGNS
}
real_data <- function(setting, rep) {
  dat <- real_designs()[[setting$dataset]]
  X <- dat$x
  N <- nrow(X)
  set.seed(setting$seed + rep)
  ntr <- N %/% 2L
  train <- sort(sample.int(N, ntr))
  test <- setdiff(seq_len(N), train)
  mu <- dat$a + drop(X %*% dat$beta)
  y <- mu[train] + dat$sigma * rnorm(ntr)
  foldid <- sample(rep(seq_len(N_FOLDS), length.out = ntr))
  x <- X[train, , drop = FALSE]
  if (any(apply(x, 2L, function(v) all(v == v[1L])))) stop("constant training column")
  ## sample marginal slopes of the whole observed design (for the conflict
  ## count); the population of the real rows is their empirical distribution
  Xc <- scale(X, scale = FALSE)
  marginal <- drop(crossprod(Xc, Xc %*% dat$beta)) / (N - 1)
  list(x = x, y = y, foldid = foldid,
    truth = list(beta = dat$beta, a0 = dat$a, sigma = dat$sigma, quad = NULL,
      test = list(x = X[test, , drop = FALSE], mu = mu[test]),
      conflict = conflict_of(dat$beta, marginal), marginal = marginal,
      kind = "test", theory_prior = dat$theory_prior))
}
