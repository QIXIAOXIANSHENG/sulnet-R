## Linear models 1-10 with the methods of fit_methods_tuned.R (rerun of
## 2026-12-10 with sulnet 0.5.1): suni2D zeta_tau with standardize = FALSE and
## the priors NULL (univariate), "lasso", "ridge" and "enet"; uniLasso with
## and without LOO; the honest-CV adaptive lassos; asymLASSO; the lasso.
## See README.md. Tables: linear_tuned_tables.R.
##
## Usage, from the package root (the folder that contains inst/):
##   Rscript inst/simulation/linear_tuned/linear_tuned_simulation.R \
##     [models] [reps] [ncores] [out_dir] [stale_hours]
## Defaults: models = 1:10, reps = 1:200, ncores = 1,
##   out_dir = inst/simulation/linear_tuned, stale_hours = 24.
## Example, models 6 and 7 with replicates 1-10 on 8 cores:
##   Rscript <this file> 6:7 1:10 8
##
## Models 1-5 use the data, replicate responses and CV folds of
## "linear simulation.R" and inst/simulation/linear_fixed (same draws, same
## order, same seeds). Their covariates come from MASS::mvrnorm, whose
## eigendecomposition can differ between platforms, so they are generated
## once and cached in <out_dir>/data/m<k>.rds; the cache shipped to Argon was
## made on Windows (R 4.5.0), the platform of the earlier runs. Models 6-10
## draw only rnorm() and are generated per replicate: model 6 is a small
## block design, models 7-10 have the covariates and coefficients of the
## binomial sign-conflict models 7-10 (inst/simulation/binomial_sign_conflict,
## simulate_binomial(seed = b)) with a Gaussian response, SNR = 3.
## The fits draw no random numbers.
##
## Each replicate is saved as <out_dir>/reps/m<k>_b<bbb>.rds (via a temporary
## file and a rename). A replicate is claimed through an atomic lock
## directory <file>.lock first, so any number of jobs can share the work and a
## killed job loses only its running replicates: a claim is taken over when
## it belongs to an earlier run of the same SGE job (rescheduled after
## eviction) or is older than stale_hours. Existing replicates are skipped,
## so a rerun with the same arguments resumes. ncores > 1 uses mclapply on
## Unix and a PSOCK cluster on Windows.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
models <- eval(parse(text = arg(1, "1:10")))
reps <- eval(parse(text = arg(2, "1:200")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, "inst/simulation/linear_tuned")
stale_hours <- as.numeric(arg(5, "24"))
sim_dir <- "inst/simulation"
code_files <- file.path(sim_dir, c("compare_linear.R",
  "linear_tuned/fit_methods_tuned.R", "binomial_simulation_setup.R"))
B_MAX <- 200L  # models 1-4 draw replicates 1..B_MAX in order

suppressPackageStartupMessages({
  library(MASS)
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
for (f in code_files) source(f)
rep_dir <- file.path(out_dir, "reps")
data_dir <- file.path(out_dir, "data")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", find.package("sulnet"), "; glmnet ",
  packageVersion("glmnet"), "; uniLasso ", packageVersion("uniLasso"), "; ",
  R.version.string)

## ---------------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------------
draw_foldid <- function(n, nfolds = 10L) {
  sample(rep(seq_len(nfolds), length.out = n))
}

## Models 1-4 (fixed x): model_data(k, B) makes the draws of
## "linear simulation.R" in their order there and returns
##   shared  data common to all replicates of model k
##   reps    one list per replicate b = 1..B with the rest of
##           x, y, gamma, sigma, xtest, foldid
## Models 1-3: replicate 1 is the y drawn with x, replicates 2..B redraw
## y = x gamma + sigma eps, as in run_simulation().
fixed_x_reps <- function(x, y, gamma, sigma, B) {
  mu <- drop(x %*% gamma)
  lapply(seq_len(B), function(b) {
    yb <- if (b == 1L) drop(y) else mu + sigma * rnorm(nrow(x))
    list(y = yb, foldid = draw_foldid(nrow(x)))
  })
}

model_data <- function(k, B) {
  if (k %in% 1:2) {
    set.seed(k)
    p <- 200; p_true <- 15; sigma <- 1.5; n <- 100; ntest <- 30
    rho <- c(0.5, 0.95)[k]
    C <- rho^abs(outer(1:p, 1:p, "-"))
    C[(p_true + 1):p, 1:p_true] <- 0
    C[1:p_true, (p_true + 1):p] <- 0
    gamma <- c(rep(2.5, 5), rep(1.5, 5), rep(0.5, 5), rep(0, p - p_true))
    x <- mvrnorm(n, rep(0, p), Sigma = C)
    xtest <- mvrnorm(ntest, rep(0, p), Sigma = C)
    y <- drop(x %*% gamma) + sigma * rnorm(n)
    return(list(
      shared = list(x = x, xtest = xtest, gamma = gamma, sigma = sigma),
      reps = fixed_x_reps(x, y, gamma, sigma, B)
    ))
  }
  if (k == 3) {
    set.seed(3)
    p <- 200; p_true <- 15; sigma <- 1.5; n <- 100; ntest <- 30
    z1 <- rnorm(n); z2 <- rnorm(n); z3 <- rnorm(n)
    x1 <- z1 + matrix(rnorm(n * 5, 0, 0.1), n, 5)
    x2 <- z2 + matrix(rnorm(n * 5, 0, 0.1), n, 5)
    x3 <- z3 + matrix(rnorm(n * 5, 0, 0.1), n, 5)
    x4 <- matrix(rnorm(n * (p - 15)), n, p - 15)
    x <- cbind(x1, x2, x3, x4)
    z1test <- rnorm(ntest); z2test <- rnorm(ntest); z3test <- rnorm(ntest)
    x1test <- z1test + matrix(rnorm(ntest * 5, 0, 0.1), ntest, 5)
    x2test <- z2test + matrix(rnorm(ntest * 5, 0, 0.1), ntest, 5)
    x3test <- z3test + matrix(rnorm(ntest * 5, 0, 0.1), ntest, 5)
    x4test <- matrix(rnorm(ntest * (p - 15)), ntest, p - 15)
    xtest <- cbind(x1test, x2test, x3test, x4test)
    gamma <- c(rep(1.5, p_true), rep(0, p - p_true))
    y <- drop(x %*% gamma) + sigma * rnorm(n)
    return(list(
      shared = list(x = x, xtest = xtest, gamma = gamma, sigma = sigma),
      reps = fixed_x_reps(x, y, gamma, sigma, B)
    ))
  }
  if (k == 4) {
    ## fixed x; each replicate draws new coefficients and a new y
    set.seed(4)
    n <- 300; ntest <- 100; p <- 1000; rho <- 0.5; p_true <- 30; sigma <- 0.1
    Sigma <- matrix(rho, nrow = p, ncol = p)
    diag(Sigma) <- 1
    x <- mvrnorm(n = n, mu = rep(0, p), Sigma = Sigma)
    xtest <- mvrnorm(n = ntest, mu = rep(0, p), Sigma = Sigma)
    reps <- lapply(seq_len(B), function(b) {
      gamma <- c(runif(p_true), rep(0, p - p_true))
      y <- drop(x %*% gamma + rnorm(n, 0, sigma))
      list(y = y, gamma = gamma, foldid = draw_foldid(n))
    })
    return(list(shared = list(x = x, xtest = xtest, sigma = sigma),
      reps = reps))
  }
  stop("model_data() covers models 1-4; use rep_data() for model ", k)
}

## Models 5-10: every replicate depends only on its seed b. rep_data(k, b)
## returns x, y, gamma, sigma, xtest, foldid.
## Models 7-10: the binomial sign-conflict models of
## inst/simulation/binomial_sign_conflict (same simulate_binomial() call, so
## the same x, xtest and coefficients for seed b), with y = x gamma + sigma eps
## drawn after the binomial draws and sigma = sd(x'gamma) / sqrt(3).
conflict_defs <- list(
  ## blocks of 10, rho 0.5; (1, 1, 1, -1) in blocks 1-3: conflict slope +0.5
  "7" = list(design = "block", rho = 0.5, block_size = 10L,
    beta = rep(c(1, 1, 1, -1), 3), active = c(1:4, 11:14, 21:24)),
  ## blocks of 10, rho 0.7; (1, 1, 1, -1.5) in blocks 1-3: conflict slope +0.6
  "8" = list(design = "block", rho = 0.7, block_size = 10L,
    beta = rep(c(1, 1, 1, -1.5), 3), active = c(1:4, 11:14, 21:24)),
  ## blocks of 10, rho 0.8; (2, 2, -2) in blocks 1-3: conflict slope +1.2
  "9" = list(design = "block", rho = 0.8, block_size = 10L,
    beta = rep(c(2, 2, -2), 3), active = c(1:3, 11:13, 21:23)),
  ## AR(1) rho 0.8; (1, 1, 1, -1.5) at x1-x4, x101-x104, x201-x204: slope +0.45
  "10" = list(design = "ar1", rho = 0.8, block_size = 10L,
    beta = rep(c(1, 1, 1, -1.5), 3), active = c(1:4, 101:104, 201:204))
)
CONFLICT_SNR <- 3

rep_data <- function(k, b) {
  if (k == 5) {
    ## uniLasso home court: new x, coefficients and y for seed b
    n <- 100; ntest <- 100; p <- 30; rho <- 0.8; sparsity <- 0.2
    Sigma <- outer(1:p, 1:p, function(i, j) rho^abs(i - j))
    set.seed(b)
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    xtest <- mvrnorm(ntest, mu = rep(0, p), Sigma = Sigma)
    gamma <- rep(0, p)
    nonzero_idx <- sample(1:p, size = floor(sparsity * p))
    gamma[nonzero_idx] <- runif(length(nonzero_idx), min = 0.5, max = 1)
    z_prime <- rnorm(n)
    sigma_prime <- sqrt(var(X %*% gamma))
    y_prime <- X %*% gamma + sigma_prime[1, 1] * z_prime
    gamma_uni <- uniFit(X, y_prime)$beta
    z <- rnorm(n)
    gamma_effective <- gamma_uni * gamma
    sigma <- sqrt(var(X %*% gamma_effective))[1, 1]
    y <- drop(X %*% gamma_effective + sigma * z)
    return(list(x = X, xtest = xtest, y = y, gamma = gamma_effective,
      sigma = sigma, foldid = draw_foldid(n)))
  }
  if (k == 6) {
    ## 3 blocks of 4 equicorrelated (rho 0.5) signals (1, 1, 1, -1), the other
    ## 488 covariates independent: the -1 has univariate slope +0.5.
    ## var(x'gamma) = 12, sigma = 2 (SNR 3).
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
      foldid = draw_foldid(n)))
  }
  if (as.character(k) %in% names(conflict_defs)) {
    m <- conflict_defs[[as.character(k)]]
    d <- simulate_binomial(n = 400, p = 1000, beta_active = m$beta,
      active = m$active, design = m$design, rho = m$rho,
      block_size = m$block_size, n_test = 100, seed = b)
    sigma <- d$settings$signal_sd / sqrt(CONFLICT_SNR)
    y <- drop(d$train$x %*% d$beta) + sigma * rnorm(400)
    return(list(x = d$train$x, xtest = d$test$x, y = y, gamma = d$beta,
      sigma = sigma, foldid = draw_foldid(400)))
  }
  stop("unknown model ", k)
}

## Models 1-5: list(shared, reps) for replicates 1..B_MAX, read from the cache
## <data_dir>/m<k>.rds or generated and written there.
cached_model_data <- function(k) {
  file <- file.path(data_dir, sprintf("m%d.rds", k))
  if (file.exists(file)) return(readRDS(file))
  message("model ", k, ": generating the data cache ", file)
  d <- if (k <= 4) {
    model_data(k, B_MAX)
  } else {
    list(shared = list(), reps = lapply(seq_len(B_MAX), rep_data, k = k))
  }
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- sprintf("%s.tmp%d", file, Sys.getpid())
  saveRDS(d, tmp)
  file.rename(tmp, file)
  d
}

## ---------------------------------------------------------------------------
## One replicate: claim, fit, score, save. Returns "ok", "skipped" or an
## error message.
## ---------------------------------------------------------------------------
rep_file <- function(k, b) file.path(rep_dir, sprintf("m%d_b%03d.rds", k, b))

claim_file <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id &&
      sub(":.*", "", owner) == run$job && !startsWith(run$job, "local")
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  } else if (file.exists(file)) {
    ## saved, and its lock released, between the first check and
    ## dir.create (on Argon's NFS, attribute caching widens that window: 6
    ## of 2000 replicates were fitted twice before this check was added)
    unlink(lock, recursive = TRUE)
    return(FALSE)
  }
  writeLines(run$id, owner_file)
  TRUE
}

run_rep <- function(task, shared, run, stale_hours) {
  if (!claim_file(task$file, run, stale_hours)) return("skipped")
  on.exit(unlink(paste0(task$file, ".lock"), recursive = TRUE), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    d <- if (is.null(task$data)) rep_data(task$k, task$b) else c(task$data, shared)
    fit <- fit_methods_tuned(d$x, d$y, d$xtest, d$foldid, s = "min")
    crit <- eval_criteria(fit$coef, fit$pred, d$gamma,
      drop(d$xtest %*% d$gamma), d$sigma)
    res <- list(crit = crit, tuning = fit$tuning, warnings = fit$warnings,
      method_seconds = fit$seconds, seconds = proc.time()[["elapsed"]] - t0,
      node = Sys.info()[["nodename"]], run = run$id)
    tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
    saveRDS(res, tmp)
    if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("model %d replicate %d: %s", task$k, task$b, conditionMessage(e))
  })
}

## ---------------------------------------------------------------------------
## Run: replicates of the slowest models first (median seconds per replicate
## of the 2026-11-13 run), so the long ones do not straggle at the end.
## ---------------------------------------------------------------------------
cost <- c(30, 36, 64, 181, 22, 126, 622, 860, 903, 944)
tasks <- expand.grid(b = reps, k = models)
tasks <- tasks[order(-cost[tasks$k], tasks$k, tasks$b), ]
tasks <- tasks[!file.exists(rep_file(tasks$k, tasks$b)), , drop = FALSE]
message(nrow(tasks), " replicates to run on ", ncores, " cores")

data_cache <- list()
for (k in intersect(unique(tasks$k), 1:5)) {
  data_cache[[as.character(k)]] <- cached_model_data(k)
}
task_list <- lapply(seq_len(nrow(tasks)), function(i) {
  k <- tasks$k[i]
  b <- tasks$b[i]
  dk <- data_cache[[as.character(k)]]
  list(k = k, b = b, file = rep_file(k, b), data = if (!is.null(dk)) dk$reps[[b]])
})
shared_of <- function(task) {
  dk <- data_cache[[as.character(task$k)]]
  if (is.null(dk)) list() else dk$shared
}

t0 <- Sys.time()
one <- function(task) run_rep(task, shared_of(task), run, stale_hours)
status <- if (ncores <= 1L || !length(task_list)) {
  lapply(task_list, one)
} else if (.Platform$OS.type == "unix") {
  parallel::mclapply(task_list, one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  cl <- parallel::makeCluster(ncores,
    outfile = file.path(out_dir, "workers.log"))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(root, code_files) {
    setwd(root)
    suppressPackageStartupMessages({
      library(MASS)
      library(sulnet)
      library(glmnet)
      library(uniLasso)
    })
    for (f in code_files) source(f)
    NULL
  }, getwd(), code_files)
  parallel::clusterExport(cl, c("run_rep", "claim_file", "rep_data",
    "draw_foldid", "conflict_defs", "CONFLICT_SNR", "run", "stale_hours"))
  ## shared data travel with each task here
  parallel::parLapplyLB(cl, lapply(task_list, function(tk) {
    c(tk, list(shared = shared_of(tk)))
  }), function(tk) run_rep(tk, tk$shared, run, stale_hours))
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d failed",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
