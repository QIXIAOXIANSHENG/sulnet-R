## Check of suni2D's lasso and enet priors on linear models 1-10: does
## sign.penalty = "prior" (or another handling of the predictors the lasso
## sets to zero) fix their losses in inst/simulation/linear_tuned?
##
## Same data, replicate responses and CV folds as linear_tuned_simulation.R
## (its data functions are reused, not copied). Only the suni2D variants below
## are fitted; the rows of the main run (suni2D_uni, suni2D_lasso, ...) are
## read from ../reps for the comparison (prior_check_summary.R).
##
##   lasso_sp      beta = "lasso", sign.penalty = "prior"
##   enet_sp       beta = "enet",  sign.penalty = "prior"
##   lasso_max     beta = "lasso", prior.anchor = "max"
##   lasso_max_sp  beta = "lasso", prior.anchor = "max", sign.penalty = "prior"
##   lasso_excl    beta = "lasso", prior.control = list(zero = "exclude")
##   lasso         beta = "lasso" (the main run's suni2D_lasso), replicate 1
##                 only: a check that this run reproduces the main run
##
## All with method = "zeta_tau", standardize = FALSE, other arguments at
## their defaults, as in fit_methods_tuned.R.
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_tuned/prior_check/prior_check.R \
##     [models] [reps] [ncores] [out_dir] [data_dir]
## Defaults: 1:10, 1:20, 1, inst/simulation/linear_tuned/prior_check,
##   inst/simulation/linear_tuned/data (the model 1-5 data cache).
## One file per model, replicate and variant: <out_dir>/reps/m<k>_b<bbb>_<v>.rds,
## claimed through a lock as in the main run, so several jobs can share the
## work and a rerun resumes.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
models <- eval(parse(text = arg(1, "1:10")))
reps <- eval(parse(text = arg(2, "1:20")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, "inst/simulation/linear_tuned/prior_check")
data_dir <- arg(5, "inst/simulation/linear_tuned/data")
stale_hours <- 24
B_MAX <- 200L

suppressPackageStartupMessages({
  library(MASS)
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
sim_dir <- "inst/simulation"
source(file.path(sim_dir, "compare_linear.R"))
source(file.path(sim_dir, "binomial_simulation_setup.R"))
## the data and claim functions of the main run (its top level also runs the
## simulation, so only these assignments are evaluated)
main_fns <- c("draw_foldid", "fixed_x_reps", "model_data", "conflict_defs",
  "CONFLICT_SNR", "rep_data", "cached_model_data", "claim_file")
for (e in parse(file.path(sim_dir, "linear_tuned", "linear_tuned_simulation.R"))) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
    as.character(e[[2L]]) %in% main_fns) eval(e, globalenv())
}
rep_dir <- file.path(out_dir, "reps")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

VARIANTS <- list(
  lasso_sp = list(beta = "lasso", sign.penalty = "prior"),
  enet_sp = list(beta = "enet", sign.penalty = "prior"),
  lasso_max = list(beta = "lasso", prior.anchor = "max"),
  lasso_max_sp = list(beta = "lasso", prior.anchor = "max", sign.penalty = "prior"),
  lasso_excl = list(beta = "lasso", prior.control = list(zero = "exclude")),
  lasso = list(beta = "lasso")
)

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), "; glmnet ", packageVersion("glmnet"), "; ",
  R.version.string)

fit_variant <- function(d, v) {
  ctrl <- glmnet.control()
  glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  warns <- character(0)
  t0 <- proc.time()[["elapsed"]]
  cvfit <- withCallingHandlers(
    do.call(cv.suni2D, c(list(d$x, d$y, foldid = d$foldid,
      method = "zeta_tau", standardize = FALSE), VARIANTS[[v]])),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  secs <- proc.time()[["elapsed"]] - t0
  sel <- cvfit$cv.min
  f <- cvfit$suni2D.fit
  k <- match(sel$zeta, f$zeta)
  coef <- as.numeric(coef(cvfit, s = "cv.min")[[1]])[-1]
  pred <- as.numeric(predict(cvfit, d$xtest, s = "cv.min")[[1]])
  crit <- eval_criteria(matrix(coef), matrix(pred), d$gamma,
    drop(d$xtest %*% d$gamma), d$sigma)[1, ]
  ## prior of the full-data fit: lasso-kept signals / nulls, priors whose
  ## sign differs from the truth
  pr <- f$prior$coef
  list(crit = crit,
    tuning = c(zeta = sel$zeta, tau = sel$tau, tau.sat = f$tau.sat[k],
      izeta = k, nzeta = length(f$zeta), itau = match(sel$tau, f$tau),
      ntau = length(f$tau)),
    prior = c(kept = sum(pr != 0), kept_signal = sum(pr != 0 & d$gamma != 0),
      kept_null = sum(pr != 0 & d$gamma == 0)),
    warnings = warns, seconds = secs)
}

rep_file <- function(k, b, v) file.path(rep_dir, sprintf("m%d_b%03d_%s.rds", k, b, v))

tasks <- expand.grid(v = names(VARIANTS), b = reps, k = models,
  stringsAsFactors = FALSE)
tasks <- tasks[tasks$v != "lasso" | tasks$b == 1L, ]
## slowest models first (median seconds per suni2D_lasso fit, main run)
cost <- c(7, 8, 39, 104, 8, 84, 409, 207, 408, 441)
tasks <- tasks[order(-cost[tasks$k], tasks$k, tasks$b), ]
tasks <- tasks[!file.exists(rep_file(tasks$k, tasks$b, tasks$v)), , drop = FALSE]
message(nrow(tasks), " fits to run on ", ncores, " cores")

data_cache <- list()
for (k in intersect(unique(tasks$k), 1:5)) {
  data_cache[[as.character(k)]] <- cached_model_data(k)
}
get_data <- function(k, b) {
  dk <- data_cache[[as.character(k)]]
  if (is.null(dk)) rep_data(k, b) else c(dk$reps[[b]], dk$shared)
}

one <- function(i) {
  k <- tasks$k[i]
  b <- tasks$b[i]
  v <- tasks$v[i]
  file <- rep_file(k, b, v)
  if (!claim_file(file, run, stale_hours)) return("skipped")
  on.exit(unlink(paste0(file, ".lock"), recursive = TRUE), add = TRUE)
  tryCatch({
    res <- fit_variant(get_data(k, b), v)
    res$node <- Sys.info()[["nodename"]]
    res$run <- run$id
    tmp <- sprintf("%s.tmp%d", file, Sys.getpid())
    saveRDS(res, tmp)
    if (!file.rename(tmp, file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) {
    sprintf("model %d replicate %d %s: %s", k, b, v, conditionMessage(e))
  })
}

t0 <- Sys.time()
idx <- seq_len(nrow(tasks))
status <- if (ncores <= 1L || !length(idx)) {
  lapply(idx, one)
} else if (.Platform$OS.type == "unix") {
  parallel::mclapply(idx, one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  cl <- parallel::makeCluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(root) {
    setwd(root)
    suppressPackageStartupMessages({
      library(MASS); library(sulnet); library(glmnet); library(uniLasso)
    })
    NULL
  }, getwd())
  parallel::clusterExport(cl, setdiff(ls(globalenv()), c("cl", "status")))
  parallel::parLapplyLB(cl, idx, one)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d failed",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
