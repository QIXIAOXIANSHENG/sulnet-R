## The suni2D_lasso and suni2D_enet rows of the linear simulation, refitted
## with sulnet >= 0.5.2 (default prior.anchor = "max" for the lasso and enet
## priors) under several prior.control settings. linear_tuned_tables.R
## puts, per model, the setting with the smallest mean rpe into the tables.
##
## Settings (PRIOR_SETTINGS below), all with method = "zeta_tau",
## standardize = FALSE, the default prior.anchor ("max") and every other
## argument at its default, as in fit_methods_tuned.R:
##   lasso  zero in {"univariate", "exclude"} x s in {"lambda.min", "lambda.1se"}
##   enet   the same x lambda2 in {0.01, 0.1, 1}
## Same data, replicate responses and CV folds as linear_tuned_simulation.R,
## whose data and claim functions are reused (not copied).
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_tuned/linear_tuned_priors.R \
##     [models] [reps] [ncores] [out_dir] [stale_hours]
## Defaults: 1:10, 1:200, 1, inst/simulation/linear_tuned, 24.
## One file per model, replicate and setting:
## <out_dir>/reps_prior/m<k>_b<bbb>_<setting>.rds, claimed through a lock as
## in the main run, so several jobs can share the work and a rerun resumes.
## The model 1-5 data come from the cache <out_dir>/data/m<k>.rds (see
## linear_tuned_simulation.R).

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
models <- eval(parse(text = arg(1, "1:10")))
reps <- eval(parse(text = arg(2, "1:200")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, "inst/simulation/linear_tuned")
stale_hours <- as.numeric(arg(5, "24"))
data_dir <- file.path(out_dir, "data")
B_MAX <- 200L

suppressPackageStartupMessages({
  library(MASS)
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
if (packageVersion("sulnet") < "0.5.2") {
  stop("sulnet >= 0.5.2 is needed (default prior.anchor = \"max\" for the ",
    "lasso and enet priors); found ", packageVersion("sulnet"))
}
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
rep_dir <- file.path(out_dir, "reps_prior")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

## name -> list(beta, prior.control); names are <prior>_<zero>_<s>, with the
## enet lambda2 after "enet"
PRIOR_SETTINGS <- local({
  grid <- expand.grid(s = c("lambda.min", "lambda.1se"),
    zero = c("univariate", "exclude"), lambda2 = c(NA, 0.01, 0.1, 1),
    stringsAsFactors = FALSE)
  out <- list()
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    beta <- if (is.na(g$lambda2)) "lasso" else "enet"
    pc <- list(zero = g$zero, s = g$s)
    if (beta == "enet") pc$lambda2 <- g$lambda2
    name <- paste0(beta, if (beta == "enet") g$lambda2,
      "_", substr(g$zero, 1, 3), "_", sub("lambda.", "", g$s, fixed = TRUE))
    out[[name]] <- list(beta = beta, prior.control = pc)
  }
  out
})

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", find.package("sulnet"), "; glmnet ",
  packageVersion("glmnet"), "; ", R.version.string)

fit_setting <- function(d, v) {
  ctrl <- glmnet.control()
  glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  warns <- character(0)
  t0 <- proc.time()[["elapsed"]]
  cvfit <- withCallingHandlers(
    do.call(cv.suni2D, c(list(d$x, d$y, foldid = d$foldid,
      method = "zeta_tau", standardize = FALSE), PRIOR_SETTINGS[[v]])),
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
  pr <- f$prior$coef
  list(crit = crit,
    tuning = c(zeta = sel$zeta, tau = sel$tau, tau.sat = f$tau.sat[k],
      izeta = k, nzeta = length(f$zeta), itau = match(sel$tau, f$tau),
      ntau = length(f$tau)),
    prior = c(kept = sum(pr != 0), kept_signal = sum(pr != 0 & d$gamma != 0),
      kept_null = sum(pr != 0 & d$gamma == 0)),
    anchor = f$prior$anchor, warnings = warns, seconds = secs)
}

rep_file <- function(k, b, v) file.path(rep_dir, sprintf("m%d_b%03d_%s.rds", k, b, v))

tasks <- expand.grid(v = names(PRIOR_SETTINGS), b = reps, k = models,
  stringsAsFactors = FALSE)
## slowest models first (median seconds per fit of the prior check on Argon)
cost <- c(3, 4, 8, 42, 3, 30, 90, 100, 110, 110)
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
    res <- fit_setting(get_data(k, b), v)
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
  parallel::clusterCall(cl, function(root, libs) {
    setwd(root)
    .libPaths(libs)
    suppressPackageStartupMessages({
      library(MASS); library(sulnet); library(glmnet); library(uniLasso)
    })
    NULL
  }, getwd(), .libPaths())
  parallel::clusterExport(cl, setdiff(ls(globalenv()), c("cl", "status")))
  parallel::parLapplyLB(cl, idx, one)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d failed",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
