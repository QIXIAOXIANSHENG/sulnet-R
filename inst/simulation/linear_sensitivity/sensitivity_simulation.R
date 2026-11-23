## SNR / n / p sensitivity of the tuned linear simulation: runs the
## replicates of every setting of sensitivity_lib.R. See README.md.
##
## Usage, from the package root (the folder that contains inst/):
##   Rscript inst/simulation/linear_sensitivity/sensitivity_simulation.R \
##     [models] [reps] [ncores] [out_dir] [sweeps] [stale_hours]
## Defaults: models = c(1, 6), reps = 1:200, ncores = 1,
##   out_dir = inst/simulation/linear_sensitivity, sweeps = snr,n,p,
##   stale_hours = 2
## Example, replicates 1-50 of model 6, all sweeps, on 40 cores:
##   Rscript <this file> 6 1:50 40
##
## Each replicate of a setting is saved as <out_dir>/reps/<id>_b<bbb>.rds,
## id = m<model>_n<n>_p<p>_k<k>. Existing files are skipped, so a rerun with the
## same arguments resumes an interrupted run. Before a task runs it is claimed
## through <file>.lock (claim_task() in sensitivity_lib.R), so any number of
## jobs can share one out_dir with the same or overlapping replicates: each
## task runs once. A job killed while it held claims (for example evicted
## from all.q) leaves them behind; they are taken over when the job is
## rescheduled (same JOB_ID), or by any job once they are older than
## stale_hours. stale_hours = 0 takes over every claim (only when no other job
## is running). summarize_sensitivity.R builds the results from the saved
## replicates. The fits draw no random numbers; ncores > 1 uses a PSOCK
## cluster with one task at a time per worker, the largest n * p first.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
models <- eval(parse(text = arg(1, "c(1, 6)")))
reps <- eval(parse(text = arg(2, "1:200")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, "inst/simulation/linear_sensitivity")
sweeps <- strsplit(arg(5, "snr,n,p"), ",")[[1]]
stale_hours <- as.numeric(arg(6, "2"))
code_files <- file.path("inst/simulation", c("compare_linear.R",
  "linear_tuned/fit_methods_tuned.R", "linear_sensitivity/sensitivity_lib.R"))

suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
for (f in code_files) source(f)
rep_dir <- file.path(out_dir, "reps")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", dirname(system.file(package = "sulnet")),
  "; glmnet ", packageVersion("glmnet"), "; uniLasso ",
  packageVersion("uniLasso"), "; ", R.version.string)

settings <- do.call(rbind, lapply(models, setting_table))
settings <- settings[settings$sweep %in% sweeps, ]
settings <- settings[!duplicated(settings$id), ]
tasks <- list()
for (i in seq_len(nrow(settings))) {
  for (b in reps) {
    f <- rep_file(rep_dir, settings$id[i], b)
    if (!file.exists(f)) {
      tasks[[length(tasks) + 1L]] <- c(as.list(settings[i, ]),
        list(b = b, file = f))
    }
  }
}
cost <- vapply(tasks, function(t) as.numeric(t$n) * t$p, 0)
tasks <- tasks[order(-cost)]
message(sprintf("%d settings x %d replicates: %d tasks not done, %d cores",
  nrow(settings), length(reps), length(tasks), ncores))

t0 <- Sys.time()
status <- if (ncores > 1 && length(tasks)) {
  cl <- parallel::makeCluster(min(ncores, length(tasks)),
    outfile = file.path(out_dir, sprintf("workers_%s.log", job)))
  parallel::clusterCall(cl, function(root, code_files) {
    setwd(root)
    suppressPackageStartupMessages({
      library(sulnet)
      library(glmnet)
      library(uniLasso)
    })
    for (f in code_files) source(f)
    NULL
  }, getwd(), code_files)
  res <- parallel::parLapplyLB(cl, tasks, run_task, run = run,
    stale_hours = stale_hours, chunk.size = 1L)
  parallel::stopCluster(cl)
  res
} else {
  lapply(tasks, run_task, run = run, stale_hours = stale_hours)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf(paste("finished in %.1f min: %d tasks run here, %d skipped",
  "(done or claimed by another job), %d failed"),
  as.numeric(difftime(Sys.time(), t0, units = "mins")),
  sum(status == "ok"), sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
