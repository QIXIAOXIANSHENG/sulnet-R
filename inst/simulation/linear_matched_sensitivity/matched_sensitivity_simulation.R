## Run the matched Gaussian sign-conflict sensitivity study.
##
## Usage:
##   Rscript matched_sensitivity_simulation.R \
##     [scenarios] [replicates] [ncores] [out_dir] [sweeps] [stale_hours]
##
## Examples:
##   Rscript matched_sensitivity_simulation.R all 1 1 results/pilot
##   Rscript matched_sensitivity_simulation.R clean_conflict 1:500 20
##
## scenarios is "all" or a comma-separated subset of clean_positive,
## clean_aligned, clean_conflict, correlated_positive, correlated_aligned and
## correlated_conflict.  sweeps is a comma-separated subset of snr,n,p,factorial.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "matched_sensitivity_lib.R"))

scenario_arg <- arg(1, "all")
scenarios <- if (scenario_arg == "all") {
  matched_scenarios$scenario
} else {
  strsplit(scenario_arg, ",", fixed = TRUE)[[1L]]
}
if (!all(scenarios %in% matched_scenarios$scenario)) {
  stop("unknown scenarios: ",
    paste(setdiff(scenarios, matched_scenarios$scenario), collapse = ", "))
}
reps <- eval(parse(text = arg(2, "1:500")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, file.path(script_dir, "results", "main"))
sweeps <- strsplit(arg(5, "snr,n,p,factorial"), ",", fixed = TRUE)[[1L]]
stale_hours <- as.numeric(arg(6, "2"))

suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})

rep_dir <- file.path(out_dir, "reps")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(
  job = job,
  id = sprintf(
    "%s:%s-%d", job, format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()
  )
)
message(
  "run ", run$id, " on ", Sys.info()[["nodename"]],
  "; sulnet ", packageVersion("sulnet"),
  "; glmnet ", packageVersion("glmnet"),
  "; uniLasso ", packageVersion("uniLasso"),
  "; ", R.version.string
)

memberships <- matched_setting_table(scenarios, sweeps)
settings <- memberships[!duplicated(memberships$id), ]
tasks <- list()
for (i in seq_len(nrow(settings))) {
  for (b in reps) {
    file <- matched_rep_file(rep_dir, settings$id[i], b)
    if (!file.exists(file)) {
      tasks[[length(tasks) + 1L]] <- c(
        as.list(settings[i, ]), list(b = as.integer(b), file = file)
      )
    }
  }
}
if (length(tasks)) {
  cost <- vapply(tasks, function(x) as.numeric(x$n) * x$p, 0.0)
  tasks <- tasks[order(-cost)]
}
message(sprintf(
  "%d unique settings x %d requested replicates: %d unfinished tasks, %d cores",
  nrow(settings), length(reps), length(tasks), ncores
))

t0 <- Sys.time()
status <- if (ncores > 1L && length(tasks)) {
  cl <- parallel::makeCluster(
    min(ncores, length(tasks)),
    outfile = file.path(out_dir, sprintf("workers_%s.log", job))
  )
  parallel::clusterCall(cl, function(script_dir) {
    suppressPackageStartupMessages({
      library(sulnet)
      library(glmnet)
      library(uniLasso)
    })
    source(file.path(script_dir, "matched_sensitivity_lib.R"))
    NULL
  }, script_dir)
  ans <- parallel::parLapplyLB(
    cl, tasks, matched_run_task, run = run,
    stale_hours = stale_hours, chunk.size = 1L
  )
  parallel::stopCluster(cl)
  ans
} else {
  lapply(tasks, matched_run_task, run = run, stale_hours = stale_hours)
}
status <- unlist(status, use.names = FALSE)
errors <- status[!status %in% c("ok", "skipped")]
message(sprintf(
  "finished in %.1f min: %d run here, %d skipped, %d failed",
  as.numeric(difftime(Sys.time(), t0, units = "mins")),
  sum(status == "ok"), sum(status == "skipped"), length(errors)
))
if (length(errors)) {
  for (e in errors) message(e)
  quit(status = 1L)
}

