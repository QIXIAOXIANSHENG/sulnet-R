## Driver of the real-data rerun: runs every (dataset, split, method) task that
## has no result yet. See README.md.
##
## Usage, from the study root (the folder that contains inst/ and prepared/):
##   Rscript inst/true_data_argon/run_real_data.R \
##     [families] [splits] [ncores] [rep_dir] [stale_hours] [datasets] [methods]
## Defaults: families = gaussian,binomial; splits = 1:100; ncores = 1;
##   rep_dir = results/reps; stale_hours = 12; datasets = all; methods = all.
## datasets and methods are comma-separated names (ids for datasets).
##
## Each task is saved as <rep_dir>/<family>/<id>/s<bbb>_<method>.rds. Existing
## files are skipped, so rerunning resumes an interrupted run. A task is claimed
## through <file>.lock before it runs (claim_task() in real_data_lib.R), so any
## number of jobs on any queues can share one rep_dir: each task runs once. A
## job killed while it held claims (for example evicted from all.q) leaves them
## behind; they are taken over when the job is rescheduled (same JOB_ID), or by
## any job once they are older than stale_hours. stale_hours = 0 takes over
## every claim (only when no other job is running).
##
## Tasks run longest first. The expected time of a (dataset, method) comes from
## prepared/task_seconds.csv (columns family, id, method, seconds; written by
## task_seconds.R from a pilot run) when it exists, with untimed pairs counted
## as the longest, and otherwise from n * p, with suni2D counted 50 times as
## expensive.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
families <- strsplit(arg(1, "gaussian,binomial"), ",")[[1]]
splits <- as.integer(eval(parse(text = arg(2, "1:100"))))
ncores <- as.integer(arg(3, "1"))
rep_dir <- arg(4, "results/reps")
stale_hours <- as.numeric(arg(5, "12"))
dataset_filter <- arg(6, "all")
method_filter <- arg(7, "all")
data_dir <- "prepared"
code_files <- c("inst/simulation/compare_linear.R",
  "inst/true_data_argon/real_data_lib.R")

suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
for (f in code_files) source(f)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", dirname(system.file(package = "sulnet")),
  "; glmnet ", packageVersion("glmnet"), "; uniLasso ",
  packageVersion("uniLasso"), "; ", R.version.string)

index <- read.csv(file.path(data_dir, "datasets.csv"), stringsAsFactors = FALSE)
index <- index[index$family %in% families, ]
if (dataset_filter != "all") {
  index <- index[index$id %in% strsplit(dataset_filter, ",")[[1]], ]
}
cost_file <- file.path(data_dir, "task_seconds.csv")
cost_tab <- if (file.exists(cost_file)) read.csv(cost_file) else NULL

done <- list.files(rep_dir, pattern = "\\.rds$", recursive = TRUE)
tasks <- list()
for (i in seq_len(nrow(index))) {
  fam <- index$family[i]
  id <- index$id[i]
  methods <- method_names_real[[fam]]
  if (method_filter != "all") {
    methods <- intersect(methods, strsplit(method_filter, ",")[[1]])
  }
  dir.create(file.path(rep_dir, fam, id), recursive = TRUE,
    showWarnings = FALSE)
  for (m in methods) {
    cost <- NA_real_
    if (!is.null(cost_tab)) {
      j <- which(cost_tab$family == fam & cost_tab$id == id &
        cost_tab$method == m)
      if (length(j)) cost <- cost_tab$seconds[j[1]]
    }
    if (is.na(cost)) {
      cost <- if (!is.null(cost_tab)) {
        ## not timed yet: treat as the longest
        max(cost_tab$seconds)
      } else {
        index$ntrain[i] * index$p[i] * if (startsWith(m, "suni2D")) 50 else 1
      }
    }
    for (b in splits) {
      rel <- file.path(fam, id, sprintf("s%03d_%s.rds", b, m))
      if (!rel %in% done) {
        tasks[[length(tasks) + 1L]] <- list(family = fam, id = id, b = b,
          method = m, cost = cost, file = file.path(rep_dir, rel))
      }
    }
  }
}
ord <- order(-vapply(tasks, `[[`, 0, "cost"),
  vapply(tasks, `[[`, "", "id"), vapply(tasks, `[[`, "", "method"),
  vapply(tasks, `[[`, 0L, "b"))
tasks <- tasks[ord]
message(sprintf("%d datasets, %d splits: %d tasks not done, %d cores",
  nrow(index), length(splits), length(tasks), ncores))

t0 <- Sys.time()
status <- if (ncores > 1 && length(tasks)) {
  cl <- parallel::makeCluster(min(ncores, length(tasks)),
    outfile = file.path(dirname(rep_dir), sprintf("workers_%s.log", job)))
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
    stale_hours = stale_hours, data_dir = data_dir, chunk.size = 1L)
  parallel::stopCluster(cl)
  res
} else {
  lapply(tasks, run_task, run = run, stale_hours = stale_hours,
    data_dir = data_dir)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf(paste("finished in %.1f min: %d tasks run here, %d skipped",
  "(done or claimed by another job), %d not saved"),
  as.numeric(difftime(Sys.time(), t0, units = "mins")),
  sum(status == "ok"), sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
