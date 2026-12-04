## Driver of the baseline panel.
##   Rscript run_panel.R <study> <ncores> [stale_hours] [filter] [max_tasks]
## study: rashomon | robust | semisynth22 | observed (task_<study>.R). Each
## task (one archived replicate or split) is claimed through an atomic lock
## directory and saved via a temporary file + rename, so any number of jobs
## can share the work and an evicted job loses only its running tasks.
## filter: "all" or a regular expression on the task names. max_tasks limits
## a test run.
args <- commandArgs(trailingOnly = TRUE)
study <- args[1L]
ncores <- as.integer(args[2L])
stale_hours <- if (length(args) >= 3L) as.numeric(args[3L]) else 24
filt <- if (length(args) >= 4L) args[4L] else "all"
max_tasks <- if (length(args) >= 5L) as.integer(args[5L]) else Inf
HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
ROOT <- Sys.getenv("SULNET_ROOT", path.expand("~/sulnet"))
suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
source(file.path(HERE, "panel_lib.R"))
source(file.path(HERE, paste0("task_", study, ".R")))
out_dir <- file.path(HERE, "results", study)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job, format(Sys.time(), "%Y%m%d-%H%M%S"),
  Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ", packageVersion("sulnet"),
  " (", packageDescription("sulnet")$RemoteSha, "); glmnet ", packageVersion("glmnet"),
  "; uniLasso ", packageVersion("uniLasso"), "; ", R.version.string)

claim_file <- function(file) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id && sub(":.*", "", owner) == run$job &&
      !startsWith(run$job, "local")
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  }
  writeLines(run$id, owner_file)
  TRUE
}

tasks <- study_tasks()
if (filt != "all") tasks <- tasks[grepl(filt, tasks$name), , drop = FALSE]
tasks$file <- file.path(out_dir, paste0(tasks$name, ".rds"))
tasks <- tasks[!file.exists(tasks$file), , drop = FALSE]
if (!is.null(tasks$cost)) tasks <- tasks[order(-tasks$cost, tasks$name), , drop = FALSE]
if (is.finite(max_tasks)) tasks <- head(tasks, max_tasks)
message(nrow(tasks), " tasks to do, ", ncores, " cores")

one <- function(i) {
  tk <- tasks[i, ]
  if (!claim_file(tk$file)) return("skipped")
  on.exit(unlink(paste0(tk$file, ".lock"), recursive = TRUE), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(study_run(tk), error = function(e) structure(conditionMessage(e), class = "err"))
  if (inherits(res, "err")) return(paste(tk$name, "ERROR:", res))
  res$seconds_total <- proc.time()[["elapsed"]] - t0
  res$node <- Sys.info()[["nodename"]]
  res$job <- run$id
  tmp <- sprintf("%s.tmp%d", tk$file, Sys.getpid())
  saveRDS(res, tmp)
  if (!file.rename(tmp, tk$file)) return(paste("cannot rename", tmp))
  "ok"
}
t0 <- Sys.time()
status <- if (ncores > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(seq_len(nrow(tasks)), one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  lapply(seq_len(nrow(tasks)), one)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d not saved",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
