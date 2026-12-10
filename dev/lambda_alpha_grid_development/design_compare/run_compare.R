## Driver of the lambda-alpha grid design comparison.
##   Rscript run_compare.R <ncores> [stale_hours] [filter] [reps]
## Each task (one model and replicate) is claimed through an atomic lock
## directory and saved via a temporary file + rename, so several jobs can share
## the work and an evicted job loses only its running tasks (the pattern of
## the earlier Argon studies). filter: "all" or a regular expression on the
## task names (e.g. "^lin1_"). reps: an R expression, default 1:30.
## Environment: LA_SIM_DIR, the folder holding the study scripts read by
## la_lib.R (default inst/simulation, relative to the working directory).
args <- commandArgs(trailingOnly = TRUE)
ncores <- as.integer(args[1L])
stale_hours <- if (length(args) >= 2L) as.numeric(args[2L]) else 24
filt <- if (length(args) >= 3L) args[3L] else "all"
reps <- if (length(args) >= 4L) eval(parse(text = args[4L])) else 1:30
HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
suppressPackageStartupMessages({
  library(MASS)
  library(sulnet)
})
source(file.path(HERE, "la_lib.R"))
out_dir <- file.path(HERE, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", find.package("sulnet"), "; ",
  R.version.string)

claim_file <- function(file) {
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
  }
  writeLines(run$id, owner_file)
  TRUE
}

tasks <- task_table(reps = reps)
if (filt != "all") tasks <- tasks[grepl(filt, tasks$name), , drop = FALSE]
tasks$file <- file.path(out_dir, paste0(tasks$name, ".rds"))
tasks <- tasks[!file.exists(tasks$file), , drop = FALSE]
message(nrow(tasks), " tasks to do, ", ncores, " cores")

one <- function(i) {
  tk <- tasks[i, ]
  if (!claim_file(tk$file)) return("skipped")
  on.exit(unlink(paste0(tk$file, ".lock"), recursive = TRUE), add = TRUE)
  t0 <- elapsed()
  res <- tryCatch(run_task(tk$model, tk$b),
    error = function(e) structure(conditionMessage(e), class = "err"))
  if (inherits(res, "err")) return(paste(tk$name, "ERROR:", res))
  res$seconds_total <- elapsed() - t0
  res$node <- Sys.info()[["nodename"]]
  res$job <- run$id
  tmp <- sprintf("%s.tmp%d", tk$file, Sys.getpid())
  saveRDS(res, tmp)
  if (!file.rename(tmp, tk$file)) return(paste("cannot rename", tmp))
  message(format(Sys.time()), " ", tk$name, " ok (",
    round(res$seconds_total), " s)")
  "ok"
}
t0 <- Sys.time()
status <- if (ncores > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(seq_len(nrow(tasks)), one, mc.cores = ncores,
    mc.preschedule = FALSE)
} else {
  lapply(seq_len(nrow(tasks)), one)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d not saved",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
