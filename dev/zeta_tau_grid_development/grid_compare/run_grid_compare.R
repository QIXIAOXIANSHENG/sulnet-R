## Run the zeta-tau grid comparison.
##
## Usage:
##   Rscript run_grid_compare.R settings replicates ncores out_dir build_dir \
##     [stale_hours]
##
##   settings     "all" or a comma-separated list of GC_SETTINGS ids
##   replicates   an R expression such as 1:50
##   ncores       number of PSOCK workers (1 runs serially)
##   out_dir      per-replicate files go to out_dir/reps
##   build_dir    folder holding the compiled zt_cd shared library
##   stale_hours  claims older than this may be taken over (default 24)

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
source(file.path(script_dir, "grid_compare_lib.R"))

setting_arg <- arg(1, "all")
reps <- eval(parse(text = arg(2, "1:50")))
ncores <- as.integer(arg(3, "1"))
out_dir <- arg(4, file.path(script_dir, "results"))
build_dir <- normalizePath(arg(5, script_dir))
stale_hours <- as.numeric(arg(6, "24"))
gc_load_solver(build_dir)

ids <- if (setting_arg == "all") GC_SETTINGS$id else
  strsplit(setting_arg, ",", fixed = TRUE)[[1L]]
for (id in ids) invisible(gc_population(gc_setting(id)))

rep_dir <- file.path(out_dir, "reps")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))

tasks <- list()
for (id in ids) for (b in reps) {
  if (!file.exists(gc_rep_file(rep_dir, id, b))) {
    tasks[[length(tasks) + 1L]] <- list(id = id, b = as.integer(b))
  }
}
if (length(tasks)) {
  st <- GC_SETTINGS[match(vapply(tasks, `[[`, "", "id"), GC_SETTINGS$id), ]
  cost <- as.numeric(st$n) * st$p
  bb <- vapply(tasks, `[[`, 0L, "b")
  tasks <- tasks[order(-cost, bb)]
}
message(sprintf("run %s on %s: %d settings x %d reps, %d unfinished, %d cores",
  run$id, Sys.info()[["nodename"]], length(ids), length(reps),
  length(tasks), ncores))

t0 <- Sys.time()
one <- function(task, rep_dir, run, stale_hours) {
  gc_task(task$id, task$b, rep_dir, run, stale_hours)
}
status <- if (ncores > 1L && length(tasks)) {
  cl <- parallel::makeCluster(min(ncores, length(tasks)),
    outfile = file.path(out_dir, sprintf("workers_%s.log", job)))
  parallel::clusterCall(cl, function(script_dir, build_dir) {
    source(file.path(script_dir, "grid_compare_lib.R"))
    gc_load_solver(build_dir)
    NULL
  }, script_dir, build_dir)
  ans <- parallel::parLapplyLB(cl, tasks, one, rep_dir = rep_dir, run = run,
    stale_hours = stale_hours, chunk.size = 1L)
  parallel::stopCluster(cl)
  ans
} else {
  lapply(tasks, one, rep_dir = rep_dir, run = run, stale_hours = stale_hours)
}
status <- unlist(status, use.names = FALSE)
errors <- grep("^ERROR", status, value = TRUE)
message(sprintf("finished in %.1f min: %d run, %d skipped, %d failed",
  as.numeric(difftime(Sys.time(), t0, units = "mins")),
  sum(startsWith(status, "ok")), sum(status == "skipped"), length(errors)))
for (e in errors) message(e)
if (length(errors)) quit(status = 1L)
