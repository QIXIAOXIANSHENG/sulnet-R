## Run the formal Gaussian negativity-penalty study (or its verification scan).
##
## Usage:
##   Rscript negativity_formal_simulation.R \
##     grid settings replicates ncores out_dir [stale_hours] [keep_matrices]
##
##   grid          one of names(NF_GRIDS): verify, formal or test
##   settings      "baseline", "all", "heavy" (n * p >= 6e5: the n = 1000,
##                 n = 2000, p = 2000 and p = 5000 settings), "light" (the
##                 rest), a comma-separated subset of the sweeps snr,n,p,s,
##                 or a comma-separated list of setting ids
##   replicates    an R expression such as 1:100
##   ncores        number of PSOCK workers (1 runs serially)
##   out_dir       result directory; per-replicate files go to out_dir/reps
##   stale_hours   claims older than this may be taken over (default 6)
##   keep_matrices TRUE stores the full suni2D CV and population-RPE surfaces
##
## Examples:
##   Rscript negativity_formal_simulation.R test baseline 1 1 results/test
##   Rscript negativity_formal_simulation.R verify baseline 1001:1050 10 \
##     results/verify 6 TRUE
##   Rscript negativity_formal_simulation.R formal all 1:100 40 results/formal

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
source(file.path(script_dir, "negativity_formal_lib.R"))

grid_name <- arg(1, "formal")
if (is.null(NF_GRIDS[[grid_name]])) stop("unknown grid: ", grid_name)
setting_arg <- arg(2, "all")
reps <- eval(parse(text = arg(3, "1:100")))
ncores <- as.integer(arg(4, "1"))
out_dir <- arg(5, file.path(script_dir, "results", grid_name))
stale_hours <- as.numeric(arg(6, "6"))
keep_matrices <- as.logical(arg(7, "FALSE"))

all_settings <- nf_setting_table()
all_settings <- all_settings[!duplicated(all_settings$id), ]
heavy <- as.numeric(all_settings$n) * all_settings$p >= 6e5
settings <- if (setting_arg == "baseline") {
  all_settings[all_settings$baseline, ]
} else if (setting_arg == "all") {
  all_settings
} else if (setting_arg == "heavy") {
  all_settings[heavy, ]
} else if (setting_arg == "light") {
  all_settings[!heavy, ]
} else {
  wanted <- strsplit(setting_arg, ",", fixed = TRUE)[[1L]]
  if (all(wanted %in% names(NF_SWEEPS))) {
    z <- nf_setting_table(wanted)
    z[!duplicated(z$id), ]
  } else {
    bad <- setdiff(wanted, all_settings$id)
    if (length(bad)) stop("unknown settings: ", paste(bad, collapse = ", "))
    all_settings[match(wanted, all_settings$id), ]
  }
}
## Check every design before any fitting starts.
for (i in seq_len(nrow(settings))) invisible(nf_population(settings[i, ]))

rep_dir <- file.path(out_dir, "reps")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(
  job = job,
  id = sprintf("%s:%s-%d", job, format(Sys.time(), "%Y%m%d-%H%M%S"),
    Sys.getpid())
)
message(
  "run ", run$id, " on ", Sys.info()[["nodename"]],
  "; sulnet ", packageVersion("sulnet"),
  "; glmnet ", packageVersion("glmnet"),
  "; uniLasso ", packageVersion("uniLasso"), "; ", R.version.string
)

tasks <- list()
for (i in seq_len(nrow(settings))) {
  for (b in reps) {
    file <- nf_rep_file(rep_dir, settings$id[i], b)
    if (!file.exists(file)) {
      tasks[[length(tasks) + 1L]] <- c(
        as.list(settings[i, c("id", "n", "p", "snr", "s")]),
        list(b = as.integer(b), file = file)
      )
    }
  }
}
## Most expensive first, then interleave replicates so that early results
## cover many settings.
if (length(tasks)) {
  cost <- vapply(tasks, function(x) as.numeric(x$n) * x$p, 0.0)
  b <- vapply(tasks, function(x) x$b, 0L)
  tasks <- tasks[order(-cost, b)]
}
message(sprintf(
  "%s grid: %d settings x %d replicates: %d unfinished tasks, %d cores",
  grid_name, nrow(settings), length(reps), length(tasks), ncores
))

t0 <- Sys.time()
status <- if (ncores > 1L && length(tasks)) {
  cl <- parallel::makeCluster(
    min(ncores, length(tasks)),
    outfile = file.path(out_dir, sprintf("workers_%s.log", job))
  )
  parallel::clusterCall(cl, function(script_dir) {
    source(file.path(script_dir, "negativity_formal_lib.R"))
    NULL
  }, script_dir)
  ans <- parallel::parLapplyLB(
    cl, tasks, nf_run_task, grid_name = grid_name, run = run,
    stale_hours = stale_hours, keep_matrices = keep_matrices,
    chunk.size = 1L
  )
  parallel::stopCluster(cl)
  ans
} else {
  lapply(tasks, nf_run_task, grid_name = grid_name, run = run,
    stale_hours = stale_hours, keep_matrices = keep_matrices)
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
