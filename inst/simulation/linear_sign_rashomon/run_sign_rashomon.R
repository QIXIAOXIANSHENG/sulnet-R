## Driver: Rscript run_sign_rashomon.R <settings|all> <reps> <ncores> <out_dir> [stale_hours]
## Resumable and safe to run as several jobs at once: each setting-replicate
## is claimed through an atomic lock directory before fitting and saved via a
## temporary file + rename.  A rescheduled SGE job (same JOB_ID) takes over
## its own old locks; any job takes over locks older than stale_hours.
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "sign_rashomon_lib.R"))
source(file.path(here, "sign_rashomon_settings.R"))
which_set <- if (length(args) >= 1L && args[1L] != "all") strsplit(args[1L], ",")[[1L]] else names(designs)
reps <- if (length(args) >= 2L) eval(parse(text = args[2L])) else FORMAL_REPS
ncores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
out <- if (length(args) >= 4L) args[4L] else file.path(here, "results", "reps")
stale_hours <- if (length(args) >= 5L) as.numeric(args[5L]) else 6
stopifnot(all(which_set %in% names(designs)))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

run <- list(job = Sys.getenv("JOB_ID", "local"),
  id = paste0(Sys.getenv("JOB_ID", "local"), ":", Sys.getpid(), ":", format(Sys.time(), "%s")))

claim <- function(file) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id && sub(":.*", "", owner) == run$job &&
      run$job != "local"
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  }
  writeLines(run$id, owner_file)
  TRUE
}

tasks <- expand.grid(rep = reps, design = which_set, stringsAsFactors = FALSE)
tasks$file <- file.path(out, sprintf("%s_r%03d.rds", tasks$design, tasks$rep))
tasks <- tasks[!file.exists(tasks$file), , drop = FALSE]
cat(format(Sys.time()), run$id, ":", nrow(tasks), "tasks to do,", ncores, "cores\n")

one <- function(i) {
  tk <- tasks[i, ]
  if (!claim(tk$file)) return("skipped")
  on.exit(unlink(paste0(tk$file, ".lock"), recursive = TRUE), add = TRUE)
  des <- designs[[tk$design]]
  t0 <- proc.time()[[3]]
  r <- tryCatch(
    run_rep(des, tk$rep, seed_base = des$seed,
      tau.grid = if (is.null(des$tau.grid)) "negative_threshold" else des$tau.grid,
      prior = TRUE, keep_grid = TRUE),
    error = function(e) structure(conditionMessage(e), class = "err"))
  if (inherits(r, "err")) return(paste(tk$design, tk$rep, "ERROR:", r))
  r$seconds <- proc.time()[[3]] - t0
  r$node <- Sys.info()[["nodename"]]
  r$versions <- c(R = paste(R.version$major, R.version$minor, sep = "."),
    sulnet = as.character(utils::packageVersion("sulnet")),
    sulnet_sha = as.character(utils::packageDescription("sulnet")$RemoteSha %||% NA),
    glmnet = as.character(utils::packageVersion("glmnet")),
    uniLasso = as.character(utils::packageVersion("uniLasso")))
  tmp <- sprintf("%s.tmp%d", tk$file, Sys.getpid())
  saveRDS(r, tmp)
  if (!file.rename(tmp, tk$file)) return(paste("cannot rename", tmp))
  "ok"
}
`%||%` <- function(a, b) if (is.null(a)) b else a

if (ncores > 1L && .Platform$OS.type == "unix") {
  res <- parallel::mclapply(seq_len(nrow(tasks)), one, mc.cores = ncores,
    mc.preschedule = FALSE)
} else if (ncores > 1L) {
  cl <- parallel::makeCluster(ncores, port = 11000L + sample.int(2000L, 1L))
  parallel::clusterExport(cl, c("tasks", "designs", "run", "claim", "stale_hours", "here", "%||%"))
  parallel::clusterEvalQ(cl, {
    .libPaths(strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep)[[1L]])
    source(file.path(here, "sign_rashomon_lib.R"))
    NULL
  })
  res <- parallel::parLapplyLB(cl, seq_len(nrow(tasks)), one)
  parallel::stopCluster(cl)
} else {
  res <- lapply(seq_len(nrow(tasks)), one)
}
res <- unlist(res)
print(table(ifelse(grepl("ERROR", res), "error", res)))
if (any(grepl("ERROR", res))) print(res[grepl("ERROR", res)])
cat(format(Sys.time()), "done\n")
