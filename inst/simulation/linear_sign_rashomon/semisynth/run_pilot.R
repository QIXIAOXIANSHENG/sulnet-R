## Pilot driver: Rscript run_pilot.R <pilot_designs.rds> <reps> <ncores> <out_dir> [stale_hours]
## The main study's replicate (run_rep: adalasso_uni, uniLasso with and
## without LOO, plain cv.suni2D on the negative-threshold grid with
## lambda.factor 1e-4, and the true-sign prior fit) on each pilot design.
## Use replicates the screen did not use (the screen used 1:20).
args <- commandArgs(trailingOnly = TRUE)
SS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(SS_DIR, "semisynth_lib.R"))
designs <- readRDS(args[1])
reps <- eval(parse(text = args[2]))
ncores <- as.integer(args[3])
out <- args[4]
stale_hours <- if (length(args) >= 5L) as.numeric(args[5L]) else 24
dir.create(out, recursive = TRUE, showWarnings = FALSE)
`%||%` <- function(a, b) if (is.null(a)) b else a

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

tasks <- expand.grid(rep = reps, design = names(designs), stringsAsFactors = FALSE)
tasks$file <- file.path(out, sprintf("%s_r%03d.rds", tasks$design, tasks$rep))
tasks$cost <- vapply(tasks$design, function(nm) designs[[nm]]$n * ncol(designs[[nm]]$Sigma), 0)
tasks <- tasks[!file.exists(tasks$file), , drop = FALSE]
tasks <- tasks[order(-tasks$cost), , drop = FALSE]
cat(format(Sys.time()), run$id, ":", nrow(tasks), "tasks to do,", ncores, "cores\n")

one <- function(i) {
  tk <- tasks[i, ]
  if (!claim(tk$file)) return("skipped")
  on.exit(unlink(paste0(tk$file, ".lock"), recursive = TRUE), add = TRUE)
  des <- designs[[tk$design]]
  t0 <- proc.time()[[3]]
  r <- tryCatch(
    run_rep(des, tk$rep, seed_base = des$seed, tau.grid = "negative_threshold",
      prior = TRUE, keep_grid = TRUE),
    error = function(e) structure(conditionMessage(e), class = "err"))
  if (inherits(r, "err")) return(paste(tk$design, tk$rep, "ERROR:", r))
  r$design_id <- tk$design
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
res <- if (ncores > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(seq_len(nrow(tasks)), one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  lapply(seq_len(nrow(tasks)), one)
}
res <- unlist(res)
print(table(ifelse(grepl("ERROR", res), "error", res)))
if (any(grepl("ERROR", res))) print(res[grepl("ERROR", res)])
cat(format(Sys.time()), "done\n")
