## Screen driver: Rscript run_screen.R <configs.rds> <reps> <ncores> <out_dir> [stale_hours]
## One task = one (correlation matrix, coefficient vector): every n x SNR
## design of it, reps replicates each, adalasso_uni and uniLasso only.
## Claims and atomic saves as in ../run_sign_rashomon.R.
args <- commandArgs(trailingOnly = TRUE)
SS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(SS_DIR, "semisynth_lib.R"))
cfg <- readRDS(args[1])
reps <- eval(parse(text = args[2]))
ncores <- as.integer(args[3])
out <- args[4]
stale_hours <- if (length(args) >= 5L) as.numeric(args[5L]) else 6
dir.create(out, recursive = TRUE, showWarnings = FALSE)
glmnet::glmnet.control(fdev = 0, devmax = 1)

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

tasks <- cfg$tasks
files <- file.path(out, sprintf("task_%04d.rds", vapply(tasks, `[[`, 0L, "task")))
cost <- vapply(tasks, function(t) {
  p <- ncol(cfg$sources[[t$source]]$Sigma)
  sum(vapply(t$designs, function(d) d$n * p, 0))
}, 0)
todo <- which(!file.exists(files))
todo <- todo[order(-cost[todo])]
cat(format(Sys.time()), run$id, ":", length(todo), "tasks to do,", ncores, "cores\n")

one <- function(i) {
  tk <- tasks[[i]]
  file <- files[i]
  if (!claim(file)) return("skipped")
  on.exit(unlink(paste0(file, ".lock"), recursive = TRUE), add = TRUE)
  src <- cfg$sources[[tk$source]]
  t0 <- proc.time()[[3]]
  res <- tryCatch(lapply(tk$designs, function(dd) {
    des <- c(dd, list(Sigma = src$Sigma, R = src$R, beta_raw = tk$beta_raw))
    di <- design_info(des)
    m <- t(vapply(reps, function(r) screen_rep(des, r, di$z), double(length(SCREEN_COLS))))
    colnames(m) <- SCREEN_COLS
    list(name = dd$name, n = dd$n, snr = dd$snr, seed = dd$seed, info = di$info, reps = m)
  }), error = function(e) structure(conditionMessage(e), class = "err"))
  if (inherits(res, "err")) return(paste("task", tk$task, "ERROR:", res))
  outl <- list(task = tk$task, source = tk$source, beta_family = tk$beta_family,
    draw = tk$draw, beta_raw = tk$beta_raw, reps = reps, designs = res,
    seconds = proc.time()[[3]] - t0, node = Sys.info()[["nodename"]])
  tmp <- sprintf("%s.tmp%d", file, Sys.getpid())
  saveRDS(outl, tmp)
  if (!file.rename(tmp, file)) return(paste("cannot rename", tmp))
  "ok"
}

res <- if (ncores > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(todo, one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  lapply(todo, one)
}
res <- unlist(res)
print(table(ifelse(grepl("ERROR", res), "error", res)))
if (any(grepl("ERROR", res))) print(res[grepl("ERROR", res)])
cat(format(Sys.time()), "done\n")
