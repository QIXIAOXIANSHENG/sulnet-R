## Runner of the linear paper simulations (Studies 1-5).
##
## Usage (from any directory):
##   Rscript common/linear/run_linear.R [name=value ...]
## Arguments (all optional):
##   studies=1,2,3,4,5   studies to run (numbers or folder names)
##   ncores=1            parallel workers (forked on Unix, PSOCK on Windows)
##   reps=<R expr>       replicate override for every setting, e.g. reps=1:2
##   settings=<regex>    run only settings whose id matches
##   results=<dir>       output root (default: each study's linear/results);
##                       files go to <root>/<study folder>/reps/<setting>/
##   stale_hours=8       at start-up, release claims older than this
##   max_hours=Inf       stop claiming new tasks after this many hours
##   dry=FALSE           only list the tasks still to run
## Every replicate is saved as one .rds file (temporary file + rename) and is
## claimed first through an atomic lock directory <file>.lock holding the
## owner's run id, so any number of jobs (on any number of nodes sharing the
## file system) can work through the same task list; finished replicates are
## skipped, so a rerun resumes. Workers read each setting directory with one
## listing instead of testing replicate files one at a time, which keeps the
## load on a shared (NFS) file system small. At start-up a job releases the
## claims left by an earlier run of the same SGE job (rescheduled after an
## eviction) and claims older than stale_hours. Settings are worked through
## in decreasing order of their estimated cost.
##
## Every random draw of a replicate (data, folds, priors, favored sets) comes
## from a seed fixed by the study, the setting and the replicate number. The
## random-number generator is also seeded from (study, setting, replicate)
## before each replicate, so results do not depend on the worker, the number
## of workers or the order in which tasks run.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(studies = "1,2,3,4,5", ncores = "1", reps = "", settings = "",
  results = "", stale_hours = "8", max_hours = "Inf", dry = "FALSE")
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(opt)) stop("bad argument: ", a)
  opt[[kv[1]]] <- kv[2]
}

PAPER_COMMON_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else normalizePath("common/linear")
})
PAPER_ROOT <- normalizePath(file.path(PAPER_COMMON_DIR, "..", ".."))
STUDY_DIRS <- c("study1_benchmarks", "study2_sensitivity", "study3_incorrect_priors",
  "study4_informative_priors", "study5_rashomon")

suppressPackageStartupMessages({
  library(Matrix)
  library(glmnet)
  library(uniLasso)
  library(sulnet)
})
source(file.path(PAPER_COMMON_DIR, "paper_lib.R"))
source(file.path(PAPER_COMMON_DIR, "designs.R"))
if (as.character(packageVersion("sulnet")) != SULNET_EXPECTED) {
  warning("sulnet ", packageVersion("sulnet"), " is loaded; these simulations used ",
    SULNET_EXPECTED, " (commit ", SULNET_COMMIT, ")")
}

## ------------------------------------------------------------ studies
## Each study's linear/tasks.R is sourced into its own environment (a child of
## the global one, which holds the common library) and defines
##   study_settings()        data frame: setting (id), cost, and parameters
##   study_reps(row)         replicate numbers of a setting
##   run_task(row, rep)      the result list of one replicate
load_study <- function(dir) {
  env <- new.env(parent = globalenv())
  env$STUDY_DIR <- file.path(PAPER_ROOT, dir, "linear")
  sys.source(file.path(env$STUDY_DIR, "tasks.R"), envir = env)
  env
}
pick <- trimws(strsplit(opt$studies, ",")[[1]])
pick <- vapply(pick, function(s) {
  if (grepl("^[0-9]+$", s)) STUDY_DIRS[as.integer(s)] else s
}, "")
stopifnot(all(pick %in% STUDY_DIRS))
studies <- lapply(setNames(pick, pick), load_study)

out_root <- if (nzchar(opt$results)) normalizePath(opt$results, mustWork = FALSE) else NULL
rep_dir <- function(study) {
  if (is.null(out_root)) {
    file.path(PAPER_ROOT, study, "linear", "results", "reps")
  } else {
    file.path(out_root, study, "reps")
  }
}
task_file <- function(study, setting, rep) {
  file.path(rep_dir(study), setting, sprintf("%s_r%04d.rds", setting, rep))
}

tasks <- do.call(rbind, lapply(names(studies), function(s) {
  st <- studies[[s]]$study_settings()
  stopifnot(!anyDuplicated(st$setting))
  st$row <- seq_len(nrow(st))
  if (nzchar(opt$settings)) st <- st[grepl(opt$settings, st$setting), , drop = FALSE]
  if (!nrow(st)) return(NULL)
  do.call(rbind, lapply(seq_len(nrow(st)), function(i) {
    reps <- if (nzchar(opt$reps)) eval(parse(text = opt$reps)) else
      studies[[s]]$study_reps(st[i, ])
    data.frame(study = s, row = st$row[i], setting = st$setting[i], rep = reps,
      cost = st$cost[i], stringsAsFactors = FALSE)
  }))
}))
if (is.null(tasks) || !nrow(tasks)) stop("no tasks")
tasks$file <- task_file(tasks$study, tasks$setting, tasks$rep)
tasks$dir <- dirname(tasks$file)
tasks <- tasks[order(-tasks$cost, tasks$study, tasks$setting, tasks$rep), ]
dirs <- unique(tasks$dir)
listing <- function(d) list.files(d, all.files = TRUE, no.. = TRUE)
by_dir <- function(df) split(df, factor(df$dir, levels = unique(df$dir)))

job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job,
  format(Sys.time(), "%Y%m%d-%H%M%S"), Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ",
  packageVersion("sulnet"), " from ", find.package("sulnet"), "; glmnet ",
  packageVersion("glmnet"), "; uniLasso ", packageVersion("uniLasso"), "; ",
  R.version.string)

## ------------------------------------------------------------ claims
read_owner <- function(lock) {
  o <- tryCatch(readLines(file.path(lock, "owner"), n = 1L, warn = FALSE),
    error = function(e) "", warning = function(w) "")
  if (length(o)) o else ""
}

## Start-up: remove claims of an earlier run of this SGE job (the job was
## rescheduled after an eviction), claims older than stale_hours, locks of
## replicates already saved, and temporary files older than an hour.
release_locks <- function(dirs, run, stale_hours) {
  n <- 0L
  for (d in dirs) {
    ent <- listing(d)
    tmp <- file.path(d, grep("\\.tmp[0-9]+$", ent, value = TRUE))
    if (length(tmp)) {
      age <- as.numeric(difftime(Sys.time(), file.mtime(tmp), units = "hours"))
      unlink(tmp[!is.na(age) & age > 1])
    }
    for (lock in file.path(d, grep("\\.lock$", ent, value = TRUE))) {
      owner <- read_owner(lock)
      age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
      earlier_run <- nzchar(owner) && owner != run$id &&
        sub(":.*", "", owner) == run$job && !startsWith(run$job, "local")
      if (file.exists(sub("\\.lock$", "", lock)) || earlier_run ||
          (!is.na(age) && age > stale_hours)) {
        if (identical(read_owner(lock), owner)) {
          unlink(lock, recursive = TRUE)
          n <- n + 1L
        }
      }
    }
  }
  n
}

claim <- function(file, run) {
  lock <- paste0(file, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) return(FALSE)
  if (file.exists(file)) {
    ## saved, and its lock released, after the directory was listed
    unlink(lock, recursive = TRUE)
    return(FALSE)
  }
  writeLines(run$id, file.path(lock, "owner"))
  TRUE
}

## the random-number generator is seeded from (study, setting, replicate)
task_seed <- function(task) {
  s <- utf8ToInt(paste(task$study, task$setting))
  (sum(s * seq_along(s)) %% 100000L) * 10000L + task$rep %% 10000L
}

run_one <- function(task) {
  env <- studies[[task$study]]
  t0 <- proc.time()[["elapsed"]]
  set.seed(task_seed(task))
  res <- tryCatch(
    env$run_task(env$study_settings()[task$row, ], task$rep),
    error = function(e) list(status = "error", error = conditionMessage(e))
  )
  if (is.null(res$status)) res$status <- "ok"
  res$study <- task$study
  res$setting <- task$setting
  res$rep <- task$rep
  res$seconds_total <- proc.time()[["elapsed"]] - t0
  res$versions <- versions()
  res$node <- Sys.info()[["nodename"]]
  res$run <- run$id
  tmp <- sprintf("%s.tmp%d", task$file, Sys.getpid())
  saveRDS(res, tmp)
  if (!file.rename(tmp, task$file)) stop("cannot rename ", tmp)
  res$status
}

## A worker passes over the settings in order. In each setting directory it
## lists the files, claims one replicate that is neither saved nor claimed
## (spread over the free ones by process id, to avoid collisions), runs it and
## lists again; it moves on when nothing is free (or after 20 lost races).
## Passes are repeated until one claims nothing.
worker <- function(w) {
  status <- character(0)
  k <- as.integer(Sys.getpid()) + 7919L * as.integer(w)
  repeat {
    claimed <- 0L
    for (g in groups) {
      fails <- 0L
      while (fails < 20L) {
        if (as.numeric(difftime(Sys.time(), start, units = "hours")) > max_hours) {
          return(status)
        }
        ent <- listing(g$dir[1])
        b <- basename(g$file)
        free <- which(!b %in% ent & !paste0(b, ".lock") %in% ent)
        if (!length(free)) break
        k <- k + 1L
        task <- g[free[k %% length(free) + 1L], ]
        if (!claim(task$file, run)) {
          fails <- fails + 1L
          next
        }
        claimed <- claimed + 1L
        st <- tryCatch(run_one(task),
          error = function(e) paste("save failed:", conditionMessage(e)))
        unlink(paste0(task$file, ".lock"), recursive = TRUE)
        status <- c(status, setNames(st, paste(task$setting, task$rep)))
      }
    }
    if (!claimed) break
  }
  status
}

## ------------------------------------------------------------ run
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
stale_hours <- as.numeric(opt$stale_hours)
max_hours <- as.numeric(opt$max_hours)
if (!as.logical(opt$dry)) {
  n_rel <- release_locks(dirs, run, stale_hours)
  if (n_rel) message("released ", n_rel, " claims (earlier run of this job, stale or saved)")
}
todo <- do.call(rbind, lapply(by_dir(tasks), function(g) {
  g[!basename(g$file) %in% listing(g$dir[1]), , drop = FALSE]
}))
rownames(todo) <- NULL
message(nrow(tasks), " tasks, ", nrow(todo), " still to run; studies: ",
  paste(names(studies), collapse = ", "))
if (as.logical(opt$dry)) {
  print(table(todo$study, useNA = "ifany"))
  print(head(todo[c("study", "setting", "rep", "cost")], 20))
  quit(save = "no")
}
if (!nrow(todo)) quit(save = "no")
groups <- by_dir(todo)

start <- Sys.time()
ncores <- as.integer(opt$ncores)
status <- if (ncores <= 1L) {
  list(worker(1L))
} else if (.Platform$OS.type == "unix") {
  parallel::mclapply(seq_len(ncores), worker, mc.cores = ncores,
    mc.preschedule = FALSE)
} else {
  cl <- parallel::makeCluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(common, root, pick) {
    suppressPackageStartupMessages({
      library(Matrix)
      library(glmnet)
      library(uniLasso)
      library(sulnet)
    })
    assign("PAPER_COMMON_DIR", common, envir = globalenv())
    assign("PAPER_ROOT", root, envir = globalenv())
    sys.source(file.path(common, "paper_lib.R"), envir = globalenv())
    sys.source(file.path(common, "designs.R"), envir = globalenv())
    NULL
  }, PAPER_COMMON_DIR, PAPER_ROOT, pick)
  parallel::clusterExport(cl, c("load_study", "pick", "groups", "run", "start",
    "max_hours", "listing", "claim", "task_seed", "run_one", "worker", "STUDY_DIRS"))
  parallel::clusterEvalQ(cl, {
    studies <- lapply(setNames(pick, pick), load_study)
    NULL
  })
  parallel::parLapply(cl, seq_len(ncores), function(w) worker(w))
}
status <- unlist(status)
bad <- status[status != "ok"]
message(sprintf("finished in %.1f min: %d tasks run here, %d not ok",
  as.numeric(difftime(Sys.time(), start, units = "mins")), length(status), length(bad)))
for (b in names(bad)) message("  ", b, ": ", bad[[b]])
