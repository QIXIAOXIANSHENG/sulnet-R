## Driver of the semi-synthetic simulation. One task = one (design, replicate):
## every method on the same simulated data. Saved as
## <rep_dir>/<design>/r<rrr>.rds; claims as in the real-data rerun.
## Usage, from the study root (the folder with inst/ and prepared_sign/):
##   Rscript inst/sign_prior_data/simulation/run_sim.R <sim_designs.rds> <reps> <ncores> \
##     <rep_dir> [stale_hours] [design filter (comma list or all)]
args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i && nzchar(args[i])) args[i] else default
designs <- readRDS(args[1])
reps <- as.integer(eval(parse(text = arg(2, "1:100"))))
ncores <- as.integer(arg(3, "1"))
rep_dir <- arg(4, "results/sim_reps")
stale_hours <- as.numeric(arg(5, "12"))
filt <- arg(6, "all")
if (filt != "all") designs <- designs[names(designs) %in% strsplit(filt, ",")[[1]]]
## optional 7th argument: "sp" runs only the supplementary sign.penalty =
## "prior" variants (SIM_METHODS_SP), saved in their own <rep_dir>
meth_set <- arg(7, "main")
suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
for (f in c("inst/simulation/compare_linear.R", "inst/true_data_argon/real_data_lib.R",
  "inst/sign_prior_data/sign_data_lib.R", "inst/sign_prior_data/simulation/sim_lib.R")) source(f)
job <- Sys.getenv("JOB_ID", paste0("local-", Sys.getpid()))
run <- list(job = job, id = sprintf("%s:%s-%d", job, format(Sys.time(), "%Y%m%d-%H%M%S"),
  Sys.getpid()))
message("run ", run$id, " on ", Sys.info()[["nodename"]], "; sulnet ", packageVersion("sulnet"),
  " (", packageDescription("sulnet")$RemoteSha, "); ", R.version.string)

dats <- list()
for (d in designs) {
  key <- paste(d$family, d$dataset)
  if (is.null(dats[[key]])) dats[[key]] <- readRDS(file.path("prepared_sign", d$family,
    paste0(d$dataset, ".rds")))
}
tasks <- list()
for (d in designs) {
  dir.create(file.path(rep_dir, d$id), recursive = TRUE, showWarnings = FALSE)
  dat <- dats[[paste(d$family, d$dataset)]]
  cost <- nrow(dat$x) * ncol(dat$x)
  for (r in reps) {
    file <- file.path(rep_dir, d$id, sprintf("r%03d.rds", r))
    if (!file.exists(file)) tasks[[length(tasks) + 1L]] <- list(id = d$id, rep = r,
      file = file, cost = cost)
  }
}
tasks <- tasks[order(-vapply(tasks, `[[`, 0, "cost"), vapply(tasks, `[[`, 0L, "rep"))]
message(length(designs), " designs: ", length(tasks), " tasks not done, ", ncores, " cores")

one <- function(tk) {
  if (!claim_task(tk$file, run, stale_hours)) return("skipped")
  on.exit(unlink(paste0(tk$file, ".lock"), recursive = TRUE), add = TRUE)
  tryCatch({
    d <- designs[[tk$id]]
    t0 <- proc.time()[["elapsed"]]
    dat <- dats[[paste(d$family, d$dataset)]]
    res <- if (meth_set == "sp") {
      sim_rep(d, dat, tk$rep, methods = SIM_METHODS_SP)
    } else {
      sim_rep(d, dat, tk$rep)
    }
    out <- list(design = tk$id, rep = tk$rep, res = res,
      seconds = proc.time()[["elapsed"]] - t0, node = Sys.info()[["nodename"]], job = run$id)
    tmp <- sprintf("%s.tmp%d", tk$file, Sys.getpid())
    saveRDS(out, tmp)
    if (!file.rename(tmp, tk$file)) stop("cannot rename ", tmp)
    "ok"
  }, error = function(e) sprintf("%s r%d: %s", tk$id, tk$rep, conditionMessage(e)))
}
t0 <- Sys.time()
status <- if (ncores > 1L && .Platform$OS.type == "unix") {
  parallel::mclapply(tasks, one, mc.cores = ncores, mc.preschedule = FALSE)
} else {
  lapply(tasks, one)
}
status <- unlist(status)
errs <- status[!status %in% c("ok", "skipped")]
message(sprintf("finished in %.1f min: %d run here, %d skipped, %d not saved",
  as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(status == "ok"),
  sum(status == "skipped"), length(errs)))
for (e in errs) message("  ", e)
