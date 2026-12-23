## Summaries of the linear paper simulations (Studies 1-5).
##
## Usage (from any directory):
##   Rscript common/linear/summarize_linear.R [name=value ...]
## Arguments (all optional):
##   studies=1,2,3,4,5   studies to summarize (numbers or folder names)
##   results=<dir>       root of the replicate files when run_linear.R was
##                       given results=<dir> (default: each study's
##                       linear/results); the summaries are written next to
##                       the reps/ folder they read
##   ncores=1            parallel readers (Unix only)
## Each study's linear/summarize.R is sourced into its own environment with
##   REPS_DIR     the folder of its replicate files (reps/<setting>/*.rds)
##   OUT_DIR      where it writes its summaries
##   reps_of(s)   the replicate folder of study s (for shared references)
##   NCORES
## and the helpers of summary_lib.R. See the study READMEs for the files.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(studies = "1,2,3,4,5", results = "", ncores = "1")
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
suppressPackageStartupMessages(library(Matrix))
source(file.path(PAPER_COMMON_DIR, "paper_lib.R"))
source(file.path(PAPER_COMMON_DIR, "designs.R"))     # setting tables of tasks.R
source(file.path(PAPER_COMMON_DIR, "summary_lib.R"))

out_root <- if (nzchar(opt$results)) normalizePath(opt$results, mustWork = TRUE) else NULL
study_out <- function(study) {
  if (is.null(out_root)) file.path(PAPER_ROOT, study, "linear", "results") else
    file.path(out_root, study)
}
reps_of <- function(study) file.path(study_out(study), "reps")
NCORES <- as.integer(opt$ncores)

pick <- trimws(strsplit(opt$studies, ",")[[1]])
pick <- vapply(pick, function(s) if (grepl("^[0-9]+$", s)) STUDY_DIRS[as.integer(s)] else s, "")
stopifnot(all(pick %in% STUDY_DIRS))
for (s in pick) {
  message("== ", s)
  env <- new.env(parent = globalenv())
  env$STUDY_DIR <- file.path(PAPER_ROOT, s, "linear")
  env$REPS_DIR <- reps_of(s)
  env$OUT_DIR <- study_out(s)
  t0 <- Sys.time()
  sys.source(file.path(env$STUDY_DIR, "summarize.R"), envir = env)
  message(sprintf("   done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
