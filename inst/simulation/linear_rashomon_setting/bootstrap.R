## Build exactly the working-tree methods in an isolated directory.
## Run from the repository root; existing package installations are untouched.
study_dir <- file.path("inst", "simulation", "linear_rashomon_setting")
runtime_dir <- file.path(study_dir, ".runtime")
local_lib <- file.path(runtime_dir, "library")
dir.create(local_lib, recursive = TRUE, showWarnings = FALSE)
source_files <- c("DESCRIPTION", "NAMESPACE", list.files("R", full.names = TRUE),
                  list.files("src", pattern = "[.](f90|f|c|h)$|^Makevars", full.names = TRUE))
source_hashes <- tools::md5sum(source_files)
hash_file <- file.path(runtime_dir, "source_hashes.rds")
if (!file.exists(hash_file) || !identical(readRDS(hash_file), source_hashes)) {
  stage <- file.path(runtime_dir, "source")
  dir.create(stage, recursive = TRUE, showWarnings = FALSE)
  for (d in c("R", "src", "man")) {
    dir.create(file.path(stage, d), showWarnings = FALSE)
  }
  for (f in source_files) file.copy(f, file.path(stage, f), overwrite = TRUE)
  file.copy(list.files("man", full.names = TRUE), file.path(stage, "man"), overwrite = TRUE)
  log <- file.path(runtime_dir, "install.log")
  status <- system2(file.path(R.home("bin"), "R.exe"),
    c("CMD", "INSTALL", "--preclean", "--clean", "--no-multiarch",
      shQuote(paste0("--library=", normalizePath(local_lib))), shQuote(normalizePath(stage))),
    stdout = log, stderr = log)
  if (status != 0) stop(paste(readLines(log), collapse = "\n"))
  saveRDS(source_hashes, hash_file)
}
.libPaths(c(normalizePath(local_lib), .libPaths()))
suppressPackageStartupMessages({library(sulnet); library(glmnet); library(uniLasso)})
