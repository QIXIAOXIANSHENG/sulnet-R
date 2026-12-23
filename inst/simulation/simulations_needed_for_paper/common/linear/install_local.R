## Install the package versions of the paper simulations into a private
## library, leaving the default library untouched:
##   sulnet 0.5.2 (this repository; the Argon runs used commit 4a46968),
##   glmnet >= 5.2 and uniLasso from CRAN (the Argon runs: glmnet 5.2,
##   uniLasso 2.11).
## Usage (from any directory):
##   Rscript common/linear/install_local.R [lib=<dir>] [source=<package dir or tarball>]
## Then run the simulations with that library first on the search path, e.g.
##   R_LIBS=<dir> Rscript common/linear/run_linear.R studies=1 reps=1 settings=^M5$
## (PowerShell: $env:R_LIBS = "<dir>"). run_linear.R warns if another sulnet
## version is loaded. Building sulnet from source needs a compiler (Rtools on
## Windows).
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else normalizePath("common/linear")
})
opt <- list(lib = path.expand("~/R/sulnet_paper_lib"),
  source = normalizePath(file.path(here, "..", "..", "..", "..", "..")))
for (a in args) {
  kv <- regmatches(a, regexpr("=", a), invert = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(opt)) stop("bad argument: ", a)
  opt[[kv[1]]] <- kv[2]
}
dir.create(opt$lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(opt$lib, .libPaths()))
desc <- file.path(opt$source, "DESCRIPTION")
if (dir.exists(opt$source) && file.exists(desc)) {
  v <- read.dcf(desc, fields = "Version")[1, 1]
  if (v != "0.5.2") warning("the package source is sulnet ", v, "; the simulations used 0.5.2")
}
install.packages(opt$source, lib = opt$lib, repos = NULL, type = "source")
repo <- "https://cloud.r-project.org"
need <- function(p, min) {
  have <- tryCatch(packageVersion(p, lib.loc = .libPaths()), error = function(e) NULL)
  is.null(have) || have < min
}
if (need("glmnet", "5.2")) install.packages("glmnet", lib = opt$lib, repos = repo)
if (need("uniLasso", "2.11")) install.packages("uniLasso", lib = opt$lib, repos = repo)
for (p in c("sulnet", "glmnet", "uniLasso", "Matrix")) {
  cat(p, as.character(packageVersion(p, lib.loc = .libPaths())), "\n")
}
cat("library:", normalizePath(opt$lib), "\n")
