## Install a pinned current GitHub commit of sulnet into a private R library.
## Usage: Rscript install_sulnet.R [library] [git_ref]

args <- commandArgs(trailingOnly = TRUE)
library_dir <- if (length(args) && nzchar(args[1L])) args[1L] else "Rlib"
git_ref <- if (length(args) >= 2L && nzchar(args[2L])) {
  args[2L]
} else {
  "3660e57d948a92ef961d4a646254cc0e7826556c"
}
dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
library_dir <- normalizePath(library_dir)

if (!requireNamespace("remotes", quietly = TRUE)) {
  stop("the remotes package must already be available")
}
message("installing QIXIAOXIANSHENG/sulnet-R@", git_ref, " into ", library_dir)
remotes::install_github(
  paste0("QIXIAOXIANSHENG/sulnet-R@", git_ref),
  lib = library_dir, dependencies = FALSE, upgrade = "never",
  force = TRUE, quiet = FALSE
)

.libPaths(c(library_dir, .libPaths()))
library(sulnet)
set.seed(1)
x <- matrix(rnorm(200), 20, 10)
y <- drop(x[, 1L] - x[, 2L] + rnorm(20))
fit <- suni2D(
  x, y, method = "zeta_tau", standardize = FALSE,
  nzeta = 5, ntau = 3, lambda.factor = 1e-3
)
stopifnot(inherits(fit, "suni2D"), length(fit$zeta) == 5L)

record <- c(
  paste("installed_at", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste("repository", "QIXIAOXIANSHENG/sulnet-R"),
  paste("git_commit", git_ref),
  paste("sulnet_version", as.character(packageVersion("sulnet"))),
  paste("R_version", R.version.string),
  paste("library", library_dir)
)
writeLines(record, file.path(library_dir, "sulnet_install.txt"))
message(paste(record, collapse = "\n"))

