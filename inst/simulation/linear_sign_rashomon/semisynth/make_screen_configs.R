## Screen configurations: one correlation matrix per real dataset (real_sigma)
## times coefficient families times n times SNR. Writes <out>/configs.rds:
##   sources  per dataset: Sigma, chol factor R, columns, info, ridge fit,
##            sign prior (sign-prior datasets)
##   tasks    one per (source, coefficient vector): beta_raw and the designs
##            (n x SNR) run together by one screen task
## Usage (on Argon, from the semisynth folder):
##   Rscript make_screen_configs.R <real_prepared_dir> <sign_prepared_dir> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
SS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(SS_DIR, "semisynth_lib.R"))
real_dir <- args[1]
sign_dir <- args[2]
out_dir <- if (length(args) >= 3L) args[3] else file.path(SS_DIR, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(glmnet))

N_MULT <- c(2, 5)
N_MIN <- c(100L, 250L)   # floor of each n multiple, so the two n differ for small p
N_MAX <- 2000L
SNRS <- c(1, 5, 20)
SPARSE_SHARE <- 0.2
U_LOW <- 0.25

files <- c(list.files(file.path(real_dir, c("gaussian", "binomial")), "\\.rds$", full.names = TRUE),
  list.files(file.path(sign_dir, c("gaussian", "binomial")), "\\.rds$", full.names = TRUE))
sources <- list()
for (f in files) {
  dat <- readRDS(f)
  origin <- if (startsWith(normalizePath(f), normalizePath(sign_dir))) "sign" else "real"
  sid <- paste0(origin, ":", dat$family, ":", dat$id)
  rs <- real_sigma(dat$x, seed = sum(utf8ToInt(dat$id)))
  if (ncol(rs$Sigma) < 3L) {
    message("skip ", sid, ": ", ncol(rs$Sigma), " columns")
    next
  }
  xs <- scale(dat$x[, rs$cols, drop = FALSE])
  set.seed(sum(utf8ToInt(dat$id)))
  ridge <- if (dat$family == "gaussian") {
    cv.glmnet(xs, as.numeric(scale(dat$y)), alpha = 0, nfolds = 10)
  } else {
    cv.glmnet(xs, dat$y, alpha = 0, nfolds = 10, family = "binomial")
  }
  b_ridge <- as.numeric(coef(ridge, s = "lambda.min"))[-1L]
  prior <- if (!is.null(dat$prior)) unname(dat$prior[rs$cols]) else NULL
  sources[[sid]] <- list(id = sid, name = dat$name, origin = origin, family = dat$family,
    n_real = nrow(dat$x), p_real = ncol(dat$x), Sigma = rs$Sigma, R = chol(rs$Sigma),
    cols = rs$cols, subset = rs$subset, info = sigma_info(rs$Sigma), ridge = b_ridge,
    prior = prior)
  message(sprintf("%-50s p %3d (of %5d)%s max|r| %.3f max VIF %9.1f", sid, ncol(rs$Sigma),
    ncol(dat$x), if (rs$subset) " subset" else "", sources[[sid]]$info[["max_abs_r"]],
    sources[[sid]]$info[["max_vif"]]))
}

tasks <- list()
add_task <- function(src, fam, draw, b) {
  if (all(b == 0)) return(invisible())
  t <- length(tasks) + 1L
  p <- length(b)
  ns <- pmin(pmax(N_MULT * p, N_MIN), N_MAX)
  des <- list()
  for (ni in seq_along(ns)) for (snr in SNRS) {
    des[[length(des) + 1L]] <- list(
      name = sprintf("%s|%s%d|n%d|snr%g", src$id, fam, draw, ns[ni], snr),
      n = as.integer(ns[ni]), snr = snr, seed = 7e8 + 1000 * t + 200 * (ni - 1L))
  }
  tasks[[t]] <<- list(task = t, source = src$id, beta_family = fam, draw = draw,
    beta_raw = b, designs = des)
}
for (src in sources) {
  p <- ncol(src$Sigma)
  s <- max(3L, ceiling(SPARSE_SHARE * p))
  set.seed(sum(utf8ToInt(src$id)) + 17L)
  for (k in 1:2) add_task(src, "dense_norm", k, rnorm(p))
  for (k in 1:2) {
    b <- double(p)
    b[sample.int(p, min(s, p))] <- rnorm(min(s, p))
    add_task(src, "sparse_norm", k, b)
  }
  for (k in 1:2) {
    b <- double(p)
    j <- sample.int(p, min(s, p))
    b[j] <- sample(c(-1, 1), length(j), TRUE) * runif(length(j), U_LOW, 1)
    add_task(src, "sparse_unif", k, b)
  }
  add_task(src, "ridge", 1L, src$ridge)
  if (!is.null(src$prior) && any(src$prior != 0)) {
    for (k in 1:2) {
      b <- src$prior * runif(p, U_LOW, 1)
      add_task(src, "prior_unif", k, b)
    }
  }
}
saveRDS(list(sources = sources, tasks = tasks,
  settings = list(N_MULT = N_MULT, N_MIN = N_MIN, N_MAX = N_MAX, SNRS = SNRS,
    SPARSE_SHARE = SPARSE_SHARE, U_LOW = U_LOW)),
  file.path(out_dir, "configs.rds"))
message(length(sources), " sources, ", length(tasks), " tasks, ",
  sum(vapply(tasks, function(t) length(t$designs), 0L)), " designs")
