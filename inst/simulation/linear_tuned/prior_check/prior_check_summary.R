## Summary of prior_check.R: the suni2D prior variants next to the rows of
## the main run (../reps) on the same replicates.
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_tuned/prior_check/prior_check_summary.R [out_dir]
## Writes <out_dir>/prior_check_results.rds (B x methods x criteria per model)
## and prints the tables.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[1L] else "inst/simulation/linear_tuned/prior_check"
main_dir <- "inst/simulation/linear_tuned/reps"
main_rows <- c("suni2D_uni", "suni2D_lasso", "suni2D_enet", "adalasso_lasso")
variants <- c("lasso_sp", "enet_sp", "lasso_max", "lasso_max_sp", "lasso_excl")
crit_names <- c("sse", "rpe", "support", "sign", "tpr", "fpr")

files <- list.files(file.path(out_dir, "reps"), pattern = "^m[0-9]+_b[0-9]+_.*[.]rds$")
info <- data.frame(
  file = files,
  k = as.integer(sub("^m([0-9]+)_.*", "\\1", files)),
  b = as.integer(sub("^m[0-9]+_b([0-9]+)_.*", "\\1", files)),
  v = sub("^m[0-9]+_b[0-9]+_(.*)[.]rds$", "\\1", files),
  stringsAsFactors = FALSE
)

## reproduction check: the "lasso" variant against the main run's suni2D_lasso
chk <- info[info$v == "lasso", ]
for (i in seq_len(nrow(chk))) {
  a <- readRDS(file.path(out_dir, "reps", chk$file[i]))$crit
  m <- readRDS(file.path(main_dir, sprintf("m%d_b%03d.rds", chk$k[i], chk$b[i])))$crit["suni2D_lasso", ]
  cat(sprintf("check model %d replicate %d: max |difference| from the main run %.2g\n",
    chk$k[i], chk$b[i], max(abs(a - m))))
}

res <- list()
for (k in sort(unique(info$k))) {
  ## replicates with every variant finished
  bs <- sort(unique(info$b[info$k == k]))
  bs <- bs[vapply(bs, function(b) all(variants %in% info$v[info$k == k & info$b == b]), NA)]
  if (!length(bs)) next
  arr <- array(NA_real_, c(length(bs), length(main_rows) + length(variants), 6),
    list(NULL, c(main_rows, variants), crit_names))
  secs <- matrix(NA_real_, length(bs), length(variants), dimnames = list(NULL, variants))
  tun <- list()
  for (j in seq_along(bs)) {
    b <- bs[j]
    arr[j, main_rows, ] <- readRDS(file.path(main_dir, sprintf("m%d_b%03d.rds", k, b)))$crit[main_rows, ]
    for (v in variants) {
      r <- readRDS(file.path(out_dir, "reps", sprintf("m%d_b%03d_%s.rds", k, b, v)))
      arr[j, v, ] <- r$crit
      secs[j, v] <- r$seconds
      tun[[v]] <- rbind(tun[[v]], c(r$tuning, r$prior))
    }
  }
  res[[as.character(k)]] <- list(reps = bs, raw = arr, seconds = secs, tuning = tun)
}
saveRDS(res, file.path(out_dir, "prior_check_results.rds"))

fmt <- function(m, s) sprintf("%.3f (%.3f)", m, s)
cat("\nMean (se) over the replicates; n = number of replicates\n")
for (cr in c("rpe", "tpr", "fpr", "support")) {
  cat("\n##", cr, "\n")
  tab <- t(vapply(res, function(r) {
    x <- r$raw[, , cr, drop = FALSE][, , 1]
    fmt(colMeans(x), apply(x, 2, sd) / sqrt(nrow(x)))
  }, character(length(main_rows) + length(variants))))
  colnames(tab) <- c(main_rows, variants)
  print(noquote(cbind(n = vapply(res, function(r) length(r$reps), 0L), tab)))
}
cat("\n## paired rpe difference from suni2D_lasso: mean (se), share of replicates better\n")
tab <- t(vapply(res, function(r) {
  x <- r$raw[, , "rpe"]
  d <- x[, c("suni2D_uni", variants, "adalasso_lasso")] - x[, "suni2D_lasso"]
  sprintf("%+.3f (%.3f) %3.0f%%", colMeans(d), apply(d, 2, sd) / sqrt(nrow(d)),
    100 * colMeans(d < 0))
}, character(length(variants) + 2L)))
colnames(tab) <- c("suni2D_uni", variants, "adalasso_lasso")
print(noquote(tab))
cat("\n## selected sign penalty (% no conflict / tau = 0 / interior / saturated) and % zeta at the grid end\n")
cls <- function(t) {
  cat4 <- ifelse(t[, "tau.sat"] == 0, 1L, ifelse(t[, "tau"] == 0, 2L,
    ifelse(t[, "tau"] >= t[, "tau.sat"], 4L, 3L)))
  sprintf("%s; %.0f", paste(round(100 * tabulate(cat4, 4) / nrow(t)), collapse = "/"),
    100 * mean(t[, "izeta"] == t[, "nzeta"]))
}
print(noquote(t(vapply(res, function(r) vapply(r$tuning, cls, ""), character(length(variants))))))
cat("\n## median seconds per fit\n")
print(t(vapply(res, function(r) apply(r$seconds, 2, median), numeric(length(variants)))))
