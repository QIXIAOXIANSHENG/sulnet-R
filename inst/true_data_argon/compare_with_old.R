## Compare the rerun with the old results, split by split, and summarize it.
## Run from the package root after the new results are in place:
##   Rscript inst/true_data_argon/compare_with_old.R <old_root> <new_root> [out]
## old_root and new_root each contain linear_true_data/results and
## binomial_true_data/results (old_root: for example a git worktree of the
## commit before the rerun). Writes <out> (default
## inst/true_data_argon/rerun_summary.csv) and prints
##   1. rows that run unchanged code: the largest absolute difference from the
##      old row over all splits. Binomial: 0 up to platform rounding (the old
##      rows were computed on Windows, the new ones on Linux; credit_approval
##      differs by 1 in the support of 12 split-method pairs, with the same
##      error). Linear uniLasso_loo now runs with lambda.min.ratio = 1e-4 and
##      fdev = 0, so it matches the old row only where these do not matter
##      (n > p and a full-length path); it differs on Koussounadis2014,
##      Scheetz2006, brca1 (p > n) and naval, miami (path stopped early).
##   2. per dataset, the mean error of every plotted method relative to lasso,
##      and the best method.

args <- commandArgs(trailingOnly = TRUE)
old_root <- args[1]
new_root <- args[2]
out_file <- if (length(args) >= 3) args[3] else
  "inst/true_data_argon/rerun_summary.csv"
source("inst/simulation/plot_real_data.R") # read_real_results
plot_methods <- c(
  "suni2D_zeta_tau", "suni2D_lambda_alpha", "suni2D_sum_rate",
  "suni2D_zeta_tau_std", "suni2D_lambda_alpha_std", "suni2D_sum_rate_std",
  "uniLasso", "uniLasso_loo", "lasso", "adalasso_uni", "adalasso_lasso"
)
same_code <- list(
  binomial = c(lasso = "lasso", uniLasso_loo = "uniLasso",
    adalasso_uni_naive = "adalasso_uni", adalasso_lasso_naive = "adalasso_lasso"),
  linear = c(uniLasso_loo = "uniLasso")
)

rows <- list()
for (fam in c("linear", "binomial")) {
  old <- read_real_results(file.path(old_root, paste0(fam, "_true_data"),
    "results"))
  new <- read_real_results(file.path(new_root, paste0(fam, "_true_data"),
    "results"))
  err <- if (fam == "linear") "mse" else "misclass"
  cat("\n==", fam, ": unchanged-code rows, max |new - old| over splits",
    "(error, support); NA = failed in one of the two\n")
  for (name in names(new)) {
    if (is.null(old[[name]])) next
    d <- sapply(names(same_code[[fam]]), function(m) {
      o <- sapply(old[[name]]$raw, function(r) r[same_code[[fam]][[m]], c(err, "support")])
      n <- sapply(new[[name]]$raw, function(r) r[m, c(err, "support")])
      if (all(is.na(n)) && all(is.na(o))) return("all NA in both")
      dmax <- function(i) max(c(-Inf, abs(n[i, ] - o[i, ])), na.rm = TRUE)
      sprintf("%.2g/%g%s", dmax(1), dmax(2),
        if (any(is.na(n) != is.na(o))) " NA-mismatch" else "")
    })
    cat(sprintf("%-36s %s\n", name, paste(names(d), d, collapse = "  ")))
  }

  for (name in names(new)) {
    r <- new[[name]]
    m <- r$mean[plot_methods, err]
    rows[[length(rows) + 1L]] <- data.frame(
      family = fam, dataset = name, n = r$info[["n"]], p = r$info[["p"]],
      method = plot_methods, mean = m, se = r$se[plot_methods, err],
      rel_to_lasso = m / m[["lasso"]], n_ok = r$n_ok[plot_methods],
      support = r$mean[plot_methods, "support"],
      old_mean = if (!is.null(old[[name]])) {
        old_names <- c(suni2D_zeta_tau_std = "suni2D_zeta_tau",
          suni2D_lambda_alpha_std = "suni2D_lambda_alpha",
          suni2D_sum_rate_std = "suni2D_sum_rate", uniLasso_loo = "uniLasso",
          lasso = "lasso",
          adalasso_uni = if (fam == "linear") "adalasso_uni" else NA,
          adalasso_lasso = if (fam == "linear") "adalasso_lasso" else NA)
        sapply(plot_methods, function(pm) {
          on <- old_names[pm]
          if (is.na(on) || is.null(on)) NA else old[[name]]$mean[on, err]
        })
      } else NA,
      row.names = NULL
    )
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, out_file, row.names = FALSE)

cat("\n== mean error relative to lasso (1 = lasso); * = best plotted method\n")
short <- c("zt", "la", "sr", "zt_s", "la_s", "sr_s", "uL", "uL_loo", "lasso",
  "a_uni", "a_las")
for (fam in c("linear", "binomial")) {
  cat("\n", fam, "\n", sprintf("%-28s", "dataset"),
    paste(sprintf("%7s", short), collapse = ""), "\n")
  for (name in unique(tab$dataset[tab$family == fam])) {
    t <- tab[tab$family == fam & tab$dataset == name, ]
    best <- which.min(t$mean)
    cells <- sprintf("%6.3f%s", t$rel_to_lasso, ifelse(seq_len(nrow(t)) == best, "*", " "))
    cells[is.na(t$rel_to_lasso)] <- "     NA "
    cat(sprintf("%-28s", substr(name, 1, 28)), paste(cells, collapse = ""), "\n")
  }
}
