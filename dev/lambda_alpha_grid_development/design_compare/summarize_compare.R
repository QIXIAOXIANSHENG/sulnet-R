## Summary tables of the lambda-alpha grid design comparison.
##   Rscript summarize_compare.R [results_dir] [out_file]
## Reads results/<model>_b<bbb>.rds (run_compare.R) and writes Markdown tables:
## timing, cv.min test error, the selected cells, and the calibration.
args <- commandArgs(trailingOnly = TRUE)
HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
res_dir <- if (length(args) >= 1L) args[1L] else file.path(HERE, "results")
out_file <- if (length(args) >= 2L) args[2L] else file.path(HERE, "summary_tables.md")

files <- list.files(res_dir, pattern = "^[a-z]+[0-9]+_b[0-9]+[.]rds$",
  full.names = TRUE)
res <- lapply(files, readRDS)
## Gaussian and binomial replicates carry different criteria: fill the
## missing ones with NA
parts <- lapply(res, function(r) {
  cbind(model = r$model, b = r$b, node = r$node, r$info,
    stringsAsFactors = FALSE)
})
cols <- unique(unlist(lapply(parts, names)))
info <- do.call(rbind, lapply(parts, function(p) {
  p[setdiff(cols, names(p))] <- NA
  p[cols]
}))
calib <- do.call(rbind, lapply(res, function(r) {
  cbind(model = r$model, b = r$b, r$calib, stringsAsFactors = FALSE)
}))
model_order <- c("lin1", "lin4", "lin6", "lin8", "bin1", "bin8")
models <- intersect(model_order, unique(info$model))
methods <- c("la_rect", "la_ratio", "zt_rect", "la_old")
err_col <- function(m) if (startsWith(m, "lin")) "rpe" else "rpe_kl"

wide <- function(m, col) {
  x <- info[info$model == m, ]
  bs <- sort(unique(x$b))
  sapply(methods, function(me) {
    y <- x[x$method == me, ]
    y[[col]][match(bs, y$b)]
  })
}
mse <- function(v) {
  v <- v[is.finite(v)]
  sprintf("%.4f (%.4f)", mean(v), sd(v) / sqrt(length(v)))
}
fmt <- function(v, d = 2) formatC(v, format = "f", digits = d)
md_table <- function(df) {
  c(paste("|", paste(names(df), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|"),
    apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}

out <- c("# Summary tables", "",
  sprintf("%d replicates read from %s.", length(res), basename(res_dir)), "")

## ---- timing ----
tt <- do.call(rbind, lapply(models, function(m) {
  s <- wide(m, "seconds")
  cal <- calib$seconds[calib$model == m]
  ratio <- s[, "la_rect"] / s[, "la_ratio"]
  np <- wide(m, "npass_full")
  data.frame(
    model = m, n = nrow(s),
    calib_s = fmt(median(cal)),
    la_rect_s = fmt(median(s[, "la_rect"])),
    la_ratio_s = fmt(median(s[, "la_ratio"])),
    ratio_median = fmt(median(ratio)),
    ratio_IQR = paste0(fmt(quantile(ratio, 0.25)), "-", fmt(quantile(ratio, 0.75))),
    rect_slower = sprintf("%d/%d", sum(ratio > 1), length(ratio)),
    pass_ratio = fmt(median(np[, "la_rect"] / np[, "la_ratio"])),
    zt_rect_s = fmt(median(s[, "zt_rect"])),
    la_old_s = fmt(median(s[, "la_old"]))
  )
}))
out <- c(out, "## Time", "",
  "Medians over replicates, in seconds, of one cv.suni2D call (full-data fit",
  "plus 10 fold fits). calib_s is the sign-constrained calibration fit that",
  "both new designs need. ratio = la_rect / la_ratio CV time per replicate;",
  "pass_ratio = the same for the full-data coordinate-descent passes.", "",
  md_table(tt), "")

## ---- cv.min test error ----
te <- do.call(rbind, lapply(models, function(m) {
  e <- wide(m, err_col(m))
  dd <- e[, "la_rect"] - e[, "la_ratio"]
  dz <- e[, "la_ratio"] - e[, "zt_rect"]
  data.frame(
    model = m, criterion = err_col(m),
    la_rect = mse(e[, "la_rect"]), la_ratio = mse(e[, "la_ratio"]),
    zt_rect = mse(e[, "zt_rect"]), la_old = mse(e[, "la_old"]),
    rect_minus_ratio = mse(dd),
    rect_better = sprintf("%d/%d/%d", sum(dd < -1e-12), sum(abs(dd) <= 1e-12),
      sum(dd > 1e-12)),
    ratio_minus_zt = mse(dz)
  )
}))
out <- c(out, "## cv.min test error", "",
  "Mean (standard error) over replicates of the test error at the CV minimum:",
  "rpe (Gaussian, relative prediction error) or rpe_kl (binomial, KL",
  "divergence relative to the entropy). rect_minus_ratio is the paired",
  "difference la_rect - la_ratio; rect_better counts replicates where la_rect",
  "is lower / tied / higher.", "",
  md_table(te), "")

## ---- CV loss at the minimum (same folds) ----
cv <- do.call(rbind, lapply(models, function(m) {
  c_ <- wide(m, "cvm_min")
  data.frame(model = m,
    rect_minus_ratio = mse(c_[, "la_rect"] - c_[, "la_ratio"]),
    ratio_minus_zt = mse(c_[, "la_ratio"] - c_[, "zt_rect"]),
    rect_lower = sprintf("%d/%d", sum(c_[, "la_rect"] < c_[, "la_ratio"] - 1e-12),
      nrow(c_)))
}))
out <- c(out, "## CV loss at the minimum", "",
  "Paired differences of the minimum mean CV loss (same folds).", "",
  md_table(cv), "")

## ---- selected cells ----
sc <- do.call(rbind, lapply(models, function(m) {
  x <- info[info$model == m, ]
  f <- function(me, col) mean(x[[col]][x$method == me])
  data.frame(model = m,
    rect_below_zpath = fmt(f("la_rect", "sel_below_zpath")),
    old_below_zpath = fmt(f("la_old", "sel_below_zpath")),
    rect_at_rmax = fmt(f("la_rect", "sel_at_rmax")),
    ratio_at_rmax = fmt(f("la_ratio", "sel_at_rmax")),
    support_rect = fmt(f("la_rect", "support"), 1),
    support_ratio = fmt(f("la_ratio", "support"), 1),
    support_zt = fmt(f("zt_rect", "support"), 1),
    na_cells_rect = fmt(f("la_rect", "ncell_na"), 1),
    na_cells_ratio = fmt(f("la_ratio", "ncell_na"), 1),
    warn_rect = sum(x$nwarn[x$method == "la_rect"] > 0),
    warn_ratio = sum(x$nwarn[x$method == "la_ratio"] > 0))
}))
out <- c(out, "## Selected cells", "",
  "Share of replicates whose cv.min cell has a positive penalty below the",
  "zeta path (below_zpath; la_old uses the same zeta_min) or lies in the",
  "largest-ratio column (at_rmax); mean support; mean number of uncomputed",
  "cells; replicates with warnings.", "",
  md_table(sc), "")

## ---- calibration ----
cb <- do.call(rbind, lapply(models, function(m) {
  x <- calib[calib$model == m, ]
  data.frame(model = m,
    rmax_median = fmt(median(x$rmax)),
    rmax_range = paste0(fmt(min(x$rmax)), "-", fmt(max(x$rmax))),
    fallback = sum(x$fallback),
    rows_ok = paste0(min(x$nrow_ok), "-", max(x$nrow_ok)),
    lmax_over_2zmax = fmt(median(x$lambda_max / (2 * x$zmax)), 3),
    zeta_at_corner = fmt(median(2 * x$zmin / (1 + x$rmax) / x$zmin), 4))
}))
out <- c(out, "## Calibration", "",
  "r_max = 1 + max_k tau.sat_k / zeta_k; fallback = replicates with every",
  "tau.sat 0 (r_max set to 2); rows_ok = zeta rows with a known tau.sat;",
  "lmax_over_2zmax = la_rect's top lambda over 2 zeta_max; zeta_at_corner =",
  "positive penalty of la_rect's lowest-lambda, largest-alpha cell over",
  "zeta_min (median).", "",
  md_table(cb), "")

writeLines(out, out_file)
cat(out, sep = "\n")
saveRDS(list(info = info, calib = calib), file.path(dirname(out_file),
  "all_results.rds"))
