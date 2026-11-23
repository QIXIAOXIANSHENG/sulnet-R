## Summarize the grid comparison.
##
## Usage: Rscript summarize_grid_compare.R out_dir
## Reads out_dir/reps/*.rds and writes out_dir/summary.rds and
## out_dir/tables.md.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results"
files <- list.files(file.path(out_dir, "reps"), "\\.rds$", full.names = TRUE)
if (!length(files)) stop("no replicate files in ", out_dir)
reps <- lapply(files, readRDS)

METHOD_LABEL <- c(
  rect21 = "rectangular (21 tau)",
  frac21 = "fraction of tau_sat (21)",
  neg21 = "neg. threshold, M = 20 (21), per-fold",
  neg21abs = "neg. threshold, M = 20 (21), full-data pairs",
  neg7 = "neg. threshold, M = 6 (7), per-fold",
  baseline_rows = "tau = 0 and tau = inf rows only"
)

fmt <- function(x, digits = 3) {
  out <- formatC(x, digits = digits, format = "g")
  out[is.na(x)] <- "NA"
  trimws(out)
}
mse <- function(x) {
  x <- x[is.finite(x)]
  sprintf("%s (%s)", fmt(mean(x)), fmt(sd(x) / sqrt(length(x)), 2))
}
pct <- function(x) sprintf("%.0f%%", 100 * mean(x, na.rm = TRUE))

setting_ids <- unique(vapply(reps, function(r) r$setting$id, ""))
lines <- character()
long <- list()
for (sid in setting_ids) {
  rr <- Filter(function(r) r$setting$id == sid, reps)
  st <- rr[[1L]]$setting
  ideal <- do.call(rbind, lapply(rr, `[[`, "ideal"))
  base <- do.call(rbind, lapply(rr, `[[`, "baseline"))
  meth <- names(rr[[1L]]$methods)
  M <- lapply(meth, function(m) do.call(rbind, lapply(rr, function(r) r$methods[[m]])))
  names(M) <- meth
  ## Region measures on the common coordinates (zeta row k, s in tenths):
  ## cells of the 1-SE set, and how many s-tenths an average row reaches.
  cell_stats <- function(r, m) {
    pr <- if (m == "baseline_rows") {
      z <- r$pairs$neg21
      z[z$pos == 0L | is.infinite(z$tau), , drop = FALSE]
    } else r$pairs[[m]]
    bin <- pmin(floor(pr$s * 10), 9L)
    inR <- pr$cvm <= r$baseline[["thr_1se"]]
    c(R_cells = nrow(unique(cbind(pr$k, bin)[inR, , drop = FALSE])),
      row_bins = mean(tapply(bin, pr$k, function(v) length(unique(v)))))
  }
  for (m in meth) {
    M[[m]] <- cbind(M[[m]], do.call(rbind, lapply(rr, cell_stats, m = m)))
  }
  for (m in meth) {
    long[[length(long) + 1L]] <- data.frame(setting = sid,
      b = vapply(rr, `[[`, 0L, "b"), method = m, M[[m]],
      ideal_rpe = ideal[, "rpe"], ideal_k = ideal[, "k"], ideal_s = ideal[, "s"],
      base_rpe = base[, "base_rpe"], tau0_rpe = base[, "tau0_rpe"],
      strict_rpe = base[, "strict_rpe"], check.names = FALSE)
  }

  lines <- c(lines, sprintf("## %s (n = %d, p = %d, s = %d, SNR = %s; %d reps)",
    sid, st$n, st$p, st$s, format(st$snr, big.mark = ","), length(rr)), "")
  lines <- c(lines,
    sprintf(paste0("Ideal (dense full-data grid) RPE %s; oracle tau = 0 row %s; ",
      "oracle tau = inf row %s. Ideal tau: zero %s, interior %s, strict %s. ",
      "CV baseline is tau = 0 in %s of reps (mean RPE: tau = 0 row %s, ",
      "tau = inf row %s). Median seconds per rep %s."),
      mse(ideal[, "rpe"]), mse(ideal[, "rpe_tau0"]), mse(ideal[, "rpe_strict"]),
      pct(ideal[, "zero"]), pct(ideal[, "interior"]), pct(ideal[, "strict"]),
      pct(base[, "base_is_tau0"]), fmt(mean(base[, "tau0_rpe"])),
      fmt(mean(base[, "strict_rpe"])),
      fmt(median(vapply(rr, `[[`, 0, "seconds")))), "")

  ## Table A: closeness to the ideal penalties
  lines <- c(lines, "Closeness to the ideal penalties (CV-selected model):", "",
    paste("| grid | CV RPE | CV RPE / ideal | within 5% of ideal |",
      "grid-oracle RPE / ideal | CV minus tau=0 row | CV minus tau=inf row |",
      "CV minus rectangular |",
      "sel. interior | abs(k - k*) | abs(s - s*) |"),
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
  rows_A <- setdiff(meth, "baseline_rows")
  for (m in rows_A) {
    x <- M[[m]]
    lines <- c(lines, sprintf(
      "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
      METHOD_LABEL[[m]], fmt(mean(x[, "sel_rpe"])),
      fmt(mean(x[, "sel_rpe"] / ideal[, "rpe"])),
      pct(x[, "sel_rpe"] <= 1.05 * ideal[, "rpe"]),
      fmt(mean(x[, "grid_oracle_rpe"] / ideal[, "rpe"]), 4),
      mse(x[, "sel_rpe"] - base[, "tau0_rpe"]),
      mse(x[, "sel_rpe"] - base[, "strict_rpe"]),
      if (m == "rect21") "-" else mse(x[, "sel_rpe"] - M$rect21[, "sel_rpe"]),
      pct(x[, "sel_interior"]),
      fmt(mean(abs(x[, "sel_k"] - ideal[, "k"]))),
      fmt(mean(abs(x[, "sel_s"] - ideal[, "s"])))))
  }
  lines <- c(lines, "")

  ## Table B: the 1-SE equivalence (Rashomon) set of the better baseline
  lines <- c(lines,
    "Models within 1 SE of the better baseline's CV error (full-data fits):", "",
    paste("| grid | points | share of grid | zeta rows | interior points |",
      "(k, s) cells | s-tenths per grid row |",
      "sign patterns | max sign changes | mean sign changes |",
      "variables ever changed | max negative coefs | conflict coef negative |",
      "s range | worst RPE / ideal |"),
    "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
  for (m in meth) {
    x <- M[[m]]
    lines <- c(lines, sprintf(
      "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s-%s | %s |",
      METHOD_LABEL[[m]], fmt(mean(x[, "n_R"])), pct(x[, "frac_R"]),
      fmt(mean(x[, "R_rows"])), fmt(mean(x[, "R_interior"])),
      fmt(mean(x[, "R_cells"])), fmt(mean(x[, "row_bins"])),
      fmt(mean(x[, "R_sign_patterns"])), fmt(mean(x[, "R_twist_max"])),
      fmt(mean(x[, "R_twist_mean"])), fmt(mean(x[, "R_twisted_vars"])),
      fmt(mean(x[, "R_neg_max"])), pct(x[, "R_conflict_neg"]),
      fmt(mean(x[, "R_s_min"]), 2), fmt(mean(x[, "R_s_max"]), 2),
      fmt(mean(x[, "R_rpe_max"] / ideal[, "rpe"]))))
  }
  lines <- c(lines, "")
}
long <- do.call(rbind, long)
saveRDS(long, file.path(out_dir, "summary.rds"))
writeLines(lines, file.path(out_dir, "tables.md"))
cat(lines, sep = "\n")
