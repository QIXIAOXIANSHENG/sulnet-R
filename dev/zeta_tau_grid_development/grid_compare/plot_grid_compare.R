## Figures for the grid comparison.
##
## Usage: Rscript plot_grid_compare.R out_dir [setting] [replicate]
## Writes out_dir/layout_<setting>_b<rep>.png (where each grid puts its points
## in the common (zeta, s) coordinates, which of them fall in the 1-SE set of
## the better baseline, the ideal pair and each CV choice) and
## out_dir/cv_rpe_ratio.png (CV-selected RPE / ideal RPE by setting).

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results"
setting <- if (length(args) > 1) args[2] else "conflict_p300"
b <- if (length(args) > 2) as.integer(args[3]) else 1L
rep_dir <- file.path(out_dir, "reps")

labels <- c(rect21 = "rectangular (21)", frac21 = "fraction of tau_sat (21)",
  neg21 = "neg. threshold M = 20 (21)", neg7 = "neg. threshold M = 6 (7)")

r <- readRDS(file.path(rep_dir, sprintf("%s_b%03d.rds", setting, b)))
lz <- log10(r$zeta / r$zeta[1L])
thr <- r$baseline[["thr_1se"]]
png(file.path(out_dir, sprintf("layout_%s_b%03d.png", setting, b)),
  width = 1800, height = 1300, res = 160)
op <- par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
for (m in names(labels)) {
  pr <- r$pairs[[m]]
  inR <- pr$cvm <= thr
  plot(lz[pr$k], pr$s, pch = 16, cex = 0.35, col = "grey75",
    xlab = "log10(zeta / zeta_max)", ylab = "s (0 = tau 0, 1 = sign-constrained)",
    main = labels[[m]], ylim = c(0, 1))
  points(lz[pr$k][inR], pr$s[inR], pch = 16, cex = 0.55, col = "#1f77b4")
  i <- which.min(pr$cvm)
  points(lz[pr$k[i]], pr$s[i], pch = 24, cex = 1.6, bg = "black", col = "white")
  points(lz[r$ideal[["k"]]], r$ideal[["s"]], pch = 8, cex = 1.8, col = "#d62728",
    lwd = 2)
  legend("bottomleft", bty = "n", cex = 0.8,
    legend = c("grid point", "within 1 SE of baseline", "CV choice", "ideal"),
    pch = c(16, 16, 24, 8), col = c("grey75", "#1f77b4", "white", "#d62728"),
    pt.bg = c(NA, NA, "black", NA), pt.cex = c(0.6, 0.8, 1.3, 1.3))
}
mtext(sprintf("%s, replicate %d: baseline = %s row", setting, b,
  if (r$baseline[["base_is_tau0"]] == 1) "tau = 0" else "tau = inf"),
  outer = TRUE, cex = 1.1)
par(op)
dev.off()

## CV-selected RPE relative to the ideal, all settings
files <- list.files(rep_dir, "\\.rds$", full.names = TRUE)
reps <- lapply(files, readRDS)
ids <- unique(vapply(reps, function(z) z$setting$id, ""))
meths <- c("rect21", "frac21", "neg21", "neg21abs", "neg7")
png(file.path(out_dir, "cv_rpe_ratio.png"), width = 600 * length(ids),
  height = 900, res = 160)
op <- par(mfrow = c(1, length(ids)), mar = c(8, 4, 3, 1))
for (sid in ids) {
  rr <- Filter(function(z) z$setting$id == sid, reps)
  ratio <- sapply(meths, function(m) vapply(rr, function(z) {
    z$methods[[m]][["sel_rpe"]] / z$ideal[["rpe"]]
  }, 0))
  base <- vapply(rr, function(z) z$baseline[["base_rpe"]] / z$ideal[["rpe"]], 0)
  boxplot(cbind(ratio, baseline = base), las = 2, log = "y", main = sid,
    ylab = "CV-selected RPE / ideal RPE", cex.axis = 0.8, outcex = 0.5,
    col = c(rep("#c6dbef", 5), "#fdd0a2"))
  abline(h = 1, lty = 2)
}
par(op)
dev.off()
cat("wrote figures to", out_dir, "\n")
