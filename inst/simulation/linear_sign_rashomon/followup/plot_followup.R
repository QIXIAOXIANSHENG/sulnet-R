## Figure of the follow-up: where on the whole (extended) grid does a
## coefficient that adalasso_uni reverses take its true sign?
## Rscript plot_followup.R [fu_reps] [main_reps] [fig_dir] [setting] [rep]
## Without setting/rep: the main study's example replicate (fig_example_grid).
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
fu_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results", "reps")
main_dir <- if (length(args) >= 2L) args[2L] else file.path(here, "..", "results", "reps")
fig_dir <- if (length(args) >= 3L) args[3L] else file.path(here, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e6e6e6"
COL <- c(reversed = "#f47230", zero = "#e9e9e9", true = "#257de0")

pick_example <- function() {
  ## same rule as the main study's example grid
  for (ex in c("mixD_snr5", "mixS_snr5")) {
    fs <- sort(list.files(main_dir, pattern = paste0("^", ex, "_r[0-9]+[.]rds$"), full.names = TRUE))
    for (f in fs) {
      ru <- readRDS(f)$rules
      if (ru["ada0", "rev"] >= 2 && ru["anch1", "rev"] == 0 && ru["anch1", "conf_ok"] == 2 &&
          ru["anch1", "zero"] < ru["ada1", "zero"] && ru["anch05", "rev"] < ru["ada0", "rev"]) {
        return(list(setting = ex, rep = as.integer(sub(".*_r([0-9]+)[.]rds$", "\\1", f))))
      }
    }
  }
  NULL
}
ex <- if (length(args) >= 5L) list(setting = args[4L], rep = as.integer(args[5L])) else pick_example()
main <- readRDS(file.path(main_dir, sprintf("%s_r%03d.rds", ex$setting, ex$rep)))
fu <- readRDS(file.path(fu_dir, sprintf("%s_r%03d.rds", ex$setting, ex$rep)))
L <- fu$lf6
g <- L$grid
nz <- length(g$zeta); na <- ncol(g$cvm); nzm <- L$nz_main
x <- log10(g$zeta / g$zeta[1])
thr <- main$Rset[["ref_cvm"]] + main$Rset[["ref_se"]]
inR <- (!is.na(g$cvm) & g$cvm <= thr) * 1
R <- fu$q2_long$sig
k_ada <- main$rules["ada0", "k"]
ord_y <- rev(seq_len(na))                    # y = position 0 (tau 0) .. M (Inf)

draw_one <- function(r) {
  j <- R$j[r]
  cf <- matrix(L$R_coef[r, ], nz, na)
  cls <- ifelse(is.na(cf), NA, ifelse(cf == 0, 2, ifelse(sign(cf) == sign(R$beta[r]), 3, 1)))
  image(rev(x), 0:(na - 1), cls[nz:1, ord_y], col = COL, breaks = c(0.5, 1.5, 2.5, 3.5),
    axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
  contour(rev(x), 0:(na - 1), inR[nz:1, ord_y], levels = 0.5, drawlabels = FALSE,
    add = TRUE, col = INK, lwd = 1.6)
  abline(v = x[nzm], lty = 2, col = INK2)
  points(x[k_ada], 0, pch = 16, col = "white", cex = 1.9)
  points(x[k_ada], 0, pch = 16, col = INK, cex = 1.3)
  box(col = INK2, lwd = 0.6)
  axis(1, col = INK2, col.axis = INK2, lwd = 0.6, cex.axis = 0.85)
  axis(2, at = c(0, 5, 10, 15, na - 1), labels = c("0 (tau = 0)", 5, 10, 15,
    paste0(na - 1, " (Inf)")), col = INK2, col.axis = INK2, lwd = 0.6, las = 1, cex.axis = 0.75)
  mtext("log10(zeta / zeta_max)", 1, 2.2, col = INK2, cex = 0.8)
  mtext("tau position", 2, 3.6, col = INK2, cex = 0.8)
  mtext(sprintf("Predictor %d (true coefficient %+.3f)", j, R$beta[r]), 3, 0.4, adj = 0,
    col = INK, font = 2, cex = 0.9)
}
draw <- function() {
  nr <- min(nrow(R), 3L)
  par(mfrow = c(1, nr), mar = c(3.4, 5.2, 2.2, 0.8), oma = c(3.2, 0, 2.4, 0), bg = "white")
  for (r in seq_len(nr)) draw_one(r)
  mtext(sprintf("%s, replicate %d: sign of each coefficient adalasso_uni reverses, in every cell of the extended grid",
    sub("_snr", " SNR ", ex$setting), ex$rep), 3, 0.7, outer = TRUE, col = INK, font = 2)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  legend("bottom", legend = c("reversed (wrong sign)", "zero", "true sign",
    "edge of the 1-SE set (the set is the side with the dot)", "end of the main grid (lambda.factor 1e-4)",
    "adalasso_uni (tau = 0 row, CV min)"),
    fill = c(COL, NA, NA, NA), border = c(NA, GRID, NA, NA, NA, NA),
    lty = c(NA, NA, NA, 1, 2, NA), lwd = c(NA, NA, NA, 1.6, 1, NA), pch = c(NA, NA, NA, NA, NA, 16),
    col = c(NA, NA, NA, INK, INK2, INK), ncol = 3, bty = "n", text.col = INK, cex = 0.8,
    x.intersp = 0.6)
}
w <- 4.2 * min(nrow(R), 3L) + 1
pdf(file.path(fig_dir, "fig_reversal_paths.pdf"), width = w, height = 5.2); draw(); dev.off()
png(file.path(fig_dir, "fig_reversal_paths.png"), width = 200 * w, height = 1040, res = 200); draw(); dev.off()
cat("example", ex$setting, ex$rep, "\n")
print(R)
