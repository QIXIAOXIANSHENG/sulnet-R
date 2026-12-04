## From the package root: Rscript inst/simulation/paper_notes/plot_wrong_signs.R
## Figure 2 of linear_sign_rashomon.md (Study 3). Mean RPE at each fit's CV
## minimum and at its own 1-SE choice: the four baselines, suni2D without a
## prior, and suni2D given sign priors through the marginal-weight interface
## with 0, 25, 50 or 100% of the signal signs flipped. m6, Boston and CPS,
## 200 replicates each; bars span +/- one Monte Carlo SE.
Q <- read.csv(gzfile("inst/simulation/sign_baseline_panel/results/robust_rows.csv.gz"),
  stringsAsFactors = FALSE)
fits <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso", "none", "true:sign",
  "flip25:sign", "flip50:sign", "flipall:sign")
labels <- c("Lasso", "adalasso_uni", "adalasso_lasso", "uniLasso", "No prior", "0%", "25%", "50%",
  "100%")
x <- c(1, 2, 3, 4, 5.3, 6.6, 7.6, 8.6, 9.6)
designs <- c(m6 = "m6: synthetic, n = 200, p = 500, 12 signals (3 negative), SNR 3",
  boston = "Boston: half of the BostonHousing2 rows, p = 12, 8 signals",
  cps = "CPS: half of the CPS1985 rows, p = 15, 9 signals")
ink <- "#191919"
ink2 <- "#666666"
grid_col <- "#e7e7e7"
cols <- c(min = "#257de0", `1se` = "#f47230")
pchs <- c(min = 21, `1se` = 24)
dodge <- c(min = -0.12, `1se` = 0.12)
stat <- function(s, f, r) {
  v <- Q$rpe[Q$id == s & Q$fit == f & Q$rule == r]
  stopifnot(length(v) == 200L)
  c(mean = mean(v), se = sd(v) / sqrt(length(v)))
}

png("inst/simulation/paper_notes/wrong_signs.png", width = 1980, height = 1750, res = 180,
  bg = "white")
par(mfrow = c(3, 1), oma = c(6.2, 0, 2.2, 0.4), las = 1, family = "sans", fg = ink2,
  col.axis = ink2)
for (s in names(designs)) {
  m <- lapply(c("min", "1se"), function(r) t(vapply(fits, function(f) stat(s, f, r), c(0, 0))))
  names(m) <- c("min", "1se")
  top <- max(vapply(m, function(z) max(z[, "mean"] + z[, "se"]), 0))
  yt <- pretty(c(0, top), n = 4)
  par(mar = c(1.2, 5.2, 2.4, 1))
  plot(NA, xlim = c(0.5, 10.1), ylim = c(0, max(yt)), axes = FALSE, xlab = "", ylab = "")
  abline(h = yt, col = grid_col, lwd = 1)
  abline(v = c(4.65, 5.95), col = "#c2c2c2", lwd = 1)
  axis(2, at = yt, labels = format(yt), lwd = 0, cex.axis = 0.85)
  mtext("RPE", side = 2, line = 3.6, las = 0, cex = 0.75, col = ink2)
  for (r in c("min", "1se")) {
    z <- m[[r]]
    xx <- x + dodge[[r]]
    lines(xx[6:9], z[6:9, "mean"], col = cols[[r]], lwd = 1.2)
    segments(xx, z[, "mean"] - z[, "se"], xx, z[, "mean"] + z[, "se"], col = cols[[r]], lwd = 1.4)
    points(xx, z[, "mean"], pch = pchs[[r]], bg = cols[[r]], col = "white", lwd = 1, cex = 1.7)
  }
  title(main = designs[[s]], adj = 0, cex.main = 0.98, col.main = ink, line = 0.8)
  if (s == "cps") axis(1, at = x, labels = labels, lwd = 0, cex.axis = 0.88, col.axis = ink, line = -0.2)
}
## group brackets under the last panel's category labels
par(xpd = NA)
yb <- grconvertY(grconvertY(0, "npc", "ndc") - 0.045, "ndc", "user")
yt2 <- grconvertY(grconvertY(0, "npc", "ndc") - 0.06, "ndc", "user")
segments(0.8, yb, 4.2, yb, col = ink2, lwd = 1)
text(2.5, yt2, "Baselines", col = ink, cex = 0.9, adj = c(0.5, 1))
text(5.3, yt2, "suni2D", col = ink, cex = 0.9, adj = c(0.5, 1))
segments(6.4, yb, 9.8, yb, col = ink2, lwd = 1)
text(8.1, yt2, "suni2D given a sign for every signal (marginal weights): share flipped", col = ink, cex = 0.9, adj = c(0.5, 1))
par(xpd = FALSE)
par(mfrow = c(1, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
plot.new()
legend("top", legend = c("CV minimum", "Own 1-SE choice"), pch = pchs, pt.bg = cols, col = "white",
  pt.cex = 1.7, pt.lwd = 1, bty = "n", horiz = TRUE, cex = 0.9, text.col = ink, inset = 0.004)
invisible(dev.off())
