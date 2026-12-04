## From the package root: Rscript inst/simulation/paper_notes/plot_designed_ratios.R
## Figure 1 of linear_sign_rashomon.md (Study 1). In each of the 17 designed
## settings: mean error of suni2D given the true signs, at its own 1-SE choice,
## divided by the mean error of lasso, adalasso_uni and adalasso_lasso at their
## own CV minima (200 replicates). Bars span +/- one paired Monte Carlo SE of
## the difference, divided by the baseline mean, so a bar that crosses 1 is a
## "within one paired MCSE" result in Table 1.4.
rows <- read.csv(gzfile("inst/simulation/sign_baseline_panel/results/rashomon_rows.csv.gz"),
  stringsAsFactors = FALSE)
rows$rule[rows$rule == "cvmin"] <- "min"
rows$rule[rows$rule == "cv1se"] <- "1se"
rows$sel <- paste(rows$method, rows$rule)
designs <- data.frame(
  id = c("mixS_snr1", "mixS_snr2", "mixS_snr5", "mixS_snr10", "mixS_snr20", "mixS_snr5_n100",
    "mixS_snr5_p100", "mixS_snr5_p200", "mixN_snr2", "mixN_snr5", "mixN_snr10", "mixD_snr2",
    "mixD_snr5", "mixD_snr10", "mixD_snr20", "mixD_snr5_n200", "mixD_E98_snr5"),
  family = c(rep("mixS", 8), rep("mixN", 3), rep("mixD", 6)),
  label = c("SNR 1", "SNR 2", "SNR 5", "SNR 10", "SNR 20", "SNR 5, n = 100", "SNR 5, p = 100",
    "SNR 5, p = 200", "SNR 2", "SNR 5", "SNR 10", "SNR 2", "SNR 5", "SNR 10", "SNR 20",
    "SNR 5, n = 200", "SNR 5, ρ = 0.98, equal effects"),
  stringsAsFactors = FALSE)
headers <- c(mixS = "mixS (n = 200, p = 50)", mixN = "mixN (n = 200, p = 50)",
  mixD = "mixD (n = 500, p = 60)")
refs <- c(lasso = "lasso min", adalasso_uni = "adalasso_uni min", adalasso_lasso = "adalasso_lasso min")
cand <- "suni2D_prior 1se"
stats <- do.call(rbind, lapply(designs$id, function(id) {
  do.call(rbind, lapply(names(refs), function(r) {
    do.call(rbind, lapply(c("rpe", "sse"), function(col) {
      a <- rows[rows$id == id & rows$sel == cand, c("rep", col)]
      b <- rows[rows$id == id & rows$sel == refs[[r]], c("rep", col)]
      m <- merge(a, b, by = "rep")
      stopifnot(nrow(m) == 200L)
      d <- m[[2]] - m[[3]]
      data.frame(id = id, ref = r, metric = col, ratio = mean(m[[2]]) / mean(m[[3]]),
        se = sd(d) / sqrt(nrow(m)) / mean(m[[3]]))
    }))
  }))
}))

## rows from the top: a header line per family, then its designs
ypos <- numeric(nrow(designs))
hpos <- c()
y <- 0
for (f in names(headers)) {
  y <- y - 1
  hpos[f] <- y
  for (i in which(designs$family == f)) {
    y <- y - 1
    ypos[i] <- y
  }
  y <- y - 0.5
}
ink <- "#191919"
ink2 <- "#666666"
grid_col <- "#e7e7e7"
cols <- c(lasso = "#257de0", adalasso_uni = "#f47230", adalasso_lasso = "#00b894")
pchs <- c(lasso = 21, adalasso_uni = 24, adalasso_lasso = 22)
offset <- c(lasso = 0.24, adalasso_uni = 0, adalasso_lasso = -0.24)
ticks <- c(0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.5)

png("inst/simulation/paper_notes/designed_ratios.png", width = 1980, height = 1500, res = 180,
  bg = "white")
layout(matrix(1:2, nrow = 1), widths = c(1.5, 1))
par(oma = c(2.6, 0, 0.4, 0.4), las = 1, family = "sans", fg = ink2, col.axis = ink2)
for (metric in c("rpe", "sse")) {
  z <- stats[stats$metric == metric, ]
  xlim <- range(c(z$ratio - z$se, z$ratio + z$se, 1)) * c(0.97, 1.03)
  par(mar = c(3.6, if (metric == "rpe") 10.5 else 1.2, 3.2, 0.8))
  plot(NA, xlim = xlim, ylim = range(c(ypos, hpos)) + c(-0.6, 0.5), log = "x", axes = FALSE,
    xlab = "", ylab = "")
  tk <- ticks[ticks >= xlim[1] & ticks <= xlim[2]]
  abline(v = tk, col = grid_col, lwd = 1)
  abline(v = 1, col = ink2, lwd = 1.2)
  axis(1, at = tk, labels = format(tk), lwd = 0, lwd.ticks = 0, cex.axis = 0.8, line = -0.4)
  for (r in names(refs)) {
    zr <- z[z$ref == r, ]
    yy <- ypos[match(zr$id, designs$id)] + offset[[r]]
    segments(zr$ratio - zr$se, yy, zr$ratio + zr$se, yy, col = cols[[r]], lwd = 1.6)
    points(zr$ratio, yy, pch = pchs[[r]], bg = cols[[r]], col = "white", lwd = 1, cex = 1.15)
  }
  if (metric == "rpe") {
    mtext(headers, side = 2, at = hpos, line = 10, adj = 0, las = 1, cex = 0.8, font = 2, col = ink)
    mtext(designs$label, side = 2, at = ypos, line = 9.2, adj = 0, las = 1, cex = 0.78, col = ink)
  }
  title(main = c(rpe = "Prediction error (population RPE)", sse = "Coefficient error (SSE)")[[metric]],
    adj = 0, cex.main = 1.0, col.main = ink, line = 1.6)
  mtext("true-sign suni2D (1-SE) / baseline (CV min)", side = 3, adj = 0, line = 0.5, cex = 0.75,
    col = ink2)
  mtext("Ratio, log scale; below 1 = suni2D lower", side = 1, line = 1.8, cex = 0.75, col = ink2)
}
par(oma = rep(0, 4), fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE)
plot.new()
legend("bottom", legend = c("vs lasso, CV min", "vs adalasso_uni, CV min", "vs adalasso_lasso, CV min"),
  pch = pchs, pt.bg = cols, col = "white", pt.cex = 1.3, pt.lwd = 1, bty = "n", horiz = TRUE,
  cex = 0.85, text.col = ink, inset = 0.005)
invisible(dev.off())
