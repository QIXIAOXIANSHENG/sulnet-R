## From the package root: Rscript inst/simulation/paper_notes/plot_observed_signs.R
raw <- read.csv("inst/sign_prior_data/results/raw.csv")
methods <- c("suni2D_sign@1se", "suni2D_sign_max@1se")
labels <- c("Theory signs, marginal weights", "Theory signs, max weights")
lasso <- subset(raw, model == "lasso" & !failed)
paired <- merge(subset(raw, model %in% methods & !failed), lasso,
  by = c("family", "id", "split"), suffixes = c("", "_lasso"))

by_fit <- split(paired, list(paired$id, paired$model), drop = TRUE)
stats <- do.call(rbind, lapply(by_fit, function(z) {
  stopifnot(nrow(z) == 100L, !anyDuplicated(z$split))
  d <- z$error - z$error_lasso
  scale <- 100 / mean(z$error_lasso)
  data.frame(family = z$family[1], id = z$id[1], model = z$model[1],
    change = scale * mean(d), se = scale * sd(d) / sqrt(length(d)),
    violations = mean(z$violations), lasso_violations = mean(z$violations_lasso))
}))
datasets <- unique(stats[order(stats$family != "gaussian", stats$id), c("family", "id")])
dataset_labels <- gsub("_", " ", datasets$id, fixed = TRUE)
dataset_labels[datasets$family == "binomial"] <- paste0(dataset_labels[datasets$family == "binomial"], " *")
row_y <- rev(seq_len(nrow(datasets)))
colors <- c("#257de0", "#f47230")
symbols <- c(21, 24)
offset <- c(0.18, -0.18)

png("inst/simulation/paper_notes/observed_signs.png", width = 1980, height = 1560,
  res = 180, bg = "white")
layout(matrix(1:2, nrow = 1), widths = c(1.65, 1))
par(oma = c(2.5, 0.2, 1.2, 0.6), las = 1, family = "sans", fg = "#666666",
  col.axis = "#666666", col.lab = "#191919")
for (panel in 1:2) {
  par(mar = c(3.5, if (panel == 1) 10.8 else 1.1, 2.8, 0.8))
  limits <- if (panel == 1) range(c(stats$change - stats$se, stats$change + stats$se))
    else range(c(0, stats$lasso_violations, stats$violations))
  plot(NA, xlim = limits, ylim = range(row_y) + c(-0.65, 0.65), axes = FALSE,
    xlab = "", ylab = "")
  abline(h = row_y, col = "#e7e7e7")
  abline(h = sum(datasets$family == "binomial") + 0.5, col = "#c2c2c2")
  axis(1, cex.axis = 0.85)
  if (panel == 1) {
    axis(2, at = row_y, labels = dataset_labels, tick = FALSE, cex.axis = 0.84, col.axis = "#191919")
    abline(v = 0, col = "#666666", lwd = 1.2)
  } else {
    ref <- stats[match(datasets$id, stats$id), ]
    points(ref$lasso_violations, row_y, pch = 1, col = "#666666", cex = 0.95, lwd = 1.2)
  }
  for (i in seq_along(methods)) {
    z <- stats[stats$model == methods[i], ]
    y <- row_y[match(z$id, datasets$id)] + offset[i]
    if (panel == 1) {
      segments(z$change - z$se, y, z$change + z$se, y, col = colors[i], lwd = 1.4)
      points(z$change, y, pch = symbols[i], bg = colors[i], col = "white", lwd = 1, cex = 1.05)
    } else {
      points(z$violations, y, pch = symbols[i], bg = colors[i], col = "white", lwd = 1, cex = 1.05)
    }
  }
  title(main = c("Held-out prediction error", "Disagreement with the prior")[panel],
    adj = 0, cex.main = 1.08, col.main = "#191919")
  mtext(c("Difference from lasso (% of lasso error)", "Mean violations per split")[panel],
    side = 1, line = 2.2, cex = 0.8)
}
par(oma = rep(0, 4), fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE)
plot.new()
legend("bottom", legend = paste0(c(labels, "Lasso, CV min"), "    "), pch = c(symbols, 1),
  pt.bg = c(colors, NA), col = c("white", "white", "#666666"), pt.cex = c(1.25, 1.25, 1.1),
  bty = "n", horiz = TRUE, cex = 0.89, text.col = "#191919")
invisible(dev.off())
