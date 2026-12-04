# Run from the package root.
paper <- "inst/simulation/paper_notes"
scores <- read.csv(file.path(paper, "prior_sensitivity_summary.csv"))
scores <- subset(scores, rule == "prior_choice")
models <- c("true:sign", "flip25:sign", "flip50:sign", "flipall:sign")
damage <- c(0, 25, 50, 100)
signal_counts <- c(m1_snr1 = 15, m6 = 12)
titles <- c(m1_snr1 = "m1, SNR 1", m6 = "m6, SNR 3")
refs <- c("matched", "standalone")
colors <- c(matched = "#176a66", standalone = "#a24427")

png(file.path(paper, "prior_damage.png"), width = 1730, height = 1150, res = 145)
par(mfrow = c(2, 2), mar = c(3.8, 4.7, 2.3, 1.1), oma = c(1.1, 0, 1.8, 0), las = 1)
for (measure in c("eligible", "recovery")) {
  for (setting in names(signal_counts)) {
    eligible <- measure == "eligible"
    total <- signal_counts[[setting]]
    top <- if (eligible) 200 else total
    plot(range(damage), c(0, top), type = "n", xlab = "",
         ylab = if (eligible) "Replicates with an eligible cell (of 200)" else "Mean signals recovered among eligible fits",
         main = if (eligible) titles[[setting]] else paste(total, "true signals"),
         xaxt = "n", yaxt = "n", bty = "l")
    axis(1, at = damage, labels = paste0(damage, "%"))
    axis(2, at = if (eligible) seq(0, 200, 50) else seq(0, total, 3))
    for (i in seq_along(refs)) {
      ref <- refs[i]
      rows <- scores[scores$setting == setting & scores$ref == ref, ]
      rows <- rows[match(models, rows$fit), ]
      stopifnot(nrow(rows) == 4, all(rows$fit == models), all(rows$n == 200))
      y <- if (eligible) rows$pass else rows$correct_in
      lines(damage, y, type = "b", col = colors[[ref]], lty = i,
            pch = c(16, 17)[i], lwd = 2, cex = 1.1)
    }
    if (eligible && setting == "m1_snr1") {
      legend("right", c("Matched endpoints", "Standalone baselines"),
             col = colors, lty = 1:2, pch = c(16, 17), lwd = 2, bty = "n")
    }
  }
}
mtext("Share of signal labels flipped", side = 1, outer = TRUE, line = 0)
invisible(dev.off())
