# Run from the package root.
paper <- "inst/simulation/paper_notes"
scores <- read.csv(gzfile(file.path(paper, "controlled_sign_checks.csv.gz")))
labels <- c(
  "adalasso_uni" = "adalasso_uni\nmin",
  "uniLasso" = "uniLasso\nmin",
  "plain ada1" = "Matched AU\n1-SE",
  "plain cvmin" = "Plain\nmin",
  "plain anch1" = "Plain\nanchored",
  "prior cvmin" = "True signs\nmin",
  "prior anch1" = "True signs\nanchored",
  "prior agreement" = "True signs\nagreement",
  "plain orc_tw" = "Plain\noracle"
)
data <- subset(scores, design == "mixD" & model %in% names(labels))
groups <- factor(data$model, levels = names(labels))
stopifnot(all(table(groups) == 200), !anyDuplicated(data[c("rep", "model")]))
metrics <- c(rpe = "Population RPE", sse = "Coefficient SSE",
             correct = "Correctly signed signals (of 38)", fp = "Selected nulls (of 22)")
colors <- c(rep("#CFD9DF", 3), rep("#9EC8D8", 2), rep("#80BCAC", 3), "#ECE1CB")

png(file.path(paper, "mixD_snr5_boxplots.png"), width = 2160, height = 1180, res = 150)
par(mfrow = c(2, 2), mar = c(3.8, 4.6, 1.6, 1), las = 1)
for (metric in names(metrics)) {
  boxplot(split(data[[metric]], groups), names = unname(labels),
          ylab = metrics[[metric]], cex.axis = 0.69, col = colors,
          border = "#344954", outpch = 1, outcex = 0.45)
}
invisible(dev.off())
