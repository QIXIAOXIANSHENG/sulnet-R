root <- file.path("dev", "linear_beta_pf3_implementation", "scale_results", "summary")
paired <- read.csv(file.path(root, "paired_summary.csv"))
ids <- c("current_confidence_minus_default", "proposed_confidence_minus_default",
         "current_beta_minus_default", "proposed_beta_minus_default",
         "current_both_minus_adalasso", "proposed_both_minus_adalasso",
         "proposed_minus_current_tune_both")
labels <- c("Current: confidence tuning vs default", "Proposed: confidence tuning vs default",
            "Current: magnitude tuning vs default", "Proposed: magnitude tuning vs default",
            "Current: tune both vs adaptive lasso", "Proposed: tune both vs adaptive lasso",
            "Proposed vs current, both tuned")
tab <- paired[paired$metric == "population_MSE", ]
tab <- tab[match(ids, tab$comparison), ]
draw <- function() {
  par(mar = c(4.5, 17, 3.2, 1.5))
  y <- rev(seq_along(ids))
  plot(tab$mean_difference, y, xlim = range(c(tab$lower95, tab$upper95, 0))*1.06,
       ylim = c(.5, length(ids)+.5), yaxt = "n", ylab = "", pch = 19,
       xlab = "Paired difference in exact test MSE (negative favors first method)",
       main = "Sign-only scale tuning: 200 independent datasets", col = "#176B87")
  axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = .85)
  abline(v = 0, lty = 2, col = "gray55")
  arrows(tab$lower95, y, tab$upper95, y, angle = 90, code = 3, length = .04,
         col = "#176B87", lwd = 1.6)
  mtext("Points: paired means. Bars: 95% Monte Carlo t intervals.", side = 3, line = .25,
        adj = 0, cex = .85)
}
pdf(file.path(root, "paired_prediction.pdf"), width = 11.5, height = 5.5)
draw(); dev.off()
png(file.path(root, "paired_prediction.png"), width = 1610, height = 770, res = 140)
draw(); dev.off()
