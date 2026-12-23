## Tau profile of the verification scan.
##
## Usage: Rscript plot_verify.R results/verify
##
## For every tau row of the wide grid, averaged over replicates: the
## population RPE at the zeta that CV chooses within that row, and the best
## population RPE in that row (oracle zeta).  Exact tau = 0 is drawn at the
## left edge.  Grey bars show how often CV selects each tau row.  Writes results_dir/figures/verify_tau_profile.{pdf,png}.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1L] else "results/verify"
profile <- read.csv(file.path(results_dir, "tau_profile.csv"))
fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

slot <- c("#2a78d6", "#eb6834")
ink <- "#0b0b0b"
ink2 <- "#52514e"
grid_col <- "#e4e3df"

x <- profile$tau_rel_median
zero_at <- 10^(log10(min(x[x > 0])) - 0.75)
x[x == 0] <- zero_at

draw <- function() {
  par(mar = c(4.2, 4.6, 3, 1), fg = ink2)
  y <- c(profile$rpe_row_cv_mean, profile$rpe_row_oracle_mean)
  plot(range(x), range(y), type = "n", log = "xy", axes = FALSE,
    xlab = "", ylab = "")
  ticks <- 10^seq(-7, 3, by = 2)
  abline(v = c(zero_at, ticks), h = axTicks(2), col = grid_col, lwd = 0.6)
  axis(1, at = c(zero_at, ticks), labels = c("0", parse(text = paste0(
    "10^", seq(-7, 3, by = 2)))), col = ink2, col.axis = ink2,
    cex.axis = 0.8, lwd = 0.6, tck = -0.02)
  axis(2, col = ink2, col.axis = ink2, cex.axis = 0.8, lwd = 0.6, las = 1,
    tck = -0.02)
  title(xlab = expression(tau / zeta[max]), ylab = "mean population RPE",
    col.lab = ink2, cex.lab = 0.9, line = 2.6)
  pos <- x > zero_at
  lines(x[pos], profile$rpe_row_cv_mean[pos], col = slot[1L], lwd = 2)
  lines(x[pos], profile$rpe_row_oracle_mean[pos], col = slot[2L], lwd = 2)
  points(x, profile$rpe_row_cv_mean, pch = 19, col = slot[1L], cex = 0.8)
  points(x, profile$rpe_row_oracle_mean, pch = 17, col = slot[2L],
    cex = 0.8)
  ## Share of replicates whose CV choice falls in each tau row, drawn as
  ## bars rising from the bottom edge (full height = 50%).
  usr <- par("usr")
  rate <- profile$selected_rate
  hit <- rate > 0
  segments(x[hit], 10^usr[3L], x[hit],
    10^(usr[3L] + rate[hit] / 0.5 * 0.3 * (usr[4L] - usr[3L])),
    col = ink2, lwd = 4, lend = 1)
  mtext(sprintf(paste("grey bars: share of replicates whose CV choice is in",
    "that tau row (tallest bar = %d%%)"), round(100 * max(rate))),
    side = 1, line = 3.2, cex = 0.7, col = ink2)
  title(main = "Verification: n = 300, p = 1000, s = 100, SNR 10,000 (50 replicates)",
    col.main = ink, cex.main = 0.95, font.main = 1, line = 1.6)
  legend("top", legend = c("zeta chosen by CV within the tau row",
    "best zeta within the tau row (oracle)"), col = slot, pch = c(19, 17),
    lwd = 2, bty = "n", cex = 0.8, text.col = ink, horiz = TRUE,
    inset = -0.06, xpd = NA)
}
pdf(file.path(fig_dir, "verify_tau_profile.pdf"), width = 8, height = 5)
draw()
invisible(dev.off())
png(file.path(fig_dir, "verify_tau_profile.png"), width = 8, height = 5,
  units = "in", res = 150)
draw()
invisible(dev.off())
