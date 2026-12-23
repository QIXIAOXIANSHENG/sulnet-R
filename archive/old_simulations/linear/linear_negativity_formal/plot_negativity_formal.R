## Figures for the formal negativity-penalty sweeps.
##
## Usage:
##   Rscript plot_negativity_formal.R results/formal
##
## Reads results_dir/summary.rds (from summarize_negativity_formal.R) and
## writes results_dir/negativity_formal_plots.pdf plus one PNG per figure in
## results_dir/figures.  Each figure has one panel per sweep (SNR, n, p, s);
## the other three quantities stay at the baseline n = 300, p = 1000,
## SNR = 10,000, s = 100.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1L] else "results/formal"
z <- readRDS(file.path(results_dir, "summary.rds"))
fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

## Categorical slots in fixed order (reference palette, light mode), with a
## distinct point shape per series as secondary encoding.
slot <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
  "#6250d6", "#e34948")
ink <- "#0b0b0b"
ink2 <- "#52514e"
grid_col <- "#e4e3df"

method_style <- data.frame(
  method = c("suni2D", "adalasso_uni", "adalasso_uni_gamma", "uniLasso",
    "uniLasso_loo", "lasso", "adalasso_lasso"),
  label = c("suni2D", "adaLasso (uni, gamma 1)", "adaLasso (uni, tuned gamma)",
    "uniLasso", "uniLasso (LOO)", "lasso", "adaLasso (lasso weights)"),
  col = slot[1:7], pch = c(19, 17, 15, 1, 2, 0, 5),
  stringsAsFactors = FALSE
)
within_style <- data.frame(
  method = c("suni2D", "suni_tau0", "suni_strict"),
  label = c("suni2D (CV over zeta and tau)", "suni2D, tau = 0 row",
    "suni2D, strict-sign row"),
  col = slot[1:3], pch = c(19, 17, 15), stringsAsFactors = FALSE
)
sweeps <- c(snr = "SNR", n = "n (p = 1,000)", p = "p (n = 300)",
  s = "support size s (n = 300, p = 1,000)")
members <- z$memberships

sweep_rows <- function(sweep) {
  m <- members[members$sweep == sweep, c("id", sweep)]
  names(m)[2L] <- "x"
  m[order(m$x), ]
}

short_number <- function(v) {
  vapply(v, function(x) {
    if (x >= 1000) {
      paste0(format(x / 1000, trim = TRUE, drop0trailing = TRUE), "k")
    } else {
      format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)
    }
  }, "")
}

## 1-3-10 ticks on a log axis spanning lim.
log_ticks <- function(lim) {
  k <- floor(log10(lim[1L])):ceiling(log10(lim[2L]))
  t <- sort(c(10^k, 3 * 10^k))
  t[t >= lim[1L] / 1.0001 & t <= lim[2L] * 1.0001]
}

panel_frame <- function(x, y, xlab, ylab, ylim = range(y, finite = TRUE),
                        ylabels = short_number) {
  plot(range(x), ylim, type = "n", log = "xy", axes = FALSE, xlab = "",
    ylab = "")
  yt <- log_ticks(10^par("usr")[3:4])
  abline(v = x, h = yt, col = grid_col, lwd = 0.6)
  axis(1, at = x, labels = short_number(x), col = ink2, col.axis = ink2,
    cex.axis = 0.7, lwd = 0.6, tck = -0.02, gap.axis = 0)
  axis(2, at = yt, labels = ylabels(yt), col = ink2, col.axis = ink2,
    cex.axis = 0.75, lwd = 0.6, las = 1, tck = -0.02)
  title(xlab = xlab, col.lab = ink2, cex.lab = 0.85, line = 2.2)
  title(ylab = ylab, col.lab = ink2, cex.lab = 0.85, line = 3.2)
}

draw_series <- function(x, y, lo, hi, col, pch) {
  lines(x, y, col = col, lwd = 2)
  ok <- is.finite(lo) & is.finite(hi) & hi > lo * 1.001
  if (any(ok)) {
    arrows(x[ok], lo[ok], x[ok], hi[ok], angle = 90, code = 3,
      length = 0.02, col = col, lwd = 1)
  }
  points(x, y, pch = pch, col = col, bg = "white", cex = 1.1, lwd = 1.5)
}

open_figure <- function() {
  par(mfrow = c(2, 2), mar = c(3.6, 4.8, 1.6, 0.8), oma = c(5, 0, 2.2, 0),
    fg = ink2)
}

legend_below <- function(style, ncol = 3L, fill = FALSE) {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
    new = TRUE)
  plot.new()
  ## Equal column widths sized to the longest label, so columns never overlap.
  width <- max(strwidth(style$label, cex = 0.8)) * 1.05
  if (fill) {
    legend("bottom", legend = style$label, fill = style$col,
      border = "white", bty = "n", ncol = ncol, cex = 0.8, text.col = ink,
      inset = 0.005, text.width = width)
  } else {
    legend("bottom", legend = style$label, col = style$col, pch = style$pch,
      lwd = 2, bty = "n", ncol = ncol, cex = 0.8, text.col = ink,
      inset = 0.005, text.width = width)
  }
}

## Figure: mean population RPE of each method in a style table.
rpe_figure <- function(style, title) {
  open_figure()
  rpe <- z$method[z$method$criterion == "rpe", ]
  for (sweep in names(sweeps)) {
    d <- merge(sweep_rows(sweep), rpe, by = "id")
    d <- d[d$method %in% style$method, ]
    lo <- pmax(d$mean - 1.96 * d$se, d$mean / 10)
    hi <- d$mean + 1.96 * d$se
    panel_frame(d$x, c(lo, hi, d$mean), sweeps[[sweep]],
      "mean relative prediction error")
    for (i in seq_len(nrow(style))) {
      k <- d$method == style$method[i]
      o <- order(d$x[k])
      draw_series(d$x[k][o], d$mean[k][o], lo[k][o], hi[k][o],
        style$col[i], style$pch[i])
    }
  }
  mtext(title, outer = TRUE, side = 3, line = 0.6, col = ink, cex = 1)
  legend_below(style, ncol = min(3L, nrow(style)))
}

## Figure: suni2D's mean RPE as a multiple of each comparator's, with a 95%
## interval from the paired differences: (comparator + diff +- 1.96 se) /
## comparator.  Values below 1 favour suni2D.
paired_figure <- function() {
  comparators <- data.frame(
    method = c("suni_tau0", "suni_strict", "adalasso_uni_gamma", "lasso",
      "adalasso_lasso"),
    label = c("vs its tau = 0 row", "vs its strict-sign row",
      "vs adaLasso (uni, tuned gamma)", "vs lasso",
      "vs adaLasso (lasso weights)"),
    col = slot[c(2, 3, 4, 6, 7)], pch = c(17, 15, 1, 0, 5),
    stringsAsFactors = FALSE
  )
  open_figure()
  rpe <- z$method[z$method$criterion == "rpe", c("id", "method", "mean")]
  pd <- z$paired[z$paired$criterion == "rpe", ]
  for (sweep in names(sweeps)) {
    d <- merge(sweep_rows(sweep), pd, by = "id")
    d <- merge(d, rpe, by.x = c("id", "comparator"),
      by.y = c("id", "method"))
    d <- d[d$comparator %in% comparators$method, ]
    d$ratio <- 1 + d$mean_difference / d$mean
    d$lo <- pmax(1 + (d$mean_difference - 1.96 * d$se_difference) / d$mean,
      d$ratio / 3)
    d$hi <- 1 + (d$mean_difference + 1.96 * d$se_difference) / d$mean
    panel_frame(d$x, c(d$ratio, d$lo, d$hi, 1), sweeps[[sweep]],
      "suni2D RPE / comparator RPE",
      ylabels = function(v) paste0("x", short_number(v)))
    abline(h = 1, col = ink2, lwd = 1)
    for (i in seq_len(nrow(comparators))) {
      k <- d$comparator == comparators$method[i]
      o <- order(d$x[k])
      draw_series(d$x[k][o], d$ratio[k][o], d$lo[k][o], d$hi[k][o],
        comparators$col[i], comparators$pch[i])
    }
  }
  mtext("suni2D mean RPE relative to each comparator (below 1 favours suni2D; 95% CI)",
    outer = TRUE, side = 3, line = 0.6, col = ink, cex = 1)
  legend_below(comparators, ncol = 3L)
}

## Figure: where cross-validation puts tau.
tau_figure <- function() {
  classes <- data.frame(
    column = c("cv_tau_zero", "cv_tau_interior", "cv_tau_strict"),
    label = c("tau = 0", "interior tau (finite, binding)",
      "tau acts as a sign constraint"),
    col = slot[c(2, 1, 3)], stringsAsFactors = FALSE
  )
  open_figure()
  for (sweep in names(sweeps)) {
    d <- merge(sweep_rows(sweep), z$tau, by = "id")
    d <- d[order(d$x), ]
    m <- t(as.matrix(d[, classes$column]))
    barplot(m, names.arg = short_number(d$x), col = classes$col,
      border = "white", lwd = 2, space = 0.25, las = 1, ylim = c(0, 1),
      cex.names = 0.75, cex.axis = 0.75, col.axis = ink2)
    title(xlab = sweeps[[sweep]], col.lab = ink2, cex.lab = 0.85,
      line = 2.2)
    title(ylab = "share of replicates", col.lab = ink2, cex.lab = 0.85,
      line = 3.2)
  }
  mtext("Cross-validated choice of tau", outer = TRUE, side = 3,
    line = 0.6, col = ink, cex = 1)
  legend_below(classes, ncol = 3L, fill = TRUE)
}

figures <- list(
  rpe_methods = function() rpe_figure(method_style,
    "Population relative prediction error (mean, 95% CI)"),
  rpe_within_suni = function() rpe_figure(within_style,
    "suni2D: CV over tau versus its two endpoint rows (mean, 95% CI)"),
  paired_ratio = paired_figure,
  tau_choice = tau_figure
)
pdf(file.path(results_dir, "negativity_formal_plots.pdf"), width = 9,
  height = 7.5)
for (f in figures) f()
invisible(dev.off())
for (name in names(figures)) {
  png(file.path(fig_dir, paste0(name, ".png")), width = 9, height = 7.5,
    units = "in", res = 150)
  figures[[name]]()
  invisible(dev.off())
}
message("figures written to ", results_dir)
