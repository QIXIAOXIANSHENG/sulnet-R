## Line plots of the SNR / n / p sensitivity study (see README.md).
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_sensitivity/plot_sensitivity.R [dir]
## Default dir = inst/simulation/linear_sensitivity. Reads
## <dir>/sensitivity_summary.rds (summarize_sensitivity.R) and writes
##   <dir>/sensitivity_plots.pdf   one page per criterion
##   <dir>/figures/<criterion>.png the same pages as images
## Every page has one row per model and one column per sweep (SNR, n, p); the
## two quantities not varied stay at the model's baseline (dashed line).
## Points are means over the replicates, bars +- 1 standard error.
## Needs ggplot2, patchwork and ragg.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else
  "inst/simulation/linear_sensitivity"
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
s <- readRDS(file.path(dir, "sensitivity_summary.rds"))
fig_dir <- file.path(dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)
n_reps <- range(s$n_reps[s$criterion == "rpe"])

## Seven methods on the main pages; the suni2D page shows the six suni2D fits.
## Colors: the categorical slots of the dataviz reference palette, in order.
## Shapes repeat the identity (filled = base fit, open = its variant).
main_style <- data.frame(
  method = c("suni2D_zeta_tau", "suni2D_zeta_tau_std", "uniLasso",
    "uniLasso_loo", "lasso", "adalasso_uni", "adalasso_lasso"),
  colour = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
    "#008300", "#6250d6"),
  shape = c(16, 1, 17, 2, 15, 18, 5),
  linetype = "solid"
)
suni_style <- data.frame(
  method = c("suni2D_zeta_tau", "suni2D_lambda_alpha", "suni2D_sum_rate",
    "suni2D_zeta_tau_std", "suni2D_lambda_alpha_std", "suni2D_sum_rate_std",
    "adalasso_uni", "lasso"),
  colour = c("#2a78d6", "#eb6834", "#1baf7a", "#2a78d6", "#eb6834",
    "#1baf7a", "#52514e", "#52514e"),
  shape = c(16, 17, 15, 1, 2, 0, NA, NA),
  linetype = c(rep(c("solid", "dashed"), each = 3), "solid", "dashed")
)

crit_label <- c(
  rpe = "Relative prediction error, rpe = E(yhat - x'gamma)^2 / sigma^2",
  rr = "Prediction error relative to the null predictor, rpe / SNR",
  sse = "Estimation error, ||gamma_hat - gamma||^2",
  tpr = "True positive rate",
  fpr = "False positive rate",
  support = "Number of selected variables",
  sign = "Share of the p coordinates with the correct sign (sign(0) = 0)",
  neg = "Share of the negative (sign-conflict) coefficients estimated negative",
  seconds = "Seconds per fit, including CV (one core)"
)
log_y <- c("rpe", "rr", "sse", "seconds")

baseline <- function(d) {
  b <- d[d$sweep == "snr" & d$k == 0, ][1, ]
  list(n = b$n, p = b$p, snr = b$snr)
}
fmt <- function(v) trimws(formatC(v, digits = 2, format = "fg"))

panel <- function(d, model, sweep, crit, style, ytitle) {
  d <- d[d$model == model & d$sweep == sweep & d$criterion == crit &
    d$method %in% style$method, ]
  base <- baseline(s[s$model == model, ])
  d$x <- d[[sweep]]
  ## the reference fits first, so that suni2D_zeta_tau is drawn on top
  d$method <- factor(d$method, levels = rev(style$method))
  grid <- sort(unique(d$x))
  title <- switch(sweep,
    snr = sprintf("SNR (n = %d, p = %d)", base$n, base$p),
    n = sprintf("n (p = %d, SNR = %s)", base$p, fmt(base$snr)),
    p = sprintf("p (n = %d, SNR = %s)", base$n, fmt(base$snr)))
  g <- ggplot(d, aes(x, mean, colour = method, shape = method,
      linetype = method, group = method)) +
    geom_vline(xintercept = base[[sweep]], colour = "grey70",
      linetype = "dashed", linewidth = 0.35) +
    geom_linerange(aes(ymin = mean - se, ymax = mean + se), linewidth = 0.45,
      linetype = "solid", na.rm = TRUE, show.legend = FALSE) +
    geom_line(linewidth = 0.65, na.rm = TRUE) +
    geom_point(size = 2.1, stroke = 0.8, na.rm = TRUE) +
    scale_x_log10(breaks = grid, labels = fmt(grid)) +
    scale_colour_manual(values = setNames(style$colour, style$method),
      breaks = style$method, name = NULL) +
    scale_shape_manual(values = setNames(style$shape, style$method),
      breaks = style$method, name = NULL) +
    scale_linetype_manual(values = setNames(style$linetype, style$method),
      breaks = style$method, name = NULL) +
    labs(title = title, x = NULL, y = ytitle) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
      axis.line = element_line(colour = "grey60", linewidth = 0.3),
      axis.text = element_text(colour = "grey30"),
      plot.title = element_text(size = 9.5, colour = "grey15"),
      legend.position = "bottom",
      legend.key.width = grid::unit(1.6, "lines")
    )
  if (crit == "rr" && sweep == "snr") {
    ## the null predictor (the mean of y) has rpe = SNR, so rr = 1
    g <- g + geom_hline(yintercept = 1, colour = "grey40", linetype = "dotted",
      linewidth = 0.4) +
      annotate("text", x = max(grid), y = 1, label = "null predictor",
        hjust = 1, vjust = -0.5, size = 2.8, colour = "grey30")
  }
  if (crit %in% log_y) g <- g + scale_y_log10()
  if (crit %in% c("tpr", "fpr", "sign", "neg")) {
    g <- g + scale_y_continuous(labels = scales::label_number(accuracy = 0.01))
  }
  g
}

## pad = TRUE fills a one-model page with an empty row (for the pdf pages,
## which all have the same size)
page <- function(crit, style = main_style, models = c(1, 6), title = NULL,
                 pad = FALSE) {
  panels <- list()
  for (m in models) {
    label <- s$design[s$model == m][1]
    for (sw in c("snr", "n", "p")) {
      panels[[length(panels) + 1L]] <- panel(s, m, sw, crit, style,
        if (sw == "snr") label else NULL)
    }
  }
  if (pad && length(models) == 1L) {
    panels <- c(panels, list(plot_spacer(), plot_spacer(), plot_spacer()))
  }
  wrap_plots(panels, ncol = 3, guides = "collect") +
    plot_annotation(
      title = if (is.null(title)) crit_label[[crit]] else title,
      subtitle = sprintf(paste("Mean +- 1 SE over %s replicates;",
        "log x axes; dashed line = baseline of linear_tuned."),
        if (n_reps[1] == n_reps[2]) n_reps[1] else paste(n_reps, collapse = "-")),
      theme = theme(plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 9, colour = "grey30"))
    ) &
    theme(legend.position = "bottom")
}

pages <- list(
  rpe = page("rpe"),
  rr = page("rr"),
  sse = page("sse"),
  tpr = page("tpr"),
  fpr = page("fpr"),
  support = page("support"),
  neg = page("neg", models = 6),
  sign = page("sign"),
  seconds = page("seconds"),
  suni2D_rpe = page("rpe", suni_style, title = paste(
    "rpe of the six suni2D fits (solid: standardize = FALSE, dashed: TRUE)",
    "with adalasso_uni (grey solid) and lasso (grey dashed)"))
)
heights <- c(neg = 3.6)
pdf_file <- file.path(dir, "sensitivity_plots.pdf")
grDevices::cairo_pdf(pdf_file, width = 11, height = 7.2, onefile = TRUE)
for (nm in names(pages)) {
  print(if (nm == "neg") page("neg", models = 6, pad = TRUE) else pages[[nm]])
}
invisible(dev.off())
for (nm in names(pages)) {
  h <- if (nm %in% names(heights)) heights[[nm]] else 7.2
  ragg::agg_png(file.path(fig_dir, paste0(nm, ".png")), width = 11,
    height = h, units = "in", res = 150)
  print(pages[[nm]])
  invisible(dev.off())
}
message("wrote ", pdf_file, " and ", length(pages), " png files in ", fig_dir)
