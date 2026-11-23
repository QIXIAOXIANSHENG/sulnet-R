## Line plots of the binomial signal / n / p sensitivity study (README.md).
##
## Usage, from the package root:
##   Rscript inst/simulation/binomial_sensitivity/plot_binom_sensitivity.R [dir]
## Default dir = inst/simulation/binomial_sensitivity. Reads
## <dir>/binom_sensitivity_summary.rds and writes
##   <dir>/binom_sensitivity_plots.pdf  one page per criterion
##   <dir>/figures/<criterion>.png      the same pages as images
## Rows = models, columns = sweeps (signal, n, p); the two quantities not
## varied stay at the model's baseline (dashed line). Points are means over the
## replicates, bars +- 1 standard error. Needs ggplot2, patchwork and ragg.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else
  "inst/simulation/binomial_sensitivity"
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
s <- readRDS(file.path(dir, "binom_sensitivity_summary.rds"))
fig_dir <- file.path(dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)
n_reps <- range(s$n_reps[s$criterion == "rpe_kl"])

## Colour = method family (categorical slots of the dataviz reference
## palette, the hues of the linear study's plots); line type = how the CV
## treats the first stage: solid = refitted in every fold (honest CV, or
## uniLasso's leave-one-out), dashed = full-data first stage reused in every
## fold (the pipeline of the binomial tables).
main_style <- data.frame(
  method = c("suni2D_zeta_tau", "uniLasso_loo", "uniLasso", "lasso",
    "adalasso_uni_hcv", "adalasso_uni", "adalasso_lasso_hcv", "adalasso_lasso"),
  colour = c("#2a78d6", "#1baf7a", "#1baf7a", "#e87ba4", "#008300", "#008300",
    "#6250d6", "#6250d6"),
  shape = c(16, 17, 2, 15, 18, 5, 3, 4),
  linetype = c("solid", "solid", "dashed", "solid", "solid", "dashed",
    "solid", "dashed")
)
suni_style <- data.frame(
  method = c("suni2D_zeta_tau", "suni2D_lambda_alpha", "suni2D_sum_rate",
    "adalasso_uni_hcv", "lasso"),
  colour = c("#2a78d6", "#eb6834", "#1baf7a", "#52514e", "#52514e"),
  shape = c(16, 17, 15, NA, NA),
  linetype = c("solid", "solid", "solid", "solid", "dashed")
)

crit_label <- c(
  rpe_kl = "Relative Kullback-Leibler risk of the test probabilities, rpe_kl",
  rr_kl = "rpe_kl relative to the null predictor (training prevalence)",
  rpe_class = "Excess misclassification relative to the Bayes error, rpe_class",
  sse = "Estimation error, ||gamma_hat - gamma||^2",
  tpr = "True positive rate",
  fpr = "False positive rate",
  support = "Number of selected variables",
  sign = "Share of the p coordinates with the correct sign (sign(0) = 0)",
  conflict = "Share of the sign-conflict coefficients estimated negative",
  seconds = "Seconds per fit, including CV (one hardware thread)"
)
log_y <- c("rpe_kl", "rr_kl", "rpe_class", "sse", "seconds")

baseline <- function(d) {
  b <- d[d$sweep == "snr" & d$k == 0, ][1, ]
  list(n = b$n, p = b$p, sd_eta = b$sd_eta)
}
fmt <- function(v) trimws(formatC(v, digits = 2, format = "fg"))

panel <- function(d, model, sweep, crit, style, ytitle) {
  d <- d[d$model == model & d$sweep == sweep & d$criterion == crit &
    d$method %in% style$method, ]
  base <- baseline(s[s$model == model, ])
  xvar <- if (sweep == "snr") "sd_eta" else sweep
  d$x <- d[[xvar]]
  d$lo <- d$mean - d$se
  ## on a log axis a bar reaching 0 or below is cut at a tenth of the mean
  if (crit %in% log_y) d$lo <- pmax(d$lo, d$mean / 10)
  d$method <- factor(d$method, levels = rev(style$method))
  grid <- sort(unique(d$x))
  title <- switch(sweep,
    snr = sprintf("signal sd(x'gamma) (n = %d, p = %d)", base$n, base$p),
    n = sprintf("n (p = %d, sd = %s)", base$p, fmt(base$sd_eta)),
    p = sprintf("p (n = %d, sd = %s)", base$n, fmt(base$sd_eta)))
  g <- ggplot(d, aes(x, mean, colour = method, shape = method,
      linetype = method, group = method)) +
    geom_vline(xintercept = base[[xvar]], colour = "grey70",
      linetype = "dashed", linewidth = 0.35) +
    geom_linerange(aes(ymin = lo, ymax = mean + se), linewidth = 0.45,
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
      legend.key.width = grid::unit(1.8, "lines")
    )
  if (crit == "rr_kl" && sweep == "snr") {
    g <- g + geom_hline(yintercept = 1, colour = "grey40", linetype = "dotted",
      linewidth = 0.4) +
      annotate("text", x = max(grid), y = 1, label = "null predictor",
        hjust = 1, vjust = -0.5, size = 2.8, colour = "grey30")
  }
  if (crit %in% log_y) g <- g + scale_y_log10()
  if (crit %in% c("tpr", "fpr", "sign", "conflict")) {
    g <- g + scale_y_continuous(labels = scales::label_number(accuracy = 0.01))
  }
  g
}

## pad = TRUE fills a one-model page with an empty row (pdf pages share a size)
page <- function(crit, style = main_style, models = c(6, 7), title = NULL,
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
      subtitle = sprintf(paste("Mean +- 1 SE over %s replicates; log x axes;",
        "dashed vertical line = baseline. Solid: first stage refitted in",
        "every CV fold (honest CV, LOO); dashed: full-data first stage",
        "reused (binomial tables)."),
        if (n_reps[1] == n_reps[2]) n_reps[1] else paste(n_reps, collapse = "-")),
      theme = theme(plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"))
    ) &
    theme(legend.position = "bottom")
}

pages <- list(
  rpe_kl = page("rpe_kl"),
  rr_kl = page("rr_kl"),
  rpe_class = page("rpe_class"),
  sse = page("sse"),
  tpr = page("tpr"),
  fpr = page("fpr"),
  support = page("support"),
  conflict = page("conflict", models = 7),
  sign = page("sign"),
  seconds = page("seconds"),
  suni2D_rpe_kl = page("rpe_kl", suni_style, title = paste(
    "rpe_kl of the three suni2D parameterizations (standardize = FALSE)",
    "with adalasso_uni_hcv (grey solid) and lasso (grey dashed)"))
)
heights <- c(conflict = 3.6)
pdf_file <- file.path(dir, "binom_sensitivity_plots.pdf")
grDevices::cairo_pdf(pdf_file, width = 11, height = 7.2, onefile = TRUE)
for (nm in names(pages)) {
  print(if (nm == "conflict") page("conflict", models = 7, pad = TRUE) else
    pages[[nm]])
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
