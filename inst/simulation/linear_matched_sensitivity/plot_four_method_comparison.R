## Focused comparison of suni2D, both uniLasso variants, and AdaLasso-Uni.
##
## Produces a combined PDF containing line plots and mean (SE) tables, two
## section-only PDFs, and long/wide CSV tables.  The PDF tables cover every
## saved criterion over the one-factor SNR, n, and p sweeps.  The CSV retains
## both the one-factor and factorial settings.
##
## Usage: Rscript plot_four_method_comparison.R [results_dir]

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "matched_sensitivity_lib.R"))
results_dir <- if (length(args) && nzchar(args[1L])) {
  args[1L]
} else {
  file.path(script_dir, "results", "main")
}
out_dir <- file.path(results_dir, "four_method_comparison")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

methods <- c("suni2D", "uniLasso", "uniLasso_loo", "adalasso_uni")
method_label <- c(
  suni2D = "suni2D",
  uniLasso = "uniLasso",
  uniLasso_loo = "uniLasso (LOO)",
  adalasso_uni = "AdaLasso-Uni"
)
method_colors <- c(
  suni2D = "#1976D2", uniLasso = "#1B9E77",
  uniLasso_loo = "#E69F00", adalasso_uni = "#228B22"
)
method_pch <- c(suni2D = 16, uniLasso = 17, uniLasso_loo = 2, adalasso_uni = 1)
method_lty <- c(suni2D = 1, uniLasso = 1, uniLasso_loo = 2, adalasso_uni = 3)
pattern_order <- c("positive", "aligned", "conflict")
sweep_order <- c("snr", "n", "p")
pattern_label <- c(
  positive = "all positive", aligned = "mixed signs, aligned",
  conflict = "sign conflict"
)
criterion_label <- c(
  rpe = "Population relative prediction error (noise units)",
  rr = "Population prediction error relative to null",
  cov_error = "Population covariance-norm coefficient error",
  sse = "Coefficient squared error",
  rel_sse = "Relative coefficient squared error",
  intercept_sq = "Squared intercept error",
  support = "Number of selected variables",
  tp = "Number of true positives",
  fp = "Number of false positives",
  tpr = "True-positive rate",
  fpr = "False-positive rate",
  fdp = "False-discovery proportion",
  sign = "Correct coefficient sign over all variables",
  active_sign = "Correct sign among active variables",
  neg = "Negative coefficients estimated negative",
  conflict_recovery = "Sign-conflicted coefficients recovered",
  seconds = "Seconds per method, including CV"
)
criteria <- names(criterion_label)
log_criteria <- c(
  "rpe", "rr", "cov_error", "sse", "rel_sse", "intercept_sq", "seconds"
)

summary_all <- read.csv(file.path(results_dir, "matched_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
summary <- summary_all[
  summary_all$method %in% methods & summary_all$criterion %in% criteria,
]
summary$method <- factor(summary$method, methods)
summary <- summary[order(
  summary$scenario, summary$sweep, summary$n, summary$p, summary$snr,
  summary$criterion, summary$method
), ]
summary$method <- as.character(summary$method)

write.csv(summary, file.path(out_dir, "four_method_summary_long.csv"),
  row.names = FALSE)

## One row per criterion-setting and explicit mean/SE columns per method.
wide_source <- summary[, c(
  "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id",
  "sweep", "criterion", "method", "mean", "se", "n_reps"
)]
wide_mean <- reshape(
  wide_source[, setdiff(names(wide_source), c("se", "n_reps"))],
  idvar = c(
    "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id",
    "sweep", "criterion"
  ),
  timevar = "method", direction = "wide"
)
wide_se <- reshape(
  wide_source[, setdiff(names(wide_source), c("mean", "n_reps"))],
  idvar = c(
    "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id",
    "sweep", "criterion"
  ),
  timevar = "method", direction = "wide"
)
keys <- c(
  "scenario", "label", "covariance", "pattern", "n", "p", "snr", "id",
  "sweep", "criterion"
)
wide <- merge(wide_mean, wide_se, by = keys, sort = FALSE)
desired <- c(keys, unlist(lapply(methods, function(m) {
  c(paste0("mean.", m), paste0("se.", m))
})))
wide <- wide[, desired]
names(wide) <- sub("^mean[.]", "", names(wide))
names(wide) <- sub("^se[.]", "se_", names(wide))
for (m in methods) {
  names(wide)[names(wide) == m] <- paste0("mean_", m)
}
write.csv(wide, file.path(out_dir, "four_method_summary_wide.csv"),
  row.names = FALSE)

sweep_x <- function(sweep) switch(sweep, snr = "snr", n = "n", p = "p")
sweep_title <- function(sweep) switch(
  sweep,
  snr = sprintf("SNR (n = %d, p = %d)", BASE_N, BASE_P),
  n = sprintf("n (p = %d, SNR = %g)", BASE_P, BASE_SNR),
  p = sprintf("p (n = %d, SNR = %g)", BASE_N, BASE_SNR)
)
sweep_baseline <- function(sweep) switch(
  sweep, snr = BASE_SNR, n = BASE_N, p = BASE_P
)

finite_range <- function(x, log_axis = FALSE) {
  x <- x[is.finite(x)]
  if (log_axis) x <- x[x > 0]
  if (!length(x)) return(NULL)
  r <- range(x)
  if (r[1L] == r[2L]) {
    if (log_axis) r <- r * c(0.8, 1.25) else r <- r + c(-0.05, 0.05)
  }
  if (log_axis) {
    exp(log(r) + c(-0.08, 0.08) * diff(log(r)))
  } else {
    r + c(-0.08, 0.08) * diff(r)
  }
}

draw_panel <- function(data, pattern, sweep, criterion) {
  q <- data[
    data$pattern == pattern & data$sweep == sweep &
      data$criterion == criterion,
  ]
  xname <- sweep_x(sweep)
  log_y <- criterion %in% log_criteria
  if (!nrow(q) || all(!is.finite(q$mean))) {
    plot.new()
    title(main = sweep_title(sweep))
    text(0.5, 0.5, "not applicable", col = "grey40")
    return(invisible())
  }
  x <- q[[xname]]
  se0 <- ifelse(is.na(q$se), 0, q$se)
  limits <- c(q$mean - se0, q$mean + se0)
  if (log_y) limits <- limits[limits > 0]
  yrange <- finite_range(limits, log_y)
  if (is.null(yrange)) {
    plot.new()
    title(main = sweep_title(sweep))
    text(0.5, 0.5, "not available", col = "grey40")
    return(invisible())
  }
  plot(
    range(x), yrange, type = "n", log = if (log_y) "xy" else "x",
    xlab = "", ylab = "", main = sweep_title(sweep)
  )
  abline(h = pretty(yrange), col = "grey92")
  abline(v = sweep_baseline(sweep), col = "grey65", lty = 2)
  for (method in methods) {
    z <- q[q$method == method & is.finite(q$mean), ]
    if (!nrow(z)) next
    z <- z[order(z[[xname]]), ]
    zse <- ifelse(is.na(z$se), 0, z$se)
    lower <- z$mean - zse
    if (log_y) lower <- pmax(lower, yrange[1L])
    has_error <- is.finite(zse) & zse > 0 & (z$mean + zse) > lower
    if (any(has_error)) {
      suppressWarnings(arrows(
        z[[xname]][has_error], lower[has_error],
        z[[xname]][has_error], (z$mean + zse)[has_error],
        angle = 90, code = 3, length = 0.025,
        col = adjustcolor(method_colors[method], alpha.f = 0.45)
      ))
    }
    lines(
      z[[xname]], z$mean, type = "b", lwd = 1.8,
      pch = method_pch[method], lty = method_lty[method],
      col = method_colors[method]
    )
  }
}

draw_line_page <- function(data, covariance, criterion) {
  q <- data[data$covariance == covariance, ]
  old <- par(
    mfrow = c(3, 3), mar = c(3.2, 3.4, 2.5, 0.8),
    oma = c(3.5, 4.5, 4.7, 1)
  )
  on.exit(par(old))
  for (pattern in pattern_order) {
    for (sweep in sweep_order) {
      draw_panel(q, pattern, sweep, criterion)
      if (sweep == "snr") {
        mtext(pattern_label[pattern], side = 2, line = 2.5, font = 2)
      }
    }
  }
  mtext(
    paste0(criterion_label[criterion], " - ",
      ifelse(covariance == "clean", "clean active blocks", "correlated null variables")),
    side = 3, outer = TRUE, line = 2.5, cex = 1.2, font = 2
  )
  mtext(
    "Mean +/- 1 Monte Carlo SE; log x axes; dashed line = common baseline",
    side = 3, outer = TRUE, line = 1, cex = 0.8, col = "grey35"
  )
  legend(
    "bottom", inset = -0.31, xpd = NA, horiz = TRUE, bty = "n",
    legend = method_label[methods], col = method_colors[methods],
    pch = method_pch[methods], lty = method_lty[methods], cex = 0.88
  )
}

format_number <- function(x) {
  if (!is.finite(x)) return("--")
  ax <- abs(x)
  if (ax != 0 && (ax < 0.001 || ax >= 1000)) {
    formatC(x, format = "e", digits = 2)
  } else if (ax < 0.1) {
    formatC(x, format = "f", digits = 4)
  } else if (ax < 10) {
    formatC(x, format = "f", digits = 3)
  } else {
    formatC(x, format = "f", digits = 2)
  }
}

format_mean_se <- function(mean, se) {
  if (!is.finite(mean)) return("--")
  paste0(format_number(mean), " (", format_number(se), ")")
}

draw_table_section <- function(q, sweep, top, bottom) {
  xname <- sweep_x(sweep)
  values <- sort(unique(q[[xname]]))
  nrow_table <- length(values) + 1L
  y <- seq(top - 0.045, bottom + 0.015, length.out = nrow_table)
  columns <- c(0.08, 0.30, 0.51, 0.71, 0.90)
  headers <- c(switch(sweep, snr = "SNR", n = "n", p = "p"), method_label[methods])

  text(0.02, top, sweep_title(sweep), adj = 0, font = 2, cex = 0.9)
  rect(0.02, y[1L] - 0.017, 0.98, y[1L] + 0.02,
    col = "grey90", border = NA)
  text(columns, y[1L], headers, font = 2, cex = 0.68)
  abline_y <- numeric()
  for (i in seq_along(values)) {
    value <- values[i]
    yy <- y[i + 1L]
    if (i %% 2L == 0L) {
      rect(0.02, yy - 0.017, 0.98, yy + 0.017,
        col = "#F7F7F7", border = NA)
    }
    text(columns[1L], yy, format(value, trim = TRUE, scientific = FALSE), cex = 0.68)
    for (j in seq_along(methods)) {
      z <- q[q[[xname]] == value & q$method == methods[j], ]
      cell <- if (nrow(z)) format_mean_se(z$mean[1L], z$se[1L]) else "--"
      text(columns[j + 1L], yy, cell, cex = 0.64)
    }
    abline_y <- c(abline_y, yy - 0.018)
  }
  segments(0.02, abline_y, 0.98, abline_y, col = "grey88")
}

draw_table_page <- function(data, scenario, criterion) {
  q <- data[data$scenario == scenario & data$criterion == criterion, ]
  meta <- q[1L, ]
  old <- par(mar = rep(0.5, 4), xpd = NA)
  on.exit(par(old))
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  title_text <- paste0(
    criterion_label[criterion], "\n",
    ifelse(meta$covariance == "clean", "clean active blocks", "correlated null variables"),
    ": ", pattern_label[meta$pattern]
  )
  text(0.5, 0.975, title_text, font = 2, cex = 1.05)
  text(0.5, 0.925, "Entries are mean (Monte Carlo SE), based on 500 replicates",
    cex = 0.75, col = "grey35")
  draw_table_section(q[q$sweep == "snr", ], "snr", 0.89, 0.62)
  draw_table_section(q[q$sweep == "n", ], "n", 0.59, 0.33)
  draw_table_section(q[q$sweep == "p", ], "p", 0.30, 0.04)
}

draw_cover <- function(section = "combined") {
  old <- par(mar = rep(0, 4))
  on.exit(par(old))
  plot.new()
  title <- switch(section,
    combined = "Four-method matched sensitivity comparison",
    plots = "Four-method matched sensitivity: line plots",
    tables = "Four-method matched sensitivity: mean (SE) tables"
  )
  text(0.5, 0.77, title, font = 2, cex = 1.7)
  text(0.5, 0.66, paste(method_label[methods], collapse = "   |   "), cex = 1.0)
  text(0.5, 0.55,
    "SNR, n, and p sweeps; clean and correlated-null covariance designs",
    cex = 0.95)
  text(0.5, 0.46,
    "Lines and error bars: mean +/- 1 Monte Carlo SE; tables: mean (SE)",
    cex = 0.85, col = "grey35")
  text(0.5, 0.37,
    "Every point is based on 500 paired simulation replicates",
    cex = 0.85, col = "grey35")
}

draw_plot_section <- function() {
  one_factor <- summary[summary$sweep %in% sweep_order, ]
  for (covariance in covariance_designs) {
    for (criterion in criteria) {
      draw_line_page(one_factor, covariance, criterion)
    }
  }
}

draw_table_section_pages <- function() {
  one_factor <- summary[summary$sweep %in% sweep_order, ]
  scenarios <- unique(one_factor$scenario)
  scenarios <- scenarios[order(
    match(sub("_.*", "", scenarios), covariance_designs),
    match(sub("^[^_]+_", "", scenarios), pattern_order)
  )]
  for (scenario in scenarios) {
    for (criterion in criteria) {
      draw_table_page(one_factor, scenario, criterion)
    }
  }
}

pdf(file.path(out_dir, "four_method_comparison_plots.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
draw_cover("plots")
draw_plot_section()
dev.off()

pdf(file.path(out_dir, "four_method_comparison_tables.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
draw_cover("tables")
draw_table_section_pages()
dev.off()

pdf(file.path(out_dir, "four_method_comparison.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
draw_cover("combined")
draw_plot_section()
draw_cover("tables")
draw_table_section_pages()
dev.off()

message("wrote four-method comparison to ", normalizePath(out_dir))
