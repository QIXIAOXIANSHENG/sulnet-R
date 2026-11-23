## Line plots for the matched Gaussian sensitivity study.
## Usage: Rscript plot_matched_sensitivity.R [results_dir]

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
figure_dir <- file.path(results_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

summary <- read.csv(file.path(results_dir, "matched_summary.csv"),
  stringsAsFactors = FALSE)
tau <- read.csv(file.path(results_dir, "tau_summary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE)
tau_profile <- read.csv(file.path(results_dir, "tau_profile_summary.csv"),
  stringsAsFactors = FALSE)
paired <- read.csv(file.path(results_dir, "paired_summary.csv"),
  stringsAsFactors = FALSE)

method_colors <- c(
  suni2D = "#1976D2", uniLasso = "#1B9E77",
  uniLasso_loo = "#E69F00", lasso = "#E76F9A",
  adalasso_uni = "#228B22", adalasso_lasso = "#5E4AE3"
)
method_pch <- c(
  suni2D = 16, uniLasso = 17, uniLasso_loo = 2,
  lasso = 15, adalasso_uni = 18, adalasso_lasso = 5
)
pattern_order <- c("positive", "aligned", "conflict")
sweep_order <- c("snr", "n", "p")
pattern_label <- c(
  positive = "all positive", aligned = "mixed signs, aligned",
  conflict = "sign conflict"
)
criterion_label <- c(
  rpe = "Population relative prediction error",
  rr = "Prediction error relative to the null",
  rel_sse = "Relative coefficient estimation error",
  tpr = "True-positive rate",
  fp = "Number of false positives",
  fdp = "False-discovery proportion",
  active_sign = "Correct sign among active variables",
  neg = "Negative coefficients estimated negative",
  conflict_recovery = "Sign-conflicted coefficients recovered",
  support = "Number of selected variables",
  seconds = "Seconds per method, including CV"
)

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

draw_main_panel <- function(data, pattern, sweep, criterion) {
  q <- data[
    data$pattern == pattern & data$sweep == sweep &
      data$criterion == criterion,
  ]
  xname <- sweep_x(sweep)
  log_y <- criterion %in% c("rpe", "rr", "rel_sse", "seconds")
  if (!nrow(q) || all(is.na(q$mean))) {
    plot.new()
    title(main = sweep_title(sweep))
    text(0.5, 0.5, "not applicable / not available", col = "grey40")
    return(invisible())
  }
  x <- q[[xname]]
  se0 <- ifelse(is.na(q$se), 0, q$se)
  yrange <- finite_range(c(q$mean - se0, q$mean + se0), log_y)
  if (is.null(yrange)) {
    plot.new()
    title(main = sweep_title(sweep))
    text(0.5, 0.5, "not applicable", col = "grey40")
    return(invisible())
  }
  plot(
    range(x), yrange, type = "n", log = if (log_y) "xy" else "x",
    xlab = "", ylab = "", main = sweep_title(sweep), xaxt = "s"
  )
  abline(v = sweep_baseline(sweep), col = "grey65", lty = 2)
  abline(h = pretty(yrange), col = "grey92", lty = 1)
  for (method in matched_method_names) {
    z <- q[q$method == method & is.finite(q$mean), ]
    if (!nrow(z)) next
    z <- z[order(z[[xname]]), ]
    zse <- ifelse(is.na(z$se), 0, z$se)
    lower <- z$mean - zse
    if (log_y) lower <- pmax(lower, min(yrange[yrange > 0]))
    arrows(
      z[[xname]], lower, z[[xname]], z$mean + zse,
      angle = 90, code = 3, length = 0.025,
      col = adjustcolor(method_colors[method], alpha.f = 0.45)
    )
    lines(
      z[[xname]], z$mean, type = "b", lwd = 1.7,
      pch = method_pch[method], col = method_colors[method]
    )
  }
}

draw_main_page <- function(data, covariance, criterion) {
  q <- data[data$covariance == covariance, ]
  old <- par(
    mfrow = c(3, 3), mar = c(3.2, 3.4, 2.5, 0.8),
    oma = c(3.5, 4.5, 4.5, 1)
  )
  on.exit(par(old))
  for (pattern in pattern_order) {
    for (sweep in sweep_order) {
      draw_main_panel(q, pattern, sweep, criterion)
      if (sweep == "snr") {
        mtext(pattern_label[pattern], side = 2, line = 2.5, font = 2)
      }
    }
  }
  mtext(
    paste0(criterion_label[criterion], " - ",
      ifelse(covariance == "clean", "clean active blocks", "correlated null variables")),
    side = 3, outer = TRUE, line = 2.2, cex = 1.25, font = 2
  )
  mtext("Mean +/- 1 Monte Carlo SE; log x axes; dashed line = common baseline",
    side = 3, outer = TRUE, line = 0.7, cex = 0.82, col = "grey35")
  legend(
    "bottom", inset = -0.31, xpd = NA, horiz = TRUE, bty = "n",
    legend = matched_method_names, col = method_colors[matched_method_names],
    pch = method_pch[matched_method_names], lty = 1, cex = 0.76
  )
}

main_criteria <- c(
  "rpe", "rr", "rel_sse", "tpr", "fp", "fdp", "active_sign", "neg",
  "conflict_recovery", "support", "seconds"
)
pdf(file.path(results_dir, "matched_sensitivity_plots.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
for (covariance in covariance_designs) {
  if (!any(summary$covariance == covariance)) next
  for (criterion in main_criteria) {
    draw_main_page(summary, covariance, criterion)
  }
}
dev.off()

for (covariance in covariance_designs) {
  if (!any(summary$covariance == covariance)) next
  for (criterion in main_criteria) {
    png(
      file.path(figure_dir, paste0(paste(covariance, criterion, sep = "_"), ".png")),
      width = 2100, height = 1575, res = 150
    )
    draw_main_page(summary, covariance, criterion)
    dev.off()
  }
}

## Factorial interaction plots: n on x, one line per p, columns are SNR and
## rows are methods.  Each scenario gets one page per criterion.
factorial_page <- function(data, scenario, criterion) {
  q <- data[
    data$scenario == scenario & data$sweep == "factorial" &
      data$criterion == criterion,
  ]
  p_levels <- sort(unique(q$p))
  p_colors <- setNames(c("#0072B2", "#E69F00", "#CC79A7"), p_levels)
  old <- par(
    mfrow = c(length(matched_method_names), length(FACTORIAL_SNR)),
    mar = c(2.5, 3, 1.8, 0.6), oma = c(3.5, 4.5, 4.5, 1)
  )
  on.exit(par(old))
  for (method in matched_method_names) {
    for (snr in FACTORIAL_SNR) {
      z <- q[q$method == method & q$snr == snr, ]
      zse <- ifelse(is.na(z$se), 0, z$se)
      yrange <- finite_range(c(z$mean - zse, z$mean + zse), TRUE)
      if (!nrow(z) || is.null(yrange)) {
        plot.new()
        next
      }
      plot(
        range(z$n), yrange, type = "n", log = "xy", xlab = "", ylab = "",
        main = if (method == matched_method_names[1L]) {
          paste("SNR", snr)
        } else {
          ""
        }
      )
      abline(h = pretty(yrange), col = "grey92")
      for (p in p_levels) {
        zz <- z[z$p == p, ]
        zz <- zz[order(zz$n), ]
        lines(zz$n, zz$mean, type = "b", col = p_colors[as.character(p)],
          pch = 16, lwd = 1.5)
      }
      if (snr == FACTORIAL_SNR[1L]) {
        mtext(method, side = 2, line = 2.1, cex = 0.7)
      }
    }
  }
  mtext(
    paste0(criterion_label[criterion], ": factorial interactions - ", scenario),
    side = 3, outer = TRUE, line = 2, cex = 1.15, font = 2
  )
  mtext("n (log scale)", side = 1, outer = TRUE, line = 2)
  legend(
    "bottom", inset = -0.27, xpd = NA, horiz = TRUE, bty = "n",
    legend = paste("p =", p_levels), col = p_colors, pch = 16, lty = 1
  )
}

pdf(file.path(results_dir, "factorial_interactions.pdf"),
  width = 12, height = 15, onefile = TRUE)
for (scenario in unique(summary$scenario[summary$sweep == "factorial"])) {
  for (criterion in c("rpe", "rel_sse")) {
    factorial_page(summary, scenario, criterion)
  }
}
dev.off()

## Tau behavior over the one-factor sweeps.
tau_metric_label <- c(
  tau_strength_mean = "Selected tau-path strength (0 weak, 1 strong)",
  log10_tau_over_zeta_mean = "Selected log10(tau / zeta)",
  tau_at_weakest_mean = "Probability CV selects the weakest tau",
  weak_tau_within_1se_mean = "Probability weakest tau is within one SE",
  weak_tau_excess_mean = "CV excess at weakest tau (noise units)",
  theta_negative_active_mean = "Active coefficients opposing marginal prior",
  theta_negative_conflict_mean = "Conflicted coefficients opposing marginal prior",
  prior_wrong_active_mean = "Wrong sample marginal sign among active variables"
)

draw_tau_page <- function(data, covariance, metric) {
  old <- par(
    mfrow = c(3, 3), mar = c(3.1, 3.4, 2.4, 0.8),
    oma = c(2.5, 4.5, 4.5, 1)
  )
  on.exit(par(old))
  for (pattern in pattern_order) {
    for (sweep in sweep_order) {
      q <- data[
        data$covariance == covariance & data$pattern == pattern &
          data$sweep == sweep,
      ]
      xname <- sweep_x(sweep)
      y <- q[[metric]]
      se_name <- sub("_mean$", "_se", metric)
      se <- q[[se_name]]
      se[is.na(se)] <- 0
      ok <- is.finite(y)
      if (!any(ok)) {
        plot.new(); title(main = sweep_title(sweep));
        text(0.5, 0.5, "not applicable / not available", col = "grey40")
        next
      }
      q <- q[ok, ]; y <- y[ok]; se <- se[ok]
      ord <- order(q[[xname]])
      q <- q[ord, ]; y <- y[ord]; se <- se[ord]
      yrange <- finite_range(c(y - se, y + se), FALSE)
      plot(
        range(q[[xname]]), yrange, type = "n", log = "x",
        xlab = "", ylab = "", main = sweep_title(sweep)
      )
      abline(v = sweep_baseline(sweep), col = "grey65", lty = 2)
      abline(h = pretty(yrange), col = "grey92")
      arrows(q[[xname]], y - se, q[[xname]], y + se,
        angle = 90, code = 3, length = 0.025, col = "#1976D266")
      lines(q[[xname]], y, type = "b", pch = 16, lwd = 1.8,
        col = method_colors["suni2D"])
      if (sweep == "snr") {
        mtext(pattern_label[pattern], side = 2, line = 2.5, font = 2)
      }
    }
  }
  mtext(
    paste0(tau_metric_label[metric], " - ", covariance),
    side = 3, outer = TRUE, line = 2, cex = 1.2, font = 2
  )
  mtext("Mean +/- 1 Monte Carlo SE", side = 3, outer = TRUE,
    line = 0.6, cex = 0.82, col = "grey35")
}

pdf(file.path(results_dir, "suni_tau_plots.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
for (covariance in covariance_designs) {
  if (!any(tau$covariance == covariance)) next
  for (metric in names(tau_metric_label)) {
    if (metric %in% names(tau)) draw_tau_page(tau, covariance, metric)
  }
}

## Profiled tau CV surface at the common baseline.
baseline_profile <- tau_profile[
  tau_profile$n == BASE_N & tau_profile$p == BASE_P &
    tau_profile$snr == BASE_SNR,
]
if (nrow(baseline_profile)) {
  old <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  for (covariance in covariance_designs) {
    q <- baseline_profile[baseline_profile$covariance == covariance, ]
    profile_se <- ifelse(is.na(q$cv_excess_se), 0, q$cv_excess_se)
    yrange <- finite_range(c(
      q$cv_excess_mean - profile_se,
      q$cv_excess_mean + profile_se
    ), FALSE)
    if (!nrow(q) || is.null(yrange)) { plot.new(); next }
    plot(c(0, 1), yrange, type = "n", xlab = "Tau strength (0 weak, 1 strong)",
      ylab = "Profiled CV excess (noise units)", main = covariance)
    abline(h = 0, col = "grey70", lty = 2)
    cols <- c(positive = "#0072B2", aligned = "#009E73", conflict = "#D55E00")
    for (pattern in pattern_order) {
      z <- q[q$pattern == pattern, ]
      z <- z[order(z$tau_strength), ]
      lines(z$tau_strength, z$cv_excess_mean, type = "b", pch = 16,
        lwd = 1.7, col = cols[pattern])
    }
    legend("topleft", legend = pattern_label, col = cols, pch = 16,
      lty = 1, bty = "n", cex = 0.82)
  }
  mtext("suni2D profiled tau CV loss at n = 200, p = 500, SNR = 3",
    side = 3, outer = TRUE, font = 2, cex = 1.15)
  par(old)
}
dev.off()

## Direct paired RPE differences to show where suni2D lies between uniLasso
## and the univariate adaptive lasso.  Negative means suni2D has lower RPE.
link_comparisons <- c(
  suni_minus_uni = "suni2D - uniLasso",
  suni_minus_uni_loo = "suni2D - uniLasso LOO",
  suni_minus_adalasso_uni = "suni2D - AdaLasso-Uni"
)
link_colors <- c(
  suni_minus_uni = method_colors["uniLasso"],
  suni_minus_uni_loo = method_colors["uniLasso_loo"],
  suni_minus_adalasso_uni = method_colors["adalasso_uni"]
)

linkage_page <- function(data, covariance) {
  old <- par(
    mfrow = c(3, 3), mar = c(3.1, 3.4, 2.4, 0.8),
    oma = c(3.5, 4.5, 4.5, 1)
  )
  on.exit(par(old))
  for (pattern in pattern_order) {
    for (sweep in sweep_order) {
      q <- data[
        data$covariance == covariance & data$pattern == pattern &
          data$sweep == sweep & data$criterion == "rpe" &
          data$comparison %in% names(link_comparisons),
      ]
      xname <- sweep_x(sweep)
      paired_se <- ifelse(is.na(q$paired_se), 0, q$paired_se)
      yrange <- finite_range(c(
        q$mean_difference - paired_se,
        q$mean_difference + paired_se, 0
      ), FALSE)
      if (!nrow(q) || is.null(yrange)) { plot.new(); next }
      plot(range(q[[xname]]), yrange, type = "n", log = "x",
        xlab = "", ylab = "", main = sweep_title(sweep))
      abline(h = 0, col = "grey45", lty = 2)
      abline(v = sweep_baseline(sweep), col = "grey75", lty = 2)
      for (comparison in names(link_comparisons)) {
        z <- q[q$comparison == comparison, ]
        z <- z[order(z[[xname]]), ]
        lines(z[[xname]], z$mean_difference, type = "b", pch = 16,
          lwd = 1.7, col = link_colors[comparison])
      }
      if (sweep == "snr") {
        mtext(pattern_label[pattern], side = 2, line = 2.5, font = 2)
      }
    }
  }
  mtext(
    paste0("Paired RPE differences: suni2D linkage - ", covariance),
    side = 3, outer = TRUE, line = 2, cex = 1.2, font = 2
  )
  mtext("Negative values favor suni2D", side = 3, outer = TRUE,
    line = 0.6, cex = 0.82, col = "grey35")
  legend(
    "bottom", inset = -0.31, xpd = NA, horiz = TRUE, bty = "n",
    legend = link_comparisons, col = link_colors, pch = 16, lty = 1
  )
}

pdf(file.path(results_dir, "suni_linkage_plots.pdf"),
  width = 14, height = 10.5, onefile = TRUE)
for (covariance in covariance_designs) {
  if (any(paired$covariance == covariance)) linkage_page(paired, covariance)
}
dev.off()

message("wrote plots to ", normalizePath(results_dir))

