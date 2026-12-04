## Figures of the sign-Rashomon study.
## Rscript plot_sign_rashomon.R [results_dir]
## Needs results/summary.rds (summarize_sign_rashomon.R) and results/reps.
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "sign_rashomon_settings.R"))
res_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results")
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
S <- readRDS(file.path(res_dir, "summary.rds"))
long <- S$long

## Reference categorical order (blue, orange, aqua, yellow, magenta, green);
## line type and marker are a second encoding, so no series relies on color.
INK <- "#191919"
INK2 <- "#666666"
GRID <- "#e6e6e6"
SERIES <- data.frame(
  key = c("adalasso_uni", "uniLasso", "plain_ada1", "plain_anch05", "plain_anch1",
    "plain_orc_tw", "prior_anch1"),
  label = c("adalasso_uni (CV min)", "uniLasso (CV min)", "adalasso_uni, 1-SE rule (tau = 0)",
    "suni2D, 1/2-SE rule", "suni2D, 1-SE rule",
    "suni2D, best signs in 1-SE set", "suni2D + true-sign prior, 1-SE rule"),
  col = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"),
  lty = c(1, 2, 2, 1, 1, 3, 4), pch = c(16, 17, 2, 15, 18, 1, 0),
  stringsAsFactors = FALSE)

panel_axes <- function(x, xlab, ylab, main, log = "") {
  box(col = INK2, lwd = 0.6)
  axis(1, at = x, labels = x, col = INK2, col.axis = INK2, lwd = 0.6, cex.axis = 0.85)
  axis(2, col = INK2, col.axis = INK2, lwd = 0.6, las = 1, cex.axis = 0.85)
  mtext(xlab, 1, 2.2, col = INK2, cex = 0.8)
  mtext(ylab, 2, 2.9, col = INK2, cex = 0.8)
  mtext(main, 3, 0.4, adj = 0, col = INK, font = 2, cex = 0.9)
}

sweep_plot <- function(fam, file_stub, title) {
  b <- FAMILY_BASE[[fam]]
  sets <- names(designs)[vapply(designs, function(d) d$family == fam &&
    grepl("snr", d$sweep) && d$n == b[["n"]] && d$p == b[["p"]] && is.null(d$tau.grid) &&
    !grepl("E98", d$name), NA)]
  sets <- sets[sets %in% long$setting]
  if (length(sets) < 2L) return(invisible())
  snr <- vapply(designs[sets], `[[`, 0, "snr")
  o <- order(snr); sets <- sets[o]; snr <- snr[o]
  get <- function(k, m) {
    z <- long[long$method == k & long$metric == m, ]
    z <- z[match(sets, z$setting), ]
    cbind(mean = z$mean, se = z$se)
  }
  panels <- list(
    list(m = "rpe", lab = "population RPE (log scale)", main = "Prediction error", log = "y"),
    list(m = "rev", lab = "per replicate", main = "Reversed signs (signals)", log = ""),
    list(m = "bad_tw", lab = "per replicate", main = "Bad twists (wrong sign vs. univariate)", log = ""),
    list(m = "conf_ok", lab = "out of 2", main = "Conflict signals with the true sign", log = ""),
    list(m = "zero", lab = "per replicate", main = "True signals set to zero", log = ""),
    list(m = "fp", lab = "per replicate", main = "False positives", log = ""))
  draw <- function() {
    par(mfrow = c(2, 3), mar = c(3.4, 4.2, 2.2, 0.8), oma = c(5.6, 0, 2, 0),
      bg = "white", fg = INK2)
    for (pn in panels) {
      vals <- lapply(SERIES$key, get, m = pn$m)
      allv <- unlist(lapply(vals, function(v) c(v[, 1] - v[, 2], v[, 1] + v[, 2])))
      yl <- range(allv, na.rm = TRUE)
      if (pn$log == "") yl[1] <- min(0, yl[1])
      plot(NA, xlim = range(snr), ylim = yl, log = paste0("x", pn$log), axes = FALSE,
        xlab = "", ylab = "")
      abline(h = axTicks(2), col = GRID, lwd = 0.6)
      for (i in seq_len(nrow(SERIES))) {
        v <- vals[[i]]
        ok <- v[, 2] > 0
        if (any(ok)) suppressWarnings(arrows(snr[ok], (v[, 1] - v[, 2])[ok], snr[ok],
          (v[, 1] + v[, 2])[ok], angle = 90, code = 3, length = 0.02, col = SERIES$col[i], lwd = 0.8))
        lines(snr, v[, 1], col = SERIES$col[i], lty = SERIES$lty[i], lwd = 2)
        points(snr, v[, 1], col = SERIES$col[i], pch = SERIES$pch[i], cex = 1.1,
          bg = "white")
      }
      panel_axes(snr, "SNR", pn$lab, pn$main)
    }
    mtext(title, 3, 0.4, outer = TRUE, col = INK, font = 2)
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
    legend("bottom", legend = SERIES$label, col = SERIES$col, lty = SERIES$lty,
      pch = SERIES$pch, lwd = 2, ncol = 4, bty = "n", text.col = INK, cex = 1.05,
      inset = c(0, 0.005), seg.len = 3)
  }
  pdf(file.path(fig_dir, paste0(file_stub, ".pdf")), width = 13, height = 7.6)
  draw(); dev.off()
  png(file.path(fig_dir, paste0(file_stub, ".png")), width = 2600, height = 1520, res = 200)
  draw(); dev.off()
}

sweep_plot("mixS", "fig_mixS_snr",
  "mixS: weak collinear signals + sign-conflict blocks (n = 200, p = 50)")
sweep_plot("mixN", "fig_mixN_snr",
  "mixN: collinear blocks with nulls + sign-conflict blocks (n = 200, p = 50)")
sweep_plot("mixD", "fig_mixD_snr",
  "mixD: mixS + 15 independent weak signals (n = 500, p = 60)")

## ------------------------------------------------------------ example grid
## The first replicate of mixD SNR 5 (else mixS SNR 5) in which adalasso_uni
## reverses at least two signs and the suni2D 1-SE rule removes them, keeps
## both conflict signs and sets fewer true signals to zero than
## adalasso_uni's own 1-SE rule.
pick <- NULL
for (ex in c("mixD_snr5", "mixS_snr5")) {
  fs <- list.files(file.path(res_dir, "reps"), pattern = paste0("^", ex, "_r[0-9]+[.]rds$"),
    full.names = TRUE)
  for (f in fs) {
    r <- readRDS(f)
    if (is.null(r$grid)) next
    ru <- r$rules
    rownames(ru) <- sub("[.]col$", "", rownames(ru))
    if (ru["ada0", "rev"] >= 2 && ru["anch1", "rev"] == 0 && ru["anch1", "conf_ok"] == 2 &&
        ru["anch1", "zero"] < ru["ada1", "zero"] && ru["anch05", "rev"] < ru["ada0", "rev"]) {
      pick <- r
      pick$rules <- ru
      pick$ex <- ex
      break
    }
  }
  if (!is.null(pick)) break
}
if (!is.null(pick)) {
  g <- pick$grid
  nz <- length(g$zeta); na <- ncol(g$cvm)
  x <- log10(g$zeta / g$zeta[1])
  ypos <- (na - 1):0                       # column a -> position M..0
  thr <- pick$Rset[["ref_cvm"]] + pick$Rset[["ref_se"]]
  inR <- (!is.na(g$cvm) & g$cvm <= thr) * 1
  ramp <- c("#f4f8fd", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
  ## image wants increasing x and y: reorder columns so y = position 0..M
  ord_y <- rev(seq_len(na))
  draw_grid <- function(field, title, levels, legend_title, top_plus = FALSE) {
    z <- pmin(field[, ord_y], max(levels) - 0.5)   # clamp: the top class is "k+"
    zcut <- matrix(findInterval(z, levels, rightmost.closed = TRUE), nz, na)
    cols <- ramp[seq_len(length(levels) - 1L)]
    image(rev(x), 0:(na - 1), zcut[nz:1, ], col = cols, breaks = seq_len(length(levels)) - 0.5,
      axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
    contour(rev(x), 0:(na - 1), inR[nz:1, ord_y], levels = 0.5, drawlabels = FALSE,
      add = TRUE, col = INK, lwd = 1.6)
    ru <- pick$rules
    mk <- c(ada0 = 1, uniInf = 2, ada1 = 3, anch05 = 4, anch1 = 5, orc_tw = 6)
    for (nm in names(mk)) {
      i <- mk[[nm]]
      points(x[ru[nm, "k"]], na - ru[nm, "a"], pch = SERIES$pch[i], col = "white", cex = 1.9, lwd = 3)
      points(x[ru[nm, "k"]], na - ru[nm, "a"], pch = SERIES$pch[i], col = SERIES$col[i],
        cex = 1.5, lwd = 1.5)
    }
    box(col = INK2, lwd = 0.6)
    axis(1, col = INK2, col.axis = INK2, lwd = 0.6, cex.axis = 0.85)
    axis(2, at = c(0, 5, 10, 15, na - 1), labels = c("0 (tau = 0)", 5, 10, 15,
      paste0(na - 1, " (Inf)")), col = INK2, col.axis = INK2, lwd = 0.6, las = 1, cex.axis = 0.75)
    mtext("log10(zeta / zeta_max)", 1, 2.2, col = INK2, cex = 0.8)
    mtext("tau position (negative-threshold grid)", 2, 3.6, col = INK2, cex = 0.8)
    mtext(title, 3, 0.4, adj = 0, col = INK, font = 2, cex = 0.9)
    lab <- paste0(head(levels, -1) + 0.5, "")
    labs <- sprintf("%g", (head(levels, -1) + tail(levels, -1)) / 2)
    if (top_plus) labs[length(labs)] <- paste0(labs[length(labs)], "+")
    legend("topright", legend = labs,
      fill = cols, border = NA, bty = "o", bg = "white", box.col = GRID, cex = 0.7,
      title = legend_title, text.col = INK)
  }
  draw_ex <- function() {
    par(mfrow = c(1, 2), mar = c(3.4, 5.2, 2.2, 0.8), oma = c(3.6, 0, 2.2, 0), bg = "white")
    bt <- g$met$bad_tw
    mxb <- max(bt, na.rm = TRUE)
    draw_grid(bt, "Bad twists in each fitted model", seq(-0.5, min(mxb, 6) + 0.5, 1), "bad twists",
      top_plus = mxb > 6)
    draw_grid(g$met$conf_ok, "Conflict signals with the true sign", seq(-0.5, 2.5, 1), "of 2")
    mtext(sprintf("Example: %s, replicate %d. Black lines bound the 1-SE set (CV error within 1 SE of adalasso_uni).",
      sub("_snr", " SNR ", pick$ex), pick$rep), 3, 0.5, outer = TRUE, col = INK, font = 2)
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
    legend("bottom", legend = c("adalasso_uni (tau = 0 row, CV min)", "uniLasso (tau = Inf row, CV min)",
      SERIES$label[3:6]), col = SERIES$col[1:6], pch = SERIES$pch[1:6], pt.lwd = 1.5,
      ncol = 3, bty = "n", text.col = INK, cex = 0.8)
  }
  pdf(file.path(fig_dir, "fig_example_grid.pdf"), width = 11, height = 5.4)
  draw_ex(); dev.off()
  png(file.path(fig_dir, "fig_example_grid.png"), width = 2200, height = 1080, res = 200)
  draw_ex(); dev.off()
  cat("example replicate", pick$rep, "\n")
  print(round(pick$rules[c("ada0", "uniInf", "ada1", "anch05", "anch1", "orc_tw"),
    c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp", "frac")], 3))
}
cat("figures in", fig_dir, "\n")
