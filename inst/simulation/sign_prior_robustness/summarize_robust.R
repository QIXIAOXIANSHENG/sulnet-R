## Summaries of the sign-prior robustness study (run where the replicate
## files are; the outputs are small enough to copy).
##   Rscript summarize_robust.R <reps_dir> <out_dir> [settings]
## Writes to out_dir:
##   base.csv.gz     one row per setting x replicate x baseline method
##   rules.csv.gz    one row per setting x replicate x suni2D fit x rule:
##                   cvmin, cv1se (the package's choices), tau0 (CV minimum of
##                   the tau = 0 column: the sign-blind fit), tauInf (CV
##                   minimum of the tau = Inf column: the hard sign
##                   constraint) and oracle (smallest test RPE on the grid)
##   accept.csv.gz   one row per setting x replicate x fit: share of the grid
##                   cells whose test RPE is at most the replicate's worst /
##                   best baseline RPE, and the same with CV error
##   grid_<setting>.rds   per fit: cell means over replicates (nzeta x ntau)
##                   of RPE, its SD, every sign count, frac, and the share of
##                   replicates in which the cell beats the worst / best
##                   baseline (test RPE)
##   path_<setting>.rds   per fit: means along tau of RPE, frac and the sign
##                   counts, on the row of the fit's tau = 0 CV minimum (k0)
##                   and on the row of its CV minimum (kmin)
## Baselines of a replicate: adalasso_uni, uniLasso, uniLasso_loo, plain
## suni2D (cv.min) and suni2D with the true signs (sign and max interfaces,
## cv.min).
args <- commandArgs(trailingOnly = TRUE)
reps_dir <- args[1]
out_dir <- args[2]
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "robust_lib.R"))
settings <- if (length(args) >= 3L) strsplit(args[3], ",")[[1L]] else
  c("m1", "m1_snr1", "m6", "m6_snr10", "boston", "cps")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
BASE_SET <- c("adalasso_uni", "uniLasso", "uniLasso_loo")
BASE_FITS <- c("none", "true:sign", "true:max")
CELL_METRICS <- c("rpe", COUNT_NAMES)

base_rows <- list()
rule_rows <- list()
acc_rows <- list()
chk_rows <- list()
for (s in settings) {
  files <- list.files(reps_dir, sprintf("^%s_r[0-9]+[.]rds$", s), full.names = TRUE)
  if (!length(files)) next
  cat(s, ":", length(files), "replicates\n")
  G <- list()
  P <- list()
  for (fl in files) {
    r <- readRDS(fl)
    b <- r$base
    base_rows[[length(base_rows) + 1L]] <- data.frame(setting = s, rep = r$rep,
      method = rownames(b), b, seconds = unname(r$times[rownames(b)]), row.names = NULL)
    at <- function(g, k, a) {
      c(k = k, a = a, zeta_rel = g$zeta[k] / g$zeta[1L], frac = g$frac[k, a],
        cvm = g$cvm[k, a], rpe = g$rpe[k, a],
        vapply(COUNT_NAMES, function(m) as.numeric(g$counts[[m]][k, a]), 0))
    }
    ## replicate baselines: test RPE and CV error (with its SE)
    bf <- lapply(BASE_FITS, function(f) {
      g <- r$fits[[f]]
      c(rpe = g$rpe[g$sel[1, 1], g$sel[1, 2]], cvm = g$cvm[g$sel[1, 1], g$sel[1, 2]],
        cvsd = g$cvsd[g$sel[1, 1], g$sel[1, 2]])
    })
    brpe <- c(b[BASE_SET, "rpe"], vapply(bf, `[[`, 0, "rpe"))
    bcvm <- c(b[BASE_SET, "cvm"], vapply(bf, `[[`, 0, "cvm"))
    bcvsd <- c(b[BASE_SET, "cvsd"], vapply(bf, `[[`, 0, "cvsd"))
    worst <- max(brpe)
    best <- min(brpe)
    wcv <- which.max(bcvm)
    cv_thr <- bcvm[wcv] + bcvsd[wcv]
    ## tau = 0 invariance: a sign fit against plain suni2D; a max fit against
    ## the max fit with the same signed predictors (true:max for the flips,
    ## true_noise:max when every predictor is signed)
    ref_of <- function(f) {
      if (grepl(":sign$", f)) return("none")
      if (f %in% c("flip25:max", "flip50:max", "flipall:max")) return("true:max")
      if (f %in% c("flip25:max_sp", "flip50:max_sp", "flipall:max_sp")) return("true:max_sp")
      if (f %in% c("random:max", "flipall_noise:max")) return("true_noise:max")
      NA_character_
    }
    for (f in names(r$fits)) {
      rf <- ref_of(f)
      if (is.na(rf) || is.null(r$fits[[rf]])) next
      g1 <- r$fits[[f]]
      g0 <- r$fits[[rf]]
      a1 <- ncol(g1$rpe)
      a0 <- ncol(g0$rpe)
      k1 <- which.min(g1$cvm[, a1])
      k0 <- which.min(g0$cvm[, a0])
      chk_rows[[length(chk_rows) + 1L]] <- data.frame(setting = s, rep = r$rep, fit = f, ref = rf,
        same_zeta = isTRUE(all.equal(g1$zeta, g0$zeta)), same_k0 = k1 == k0,
        rpe_k0_diff = g1$rpe[k1, a1] - g0$rpe[k0, a0],
        max_rpe_diff = max(abs(g1$rpe[, a1] - g0$rpe[, a0]), na.rm = TRUE),
        max_cvm_rel_diff = max(abs(g1$cvm[, a1] - g0$cvm[, a0]) / g0$cvm[, a0], na.rm = TRUE))
    }
    for (f in names(r$fits)) {
      g <- r$fits[[f]]
      nz <- nrow(g$rpe)
      na <- ncol(g$rpe)
      k0 <- which.min(g$cvm[, na])
      kI <- which.min(g$cvm[, 1L])
      orc <- arrayInd(which.min(g$rpe), dim(g$rpe))
      cells <- rbind(cvmin = g$sel[1, ], cv1se = g$sel[2, ], tau0 = c(k0, na),
        tauInf = c(kI, 1L), oracle = orc[1L, ])
      m <- t(apply(unname(cells), 1L, function(z) at(g, z[1L], z[2L])))
      parts <- strsplit(f, ":", fixed = TRUE)[[1L]]
      rule_rows[[length(rule_rows) + 1L]] <- data.frame(setting = s, rep = r$rep, fit = f,
        scenario = parts[1L], interface = if (length(parts) > 1L) parts[2L] else "none",
        rule = rownames(cells), m, row.names = NULL)
      ok <- !is.na(g$rpe)
      pr <- if (f == "none") double(length(r$st)) else r$priors[[parts[1L]]]
      st <- r$st
      acc_rows[[length(acc_rows) + 1L]] <- data.frame(setting = s, rep = r$rep, fit = f,
        n_signal = sum(st != 0), n_okp = sum(st != 0 & pr == st),
        n_bad = sum(st != 0 & pr == -st), n_nop = sum(st != 0 & pr == 0),
        n_npr = sum(st == 0 & pr != 0), n_null = sum(st == 0),
        worst = worst, best = best, oracle = min(g$rpe, na.rm = TRUE),
        share_le_worst = mean(g$rpe[ok] <= worst), share_le_best = mean(g$rpe[ok] <= best),
        share_cv_le_worst = mean(g$cvm[ok] <= cv_thr, na.rm = TRUE),
        tau0_le_worst = mean(g$rpe[, na][ok[, na]] <= worst),
        constrained_le_worst = mean(g$rpe[, 1L][ok[, 1L]] <= worst),
        nzeta = nz, ntau = na, uncomputed = sum(!ok))
      ## grid accumulators
      if (is.null(G[[f]])) {
        z <- matrix(0, nz, na)
        G[[f]] <- list(n = z, rpe = z, rpe2 = z, frac = z, le_worst = z, le_best = z,
          counts = lapply(setNames(COUNT_NAMES, COUNT_NAMES), function(m) z))
        P[[f]] <- list(n = 0, k0 = matrix(0, length(CELL_METRICS) + 1L, na,
          dimnames = list(c(CELL_METRICS, "frac"), NULL)))
        P[[f]]$kmin <- P[[f]]$k0
      }
      gg <- G[[f]]
      v <- function(x) ifelse(ok, x, 0)
      gg$n <- gg$n + ok
      gg$rpe <- gg$rpe + v(g$rpe)
      gg$rpe2 <- gg$rpe2 + v(g$rpe^2)
      gg$frac <- gg$frac + v(g$frac)
      gg$le_worst <- gg$le_worst + v(g$rpe <= worst)
      gg$le_best <- gg$le_best + v(g$rpe <= best)
      for (m in COUNT_NAMES) gg$counts[[m]] <- gg$counts[[m]] + v(g$counts[[m]])
      G[[f]] <- gg
      row_of <- function(k) rbind(rpe = g$rpe[k, ], t(vapply(COUNT_NAMES,
        function(m) as.numeric(g$counts[[m]][k, ]), double(na))), frac = g$frac[k, ])
      P[[f]]$n <- P[[f]]$n + 1
      P[[f]]$k0 <- P[[f]]$k0 + row_of(k0)
      P[[f]]$kmin <- P[[f]]$kmin + row_of(g$sel[1, 1])
    }
  }
  grid <- lapply(G, function(gg) {
    n <- gg$n
    mn <- function(x) ifelse(n > 0, x / n, NA)
    list(n = n, rpe = mn(gg$rpe), rpe_sd = sqrt(pmax(mn(gg$rpe2) - mn(gg$rpe)^2, 0) *
      n / pmax(n - 1, 1)), frac = mn(gg$frac), le_worst = mn(gg$le_worst),
      le_best = mn(gg$le_best), counts = lapply(gg$counts, mn))
  })
  path <- lapply(P, function(pp) list(n = pp$n, k0 = pp$k0 / pp$n, kmin = pp$kmin / pp$n))
  saveRDS(grid, file.path(out_dir, sprintf("grid_%s.rds", s)))
  saveRDS(path, file.path(out_dir, sprintf("path_%s.rds", s)))
}
gz <- function(df, name) {
  con <- gzfile(file.path(out_dir, name), "w")
  utils::write.csv(df, con, row.names = FALSE)
  close(con)
}
gz(do.call(rbind, base_rows), "base.csv.gz")
gz(do.call(rbind, rule_rows), "rules.csv.gz")
gz(do.call(rbind, acc_rows), "accept.csv.gz")
gz(do.call(rbind, chk_rows), "tau0_check.csv.gz")
cat("done\n")
