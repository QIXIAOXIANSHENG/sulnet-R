## Tables (results/tables.md, results/*.csv) and figures (results/figures)
## from the outputs of summarize_robust.R.
##   Rscript report_robust.R [summary_dir] [results_dir]
suppressPackageStartupMessages({
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
sum_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results", "summary")
res_dir <- if (length(args) >= 2L) args[2L] else file.path(here, "results")
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

SETTINGS <- c("m1", "m1_snr1", "m6", "m6_snr10", "boston", "cps")
SET_LABEL <- c(m1 = "m1 (n 100, p 200, SNR 51)", m1_snr1 = "m1 (n 100, p 200, SNR 1)",
  m6 = "m6 (n 200, p 500, SNR 3)", m6_snr10 = "m6 (n 200, p 500, SNR 10)",
  boston = "BostonHousing2 (real X, SNR 3.4)", cps = "CPS1985 (real X, SNR 0.52)")
SCEN <- c("true", "half", "flip25", "flip50", "flipall", "true_noise", "noise", "random",
  "flipall_noise", "mix")
SCEN_LABEL <- c(none = "no prior (plain suni2D)", true = "true signs on the signals",
  half = "true signs on half of the signals", flip25 = "signals, 25% flipped",
  flip50 = "signals, 50% flipped", flipall = "signals, all flipped",
  true_noise = "true signals + random nulls", noise = "random signs on the nulls only",
  random = "random signs everywhere", flipall_noise = "all flipped + random nulls",
  mix = "half signed (1/3 flipped) + random nulls")
IFACE <- c("sign", "max", "max_sp")
BASE_SET <- c("adalasso_uni", "uniLasso", "uniLasso_loo")

rd <- function(name) utils::read.csv(gzfile(file.path(sum_dir, name)), stringsAsFactors = FALSE)
base <- rd("base.csv.gz")
rules <- rd("rules.csv.gz")
acc <- rd("accept.csv.gz")
se <- function(x) stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

## ------------------------------------------------------------- baselines
## Baseline rows: the three glmnet-type fits plus plain suni2D and suni2D with
## the true signs (both interfaces) at cv.min.
bfit <- rules[rules$rule == "cvmin" & rules$fit %in% c("none", "true:sign", "true:max"),
  c("setting", "rep", "fit", "rpe", "true", "wrong", "fp", "df")]
bfit$method <- c(none = "suni2D (no prior)", "true:sign" = "suni2D + true signs (sign)",
  "true:max" = "suni2D + true signs (max)")[bfit$fit]
bl <- rbind(base[base$method %in% c(BASE_SET, "lasso"), c("setting", "rep", "method", "rpe",
  "true", "wrong", "fp", "df")], bfit[, c("setting", "rep", "method", "rpe", "true", "wrong",
  "fp", "df")])
BASELINES <- c(BASE_SET, "suni2D (no prior)", "suni2D + true signs (sign)",
  "suni2D + true signs (max)")
bsum <- do.call(rbind, lapply(split(bl, list(bl$setting, bl$method), drop = TRUE), function(d) {
  data.frame(setting = d$setting[1], method = d$method[1], n = nrow(d), rpe = mean(d$rpe),
    se = se(d$rpe), true = mean(d$true), wrong = mean(d$wrong), fp = mean(d$fp))
}))
thr <- do.call(rbind, lapply(split(bsum[bsum$method %in% BASELINES, ], bsum$setting[bsum$method %in%
  BASELINES]), function(d) {
  w <- which.max(d$rpe)
  b <- which.min(d$rpe)
  data.frame(setting = d$setting[1], worst = d$method[w], worst_rpe = d$rpe[w],
    worst_se = d$se[w], T = d$rpe[w] + d$se[w], best = d$method[b], best_rpe = d$rpe[b],
    best_se = d$se[b], Tbest = d$rpe[b] + d$se[b])
}))
rownames(thr) <- thr$setting
utils::write.csv(bsum, file.path(res_dir, "baselines.csv"), row.names = FALSE)
utils::write.csv(thr, file.path(res_dir, "thresholds.csv"), row.names = FALSE)

## ------------------------------------------------------------- rules
rs <- do.call(rbind, lapply(split(rules, list(rules$setting, rules$fit, rules$rule), drop = TRUE),
  function(d) {
    data.frame(setting = d$setting[1], fit = d$fit[1], scenario = d$scenario[1],
      interface = d$interface[1], rule = d$rule[1], n = nrow(d), rpe = mean(d$rpe),
      se = se(d$rpe), med_rpe = stats::median(d$rpe), frac = mean(d$frac),
      zeta_rel = stats::median(d$zeta_rel),
      true = mean(d$true), wrong = mean(d$wrong), ok_true = mean(d$ok_true),
      bad_follow = mean(d$bad_follow), bad_true = mean(d$bad_true),
      nopr_true = mean(d$nopr_true), fp = mean(d$fp), fp_pr = mean(d$fp_pr),
      fp_follow = mean(d$fp_follow), viol = mean(d$viol), df = mean(d$df))
  }))
rs$T <- thr[rs$setting, "T"]
rs$ok <- rs$rpe <= rs$T
## paired differences (same replicate) to adalasso_uni and to the worst
## baseline method of the setting; nbad = wrongly signed signals
ada <- base[base$method == "adalasso_uni", c("setting", "rep", "rpe")]
names(ada)[3] <- "ada_rpe"
wm <- bl[bl$method == thr[bl$setting, "worst"], c("setting", "rep", "rpe")]
names(wm)[3] <- "worst_rpe"
nb <- acc[, c("setting", "rep", "fit", "n_bad", "n_okp", "n_npr")]
rr <- merge(merge(merge(rules, ada), wm), nb)
pd <- do.call(rbind, lapply(split(rr, list(rr$setting, rr$fit, rr$rule), drop = TRUE),
  function(d) {
    data.frame(setting = d$setting[1], fit = d$fit[1], rule = d$rule[1],
      d_ada = mean(d$rpe - d$ada_rpe), se_d_ada = se(d$rpe - d$ada_rpe),
      d_worst = mean(d$rpe - d$worst_rpe), se_d_worst = se(d$rpe - d$worst_rpe),
      share_le_worst_rep = mean(d$rpe <= d$worst_rpe),
      n_bad = mean(d$n_bad), n_okp = mean(d$n_okp), n_npr = mean(d$n_npr))
  }))
rs <- merge(rs, pd, by = c("setting", "fit", "rule"))
utils::write.csv(rs, file.path(res_dir, "rules_summary.csv"), row.names = FALSE)

## ------------------------------------------------------------- grid
## best fixed grid position (mean over replicates) and the share of grid
## positions with a mean RPE <= T; per-replicate oracle and share of cells <=
## the replicate's worst baseline
gsum <- list()
for (s in SETTINGS) {
  f <- file.path(sum_dir, sprintf("grid_%s.rds", s))
  if (!file.exists(f)) next
  G <- readRDS(f)
  for (fit in names(G)) {
    g <- G[[fit]]
    best <- which.min(g$rpe)
    kb <- arrayInd(best, dim(g$rpe))
    T <- thr[s, "T"]
    na <- ncol(g$rpe)
    ## strongest sign penalty (tau position, M = tau Inf) at which some zeta
    ## keeps the mean RPE <= T, and the mean saturation fraction there
    okc <- which(!is.na(g$rpe) & g$rpe <= T, arr.ind = TRUE)
    amin_ok <- if (nrow(okc)) min(okc[, 2]) else NA
    gsum[[length(gsum) + 1L]] <- data.frame(setting = s, fit = fit,
      max_pos_le_T = na - amin_ok,
      frac_at_max_pos = if (nrow(okc)) max(g$frac[okc[okc[, 2] == amin_ok, , drop = FALSE]]) else NA,
      best_pos_rpe = g$rpe[best], best_pos_k = kb[1], best_pos_a = kb[2],
      best_pos_frac = g$frac[best], share_pos_le_T = mean(g$rpe <= T, na.rm = TRUE),
      share_pos_le_T_tau0 = mean(g$rpe[, ncol(g$rpe)] <= T, na.rm = TRUE),
      share_pos_le_T_inf = mean(g$rpe[, 1L] <= T, na.rm = TRUE),
      best_pos_rpe_inf = min(g$rpe[, 1L], na.rm = TRUE))
  }
}
gsum <- do.call(rbind, gsum)
asum <- do.call(rbind, lapply(split(acc, list(acc$setting, acc$fit), drop = TRUE), function(d) {
  data.frame(setting = d$setting[1], fit = d$fit[1], oracle = mean(d$oracle),
    oracle_le_worst = mean(d$oracle <= d$worst), share_le_worst = mean(d$share_le_worst),
    share_le_best = mean(d$share_le_best), share_cv_le_worst = mean(d$share_cv_le_worst),
    constrained_le_worst = mean(d$constrained_le_worst), uncomputed = sum(d$uncomputed))
}))
grid_tab <- merge(gsum, asum, by = c("setting", "fit"))
utils::write.csv(grid_tab, file.path(res_dir, "grid_summary.csv"), row.names = FALSE)

## ------------------------------------------------------------- markdown
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
cell_rpe <- function(s, fit, rule) {
  r <- rs[rs$setting == s & rs$fit == fit & rs$rule == rule, ]
  if (!nrow(r)) return("")
  v <- fmt(r$rpe)
  if (isFALSE(r$ok)) v <- paste0("**", v, "**")
  v
}
md <- c("# Sign-prior robustness: tables", "",
  "Generated by `report_robust.R`. RPE = mean test prediction error over the",
  "replicates, relative to sigma^2 (0 = the truth). T = the worst baseline's mean",
  "RPE + its Monte Carlo SE; **bold** = above T.", "")
for (s in SETTINGS) {
  if (!s %in% thr$setting) next
  t <- thr[s, ]
  md <- c(md, paste0("## ", SET_LABEL[[s]]), "",
    sprintf("Worst baseline: %s, %s (SE %s), so T = %s. Best baseline: %s, %s.",
      t$worst, fmt(t$worst_rpe), fmt(t$worst_se), fmt(t$T), t$best, fmt(t$best_rpe)), "",
    "| baseline | RPE (SE) | true signs | wrong signs | FP |", "|---|---|---|---|---|")
  b <- bsum[bsum$setting == s, ]
  b <- b[match(c(BASELINES, "lasso"), b$method), ]
  b <- b[!is.na(b$method), ]
  md <- c(md, sprintf("| %s | %s (%s) | %s | %s | %s |", b$method, fmt(b$rpe), fmt(b$se),
    fmt(b$true, 2), fmt(b$wrong, 2), fmt(b$fp, 1)), "")
  md <- c(md, "RPE at the package's choices (cv.min / cv.1se) for each prior interface:", "",
    "| prior | sign: min | sign: 1-SE | max: min | max: 1-SE | max_sp: min | max_sp: 1-SE |",
    "|---|---|---|---|---|---|---|")
  for (sc in c("none", SCEN)) {
    if (sc == "none") {
      v <- c(cell_rpe(s, "none", "cvmin"), cell_rpe(s, "none", "cv1se"), rep("", 4))
    } else {
      v <- unlist(lapply(IFACE, function(i) c(cell_rpe(s, paste0(sc, ":", i), "cvmin"),
        cell_rpe(s, paste0(sc, ":", i), "cv1se"))))
    }
    md <- c(md, sprintf("| %s | %s |", SCEN_LABEL[[sc]], paste(v, collapse = " | ")))
  }
  md <- c(md, "", "Best fixed grid position (mean RPE over replicates; share of the grid",
    "positions whose mean RPE is <= T) and the mean per-replicate grid oracle:", "",
    "| prior | sign: best pos | sign: share <= T | sign: oracle | max: best pos | max: share <= T | max: oracle |",
    "|---|---|---|---|---|---|---|")
  for (sc in c("none", SCEN)) {
    v <- unlist(lapply(c("sign", "max"), function(i) {
      fit <- if (sc == "none") "none" else paste0(sc, ":", i)
      g <- grid_tab[grid_tab$setting == s & grid_tab$fit == fit, ]
      if (!nrow(g) || (sc == "none" && i == "max")) return(rep("", 3))
      bp <- fmt(g$best_pos_rpe)
      if (isTRUE(g$best_pos_rpe > thr[s, "T"])) bp <- paste0("**", bp, "**")
      c(bp, fmt(g$share_pos_le_T, 2), fmt(g$oracle))
    }))
    md <- c(md, sprintf("| %s | %s |", SCEN_LABEL[[sc]], paste(v, collapse = " | ")))
  }
  ## where the wrongly signed signals end up
  tz <- function(fit, rule) {
    r <- rs[rs$setting == s & rs$fit == fit & rs$rule == rule, ]
    if (!nrow(r) || r$n_bad == 0) return("")
    sprintf("%s / %s / %s", fmt(r$bad_true / r$n_bad, 2),
      fmt(1 - (r$bad_true + r$bad_follow) / r$n_bad, 2), fmt(r$bad_follow / r$n_bad, 2))
  }
  md <- c(md, "", "Signals given the wrong sign: share keeping the true sign / at 0 / taking the",
    "prior's sign, at cv.min, cv.1se and the CV minimum of the tau = Inf column:", "",
    "| prior | interface | wrongly signed | cv.min | cv.1se | tau = Inf |", "|---|---|---|---|---|---|")
  for (sc in c("flip25", "flip50", "flipall", "random", "flipall_noise", "mix")) {
    for (i in IFACE) {
      fit <- paste0(sc, ":", i)
      r <- rs[rs$setting == s & rs$fit == fit & rs$rule == "cvmin", ]
      if (!nrow(r)) next
      md <- c(md, sprintf("| %s | %s | %s | %s | %s | %s |", SCEN_LABEL[[sc]], i, fmt(r$n_bad, 1),
        tz(fit, "cvmin"), tz(fit, "cv1se"), tz(fit, "tauInf")))
    }
  }
  ## nulls with a random prior
  md <- c(md, "", "Nulls given a random sign: false positives among them (nonzero; with the",
    "prior's sign) and all false positives, at cv.min and cv.1se. Plain suni2D for comparison.", "",
    "| prior | interface | signed nulls | cv.min FP (prior's sign) | cv.1se FP (prior's sign) | all FP cv.min | all FP cv.1se |",
    "|---|---|---|---|---|---|---|")
  pl <- rs[rs$setting == s & rs$fit == "none", ]
  md <- c(md, sprintf("| no prior | - | 0 | - | - | %s | %s |", fmt(pl$fp[pl$rule == "cvmin"], 2),
    fmt(pl$fp[pl$rule == "cv1se"], 2)))
  for (sc in c("true_noise", "noise", "random", "flipall_noise", "mix")) {
    for (i in IFACE) {
      fit <- paste0(sc, ":", i)
      a <- rs[rs$setting == s & rs$fit == fit & rs$rule == "cvmin", ]
      b <- rs[rs$setting == s & rs$fit == fit & rs$rule == "cv1se", ]
      if (!nrow(a)) next
      md <- c(md, sprintf("| %s | %s | %s | %s (%s) | %s (%s) | %s | %s |", SCEN_LABEL[[sc]], i,
        fmt(a$n_npr, 1), fmt(a$fp_pr, 2), fmt(a$fp_follow, 2), fmt(b$fp_pr, 2),
        fmt(b$fp_follow, 2), fmt(a$fp, 2), fmt(b$fp, 2)))
    }
  }
  md <- c(md, "")
}
writeLines(md, file.path(res_dir, "tables.md"))
cat("wrote", file.path(res_dir, "tables.md"), "\n")

## ------------------------------------------------------------- README tables
## condensed cross-setting tables (results/readme_tables.md)
SHORT <- c(m1 = "m1 SNR 51", m1_snr1 = "m1 SNR 1", m6 = "m6 SNR 3", m6_snr10 = "m6 SNR 10",
  boston = "Boston", cps = "CPS")
RD_SCEN <- c("true", "half", "flip25", "flip50", "flipall", "true_noise", "noise", "random",
  "flipall_noise", "mix")
hdr <- function(first) c(paste0("| ", first, " | ", paste(SHORT[SETTINGS], collapse = " | "), " |"),
  paste0("|---", strrep("|---", length(SETTINGS)), "|"))
val <- function(s, fit, rule) {
  r <- rs[rs$setting == s & rs$fit == fit & rs$rule == rule, ]
  if (!nrow(r)) return(NA)
  r$rpe
}
cellf <- function(v, s) {
  if (is.na(v)) return("")
  x <- fmt(v)
  if (v > thr[s, "T"]) x <- paste0("**", x, "**")
  x
}
rm_md <- c("# Condensed tables for the README", "")
rm_md <- c(rm_md, "Thresholds:", "", hdr("quantity"),
  paste0("| worst baseline | ", paste(thr[SETTINGS, "worst"], collapse = " | "), " |"),
  paste0("| T = worst + 1 SE | ", paste(fmt(thr[SETTINGS, "T"]), collapse = " | "), " |"),
  paste0("| adalasso_uni | ", paste(sapply(SETTINGS, function(s) fmt(bsum$rpe[bsum$setting == s &
    bsum$method == "adalasso_uni"])), collapse = " | "), " |"),
  paste0("| plain suni2D, cv.min / cv.1se | ", paste(sapply(SETTINGS, function(s)
    paste(fmt(val(s, "none", "cvmin")), "/", fmt(val(s, "none", "cv1se")))), collapse = " | "), " |"),
  "")
for (i in IFACE) {
  rm_md <- c(rm_md, sprintf("RPE, cv.min / cv.1se, interface `%s` (bold = above T):", i), "",
    hdr("prior"))
  for (sc in RD_SCEN) {
    fit <- paste0(sc, ":", i)
    cells <- sapply(SETTINGS, function(s) {
      a <- val(s, fit, "cvmin")
      b <- val(s, fit, "cv1se")
      if (is.na(a)) return("")
      paste(cellf(a, s), "/", cellf(b, s))
    })
    if (all(cells == "")) next
    rm_md <- c(rm_md, sprintf("| `%s` | %s |", sc, paste(cells, collapse = " | ")))
  }
  rm_md <- c(rm_md, "")
}
for (i in c("sign", "max")) {
  rm_md <- c(rm_md, sprintf(paste("Grid, interface `%s`: best fixed position (mean RPE) /",
    "share of positions with mean RPE <= T / strongest tau position (of 19) with a cell <= T:"), i),
    "", hdr("prior"))
  for (sc in c("none", RD_SCEN)) {
    fit <- if (sc == "none") "none" else paste0(sc, ":", i)
    cells <- sapply(SETTINGS, function(s) {
      g <- grid_tab[grid_tab$setting == s & grid_tab$fit == fit, ]
      if (!nrow(g)) return("")
      paste(cellf(g$best_pos_rpe, s), "/", fmt(g$share_pos_le_T, 2), "/",
        ifelse(is.na(g$max_pos_le_T), "-", g$max_pos_le_T))
    })
    rm_md <- c(rm_md, sprintf("| `%s` | %s |", sc, paste(cells, collapse = " | ")))
  }
  rm_md <- c(rm_md, "")
}
writeLines(rm_md, file.path(res_dir, "readme_tables.md"))

## ------------------------------------------------------------- figures
## Light-surface chart chrome and the reference blue ramp (ordinal steps)
INK <- "#191919"
INK2 <- "#666666"
GRIDC <- "#e7e7e7"
theme_r <- theme_minimal(base_size = 9) +
  theme(text = element_text(colour = INK), axis.text = element_text(colour = INK2),
    axis.title = element_text(colour = INK2), strip.text = element_text(colour = INK, face = "bold"),
    panel.grid.major = element_line(colour = GRIDC, linewidth = 0.3), panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = INK2),
    legend.position = "top", legend.title = element_blank(),
    plot.background = element_rect(fill = "#ffffff", colour = NA))
CLASS_COL <- c("<= best baseline" = "#0f4a96", "<= worst baseline (T)" = "#519ced",
  "> T" = "#cce3fd")
NTAU_FIG <- 20L
IF_LABEL <- c(sign = "sign only (univariate weights)", max = "package default (beta = signs)",
  max_sp = "package default + sign.penalty = \"prior\"")

## 1. Where on the grid is the mean RPE acceptable?
for (s in SETTINGS) {
  f <- file.path(sum_dir, sprintf("grid_%s.rds", s))
  if (!file.exists(f)) next
  G <- readRDS(f)
  T <- thr[s, "T"]
  Tb <- thr[s, "Tbest"]
  rows <- list()
  for (fit in names(G)) {
    if (fit == "none") next
    parts <- strsplit(fit, ":", fixed = TRUE)[[1L]]
    g <- G[[fit]]
    nz <- nrow(g$rpe)
    na <- ncol(g$rpe)
    cls <- ifelse(g$rpe <= Tb, names(CLASS_COL)[1], ifelse(g$rpe <= T, names(CLASS_COL)[2],
      names(CLASS_COL)[3]))
    rows[[length(rows) + 1L]] <- data.frame(scenario = parts[1], interface = parts[2],
      k = rep(seq_len(nz), na), pos = rep(na - seq_len(na), each = nz), cls = as.vector(cls))
  }
  df <- do.call(rbind, rows)
  df$scenario <- factor(df$scenario, SCEN, SCEN_LABEL[SCEN])
  df$interface <- factor(df$interface, IFACE, IF_LABEL[IFACE])
  df$cls <- factor(df$cls, names(CLASS_COL))
  ## median cell of the package's choices over the replicates
  ch <- rules[rules$setting == s & rules$rule %in% c("cvmin", "cv1se") & rules$fit != "none", ]
  ch <- stats::aggregate(cbind(k, a) ~ scenario + interface + rule, ch, stats::median)
  ch$pos <- (NTAU_FIG - ch$a)
  ch$scenario <- factor(ch$scenario, SCEN, SCEN_LABEL[SCEN])
  ch$interface <- factor(ch$interface, IFACE, IF_LABEL[IFACE])
  ch$rule <- factor(ch$rule, c("cvmin", "cv1se"), c("cv.min (median cell)", "cv.1se (median cell)"))
  p <- ggplot(df, aes(pos, k)) + geom_raster(aes(fill = cls)) +
    geom_point(data = ch, aes(shape = rule), colour = INK, fill = "#ffffff", size = 2.2,
      stroke = 0.7) +
    scale_shape_manual(values = c(21, 24)) +
    facet_grid(interface ~ scenario, labeller = label_wrap_gen(18)) +
    scale_fill_manual(values = CLASS_COL, drop = FALSE, na.value = "#ffffff") +
    scale_y_reverse(expand = c(0, 0), breaks = c(1, 25, 50, 75, 100)) +
    scale_x_continuous(expand = c(0, 0), breaks = c(0, 19), labels = c("0", "Inf")) +
    labs(x = "tau position (0 = no sign penalty, Inf = sign constraint)",
      y = "zeta index (1 = largest)",
      title = sprintf("%s: mean test RPE over the zeta-tau grid", SET_LABEL[[s]]),
      subtitle = sprintf("T = worst baseline + 1 SE = %.3f (%s); best baseline + 1 SE = %.3f (%s)",
        T, thr[s, "worst"], Tb, thr[s, "best"])) +
    theme_r + theme(panel.grid.major = element_blank(), panel.spacing = unit(4, "pt"))
  ggsave(file.path(fig_dir, sprintf("grid_%s.png", s)), p, width = 15, height = 5.6, dpi = 130)
}

## 2. Signals with a wrong prior along tau, on the row of the fit's tau = 0
##    CV minimum: share keeping the true sign, at 0, or taking the prior's sign
WRONG_SCEN <- c("flip25", "flip50", "flipall", "random", "flipall_noise", "mix")
STATE_COL <- c("true sign" = "#257de0", "zero" = "#00b894", "prior's (wrong) sign" = "#f47230")
nbad <- stats::aggregate(n_bad ~ setting + fit, acc, mean)
for (ifc in c("sign", "max")) {
  rows <- list()
  rows_rpe <- list()
  for (s in SETTINGS) {
    f <- file.path(sum_dir, sprintf("path_%s.rds", s))
    if (!file.exists(f)) next
    P <- readRDS(f)
    for (sc in c(WRONG_SCEN, "true", "half", "true_noise", "noise")) {
      fit <- paste0(sc, ":", ifc)
      if (is.null(P[[fit]])) next
      m <- P[[fit]]$k0
      na <- ncol(m)
      pos <- na - seq_len(na)
      rows_rpe[[length(rows_rpe) + 1L]] <- data.frame(setting = s, scenario = sc, pos = pos,
        rpe = m["rpe", ], frac = m["frac", ])
      if (!sc %in% WRONG_SCEN) next
      nb <- nbad$n_bad[nbad$setting == s & nbad$fit == fit]
      if (!length(nb) || nb == 0) next
      tr <- m["bad_true", ] / nb
      fo <- m["bad_follow", ] / nb
      rows[[length(rows) + 1L]] <- data.frame(setting = s, scenario = sc, pos = rep(pos, 3),
        state = rep(names(STATE_COL), each = na), share = c(tr, 1 - tr - fo, fo))
    }
  }
  if (!length(rows)) next
  df <- do.call(rbind, rows)
  df$setting <- factor(df$setting, SETTINGS, SET_LABEL[SETTINGS])
  df$scenario <- factor(df$scenario, WRONG_SCEN, SCEN_LABEL[WRONG_SCEN])
  df$state <- factor(df$state, names(STATE_COL))
  p <- ggplot(df, aes(pos, share, colour = state, linetype = state)) +
    geom_line(linewidth = 0.7) +
    facet_grid(setting ~ scenario, labeller = label_wrap_gen(22)) +
    scale_colour_manual(values = STATE_COL) +
    scale_linetype_manual(values = c(1, 2, 4)) +
    scale_x_continuous(breaks = c(0, 5, 10, 15, 19), labels = c("0", "5", "10", "15", "Inf")) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    labs(x = "tau position on the row of the tau = 0 CV minimum", y = "share of the wrongly signed signals",
      title = sprintf("Signals given the wrong sign: where they go along tau (%s)", IF_LABEL[[ifc]])) +
    theme_r
  ggsave(file.path(fig_dir, sprintf("wrong_signals_path_%s.png", ifc)), p, width = 12,
    height = 10, dpi = 130)
  ## RPE along the same row, against T and the best baseline
  dr <- do.call(rbind, rows_rpe)
  dr$T <- thr[dr$setting, "T"]
  dr$Tb <- thr[dr$setting, "Tbest"]
  sc_all <- c("true", "half", "true_noise", "noise", WRONG_SCEN)
  dr$scenario <- factor(dr$scenario, sc_all, SCEN_LABEL[sc_all])
  dr$setting <- factor(dr$setting, SETTINGS, SET_LABEL[SETTINGS])
  p <- ggplot(dr, aes(pos, rpe)) +
    geom_hline(aes(yintercept = T), colour = "#ec4647", linetype = 2, linewidth = 0.4) +
    geom_hline(aes(yintercept = Tb), colour = INK2, linetype = 3, linewidth = 0.4) +
    geom_line(colour = "#257de0", linewidth = 0.7) +
    facet_grid(setting ~ scenario, scales = "free_y", labeller = label_wrap_gen(16)) +
    scale_x_continuous(breaks = c(0, 10, 19), labels = c("0", "10", "Inf")) +
    scale_y_log10() +
    labs(x = "tau position on the row of the tau = 0 CV minimum", y = "mean test RPE (log scale)",
      title = sprintf("RPE along tau (%s)", IF_LABEL[[ifc]]),
      subtitle = "dashed: T = worst baseline + 1 SE; dotted: best baseline + 1 SE") +
    theme_r
  ggsave(file.path(fig_dir, sprintf("rpe_path_%s.png", ifc)), p, width = 15, height = 10, dpi = 130)
}
cat("figures in", fig_dir, "\n")
