## Every table of the sign-prior report (inst/simulation/paper_notes/linear_sign_rashomon.md),
## computed from the baseline-panel results in results/ and the original archives
## that the panel joins to. Run from the package root:
##   Rscript inst/simulation/sign_baseline_panel/report_tables.R
## Writes inst/simulation/sign_baseline_panel/results/report_tables.md.
##
## Conventions used throughout
##   CV min / 1-SE  each method's own CV-minimum and 1-SE selections
##   L / W / H      per design (or dataset), the candidate's mean error is lower
##                  than / within / higher than the reference's by more than one
##                  paired Monte Carlo SE (SD of the replicate-paired differences
##                  divided by sqrt(number of pairs)); columns marked "at 2 SE"
##                  use two paired SEs instead
##   ratio          ratio of mean errors per design; "GM" = geometric mean of
##                  these ratios over designs
##   best band      CV loss at or below the cutoff (minimum CV loss + its SE) of
##                  the baseline -- lasso, adalasso_uni or adalasso_lasso -- with
##                  the lowest CV minimum in that replicate
dir <- "inst/simulation/sign_baseline_panel/results"
out <- file.path(dir, "report_tables.md")
rd <- function(f) read.csv(if (grepl("gz$", f)) gzfile(file.path(dir, f)) else file.path(dir, f),
  stringsAsFactors = FALSE)
mc <- function(v, d = 3) {
  v <- v[is.finite(v)]
  sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(v), sd(v) / sqrt(length(v)))
}
f2 <- function(v, d = 2) sprintf(paste0("%.", d, "f"), mean(v, na.rm = TRUE))
md <- function(df) {
  cat("| ", paste(names(df), collapse = " | "), " |\n", sep = "")
  cat("|", paste(ifelse(seq_along(df) == 1L, "---", "---:"), collapse = "|"), "|\n", sep = "")
  for (i in seq_len(nrow(df))) cat("| ", paste(unlist(df[i, ]), collapse = " | "), " |\n", sep = "")
  cat("\n")
}
cls <- function(d, k = 1) {
  se <- sd(d) / sqrt(length(d))
  if (mean(d) < -k * se) "L" else if (mean(d) > k * se) "H" else "W"
}
lwh <- function(k) sprintf("%d / %d / %d", sum(k == "L"), sum(k == "W"), sum(k == "H"))
gm <- function(r) exp(mean(log(r)))
BASELINES <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso")
HONEST <- c("lasso", "adalasso_uni", "adalasso_lasso")
RULE <- c(min = "CV min", cvmin = "CV min", `1se` = "1-SE", cv1se = "1-SE")
sink(out)

## ======================================================================= Study 1
R <- rd("rashomon_rows.csv.gz")
R$correct <- R$pos_ok + R$neg_ok
R$omit <- R$pos_0 + R$neg_0
R$rev <- R$pos_rev + R$neg_rev
R$fp <- R$null_pos + R$null_neg
R$rule[R$rule == "cvmin"] <- "min"
R$rule[R$rule == "cv1se"] <- "1se"
R$sel <- paste(R$method, R$rule)
LAB1 <- c(lasso = "Lasso", adalasso_uni = "adalasso_uni", adalasso_lasso = "adalasso_lasso",
  uniLasso = "uniLasso", suni2D_plain = "suni2D, no prior", suni2D_prior = "suni2D, true signs")
SEL1 <- paste(rep(names(LAB1), each = 2), c("min", "1se"))
lab1 <- function(s) paste0(LAB1[[sub(" .*", "", s)]], ", ", RULE[[sub(".* ", "", s)]])
## designs: 17 data designs on the default grids; three grid variants
DES1 <- data.frame(id = c("mixS_snr1", "mixS_snr2", "mixS_snr5", "mixS_snr10", "mixS_snr20",
  "mixS_snr5_n100", "mixS_snr5_p100", "mixS_snr5_p200", "mixN_snr2", "mixN_snr5", "mixN_snr10",
  "mixD_snr2", "mixD_snr5", "mixD_snr10", "mixD_snr20", "mixD_snr5_n200", "mixD_E98_snr5"),
  family = c(rep("mixS", 8), rep("mixN", 3), rep("mixD", 6)),
  n = c(200, 200, 200, 200, 200, 100, 200, 200, 200, 200, 200, 500, 500, 500, 500, 200, 500),
  p = c(50, 50, 50, 50, 50, 50, 100, 200, 50, 50, 50, 60, 60, 60, 60, 60, 60),
  snr = c(1, 2, 5, 10, 20, 5, 5, 5, 2, 5, 10, 2, 5, 10, 20, 5, 5), stringsAsFactors = FALSE)
GRIDVAR <- c(mixS_snr5_rect = "mixS_snr5", mixD_snr10_lf6 = "mixD_snr10", mixD_snr20_lf6 = "mixD_snr20")
stopifnot(all(c(DES1$id, names(GRIDVAR)) %in% R$id))
cat("# Study 1: designed sign conflicts\n\n")
cat(sprintf("Replicates per design: %s\n\n", paste(range(table(unique(R[R$kind == "main", c("id", "rep")])$id)), collapse = "-")))
fam5 <- c(mixS = "mixS_snr5", mixN = "mixN_snr5", mixD = "mixD_snr5")
one_metric <- function(col, d = 3) {
  do.call(rbind, lapply(SEL1, function(s) {
    v <- vapply(fam5, function(id) mc(R[[col]][R$id == id & R$sel == s], d), "")
    data.frame(Fit = lab1(s), t(v), check.names = FALSE)
  }))
}
cat("**Table 1.1. Population RPE at SNR 5, mean (MCSE) over 200 replicates**\n\n")
md(one_metric("rpe"))
cat("**Table 1.2. Coefficient SSE at SNR 5, mean (MCSE)**\n\n")
md(one_metric("sse"))
cat("**Table 1.3. Signal fates at SNR 5: correct / omitted / reversed (signals), and false positives (nulls)**\n\n")
sig <- do.call(rbind, lapply(SEL1, function(s) {
  v <- unlist(lapply(fam5, function(id) {
    z <- R[R$id == id & R$sel == s, ]
    c(paste(f2(z$correct), f2(z$omit), f2(z$rev), sep = " / "), f2(z$fp))
  }))
  data.frame(Fit = lab1(s), t(v), check.names = FALSE)
}))
nsig <- vapply(fam5, function(id) { z <- R[R$id == id, ][1, ]; z$pos_ok + z$pos_0 + z$pos_rev + z$neg_ok + z$neg_0 + z$neg_rev }, 0)
nnull <- c(mixS = 50, mixN = 50, mixD = 60) - nsig
names(sig)[-1] <- c(rbind(sprintf("%s (%d signals)", names(fam5), nsig), sprintf("%s FP (of %d)", names(fam5), nnull)))
md(sig)
cat("**Negative conflict effects kept with the correct sign (of 2), SNR 5**\n\n")
md(do.call(rbind, lapply(SEL1, function(s) data.frame(Fit = lab1(s),
  t(vapply(fam5, function(id) f2(R$neg_ok[R$id == id & R$sel == s]), "")), check.names = FALSE))))
cat("**Best-band membership (of 200), SNR 5**\n\n")
md(do.call(rbind, lapply(SEL1, function(s) data.frame(Fit = lab1(s),
  t(vapply(fam5, function(id) as.character(sum(R$in_best[R$id == id & R$sel == s], na.rm = TRUE)), "")),
  check.names = FALSE))))
## paired comparisons of true-sign suni2D (1-SE and CV min) with every baseline selection
pair1 <- function(id, a, b, col = "rpe") {
  x <- R[R$id == id & R$sel == a, c("rep", col)]
  y <- R[R$id == id & R$sel == b, c("rep", col)]
  m <- merge(x, y, by = "rep")
  list(cls = cls(m[[2]] - m[[3]]), cls2 = cls(m[[2]] - m[[3]], 2), ratio = mean(m[[2]]) / mean(m[[3]]),
    diff = mean(m[[2]] - m[[3]]), se = sd(m[[2]] - m[[3]]) / sqrt(nrow(m)))
}
cat("**Table 1.4. True-sign suni2D against each baseline over the 17 designs: lower / within / higher (RPE; SSE)**\n\n")
tab <- do.call(rbind, lapply(c("suni2D_prior 1se", "suni2D_prior min"), function(cand) {
  do.call(rbind, lapply(paste(rep(BASELINES, 2), rep(c("min", "1se"), each = 4)), function(ref) {
    pr <- lapply(DES1$id, function(id) pair1(id, cand, ref))
    ks <- vapply(DES1$id, function(id) pair1(id, cand, ref, "sse")$cls, "")
    data.frame(Candidate = lab1(cand), Reference = lab1(ref),
      `RPE L / W / H` = lwh(vapply(pr, `[[`, "", "cls")),
      `RPE L / W / H at 2 SE` = lwh(vapply(pr, `[[`, "", "cls2")),
      `RPE ratio, GM` = sprintf("%.2f", gm(vapply(pr, `[[`, 0, "ratio"))), `SSE L / W / H` = lwh(ks),
      check.names = FALSE)
  }))
}))
md(tab)
rv <- R[R$id %in% DES1$id & R$sel == "suni2D_prior 1se", ]
cat(sprintf("True-sign suni2D at 1-SE over the 17 designs: %d reversed true signals in %d replicate fits.\n\n",
  sum(rv$rev), nrow(rv)))
cat("**Table A1. Every designed setting: true-sign suni2D at 1-SE against the best baseline at its CV minimum**\n\n")
best1 <- function(id) {
  m <- vapply(paste(BASELINES, "min"), function(s) mean(R$rpe[R$id == id & R$sel == s]), 0)
  names(which.min(m))
}
A1 <- do.call(rbind, lapply(seq_len(nrow(DES1)), function(i) {
  id <- DES1$id[i]
  b <- best1(id)
  p <- pair1(id, "suni2D_prior 1se", b)
  q <- pair1(id, "suni2D_prior 1se", b, "sse")
  z <- R[R$id == id & R$sel == "suni2D_prior 1se", ]
  y <- R[R$id == id & R$sel == b, ]
  data.frame(Design = id, `n, p, SNR` = sprintf("%d, %d, %g", DES1$n[i], DES1$p[i], DES1$snr[i]),
    `Best baseline (CV min)` = LAB1[[sub(" .*", "", b)]], `Its RPE` = sprintf("%.3f", mean(y$rpe)),
    `suni2D RPE` = sprintf("%.3f", mean(z$rpe)), `Difference (MCSE)` = sprintf("%+.4f (%.4f) %s", p$diff, p$se, p$cls),
    `SSE ratio` = sprintf("%.2f", q$ratio), `Reversed: suni2D / baseline` = paste(f2(z$rev), f2(y$rev), sep = " / "),
    `False pos.: suni2D / baseline` = paste(f2(z$fp, 1), f2(y$fp, 1), sep = " / "),
    `In best band` = sum(z$in_best), check.names = FALSE)
}))
md(A1)
cat("**Table A2. Mean RPE of every fit in all 20 designed settings (17 designs + 3 grid variants)**\n\n")
A2 <- do.call(rbind, lapply(c(DES1$id, names(GRIDVAR)), function(id) {
  v <- vapply(SEL1, function(s) sprintf("%.3f", mean(R$rpe[R$id == id & R$sel == s])), "")
  data.frame(Design = id, t(v), check.names = FALSE)
}))
names(A2)[-1] <- vapply(SEL1, lab1, "")
md(A2)
cat("Grid variants: mixS_snr5_rect uses the rectangular tau grid; mixD_snr10_lf6 and mixD_snr20_lf6 extend the zeta grid to 1e-6. Baseline fits are identical to the parent design.\n\n")
SE <- rd("rashomon_se_compare.csv.gz")
cat(sprintf("CV SE check (suni2D per-observation SE at the tau = 0 endpoint / adalasso_uni fold-level SE, same replicate): %d replicates, median ratio %.3f, quartiles %.3f-%.3f; design medians %.3f-%.3f\n\n",
  nrow(SE), median(SE$ratio), quantile(SE$ratio, 0.25), quantile(SE$ratio, 0.75),
  min(tapply(SE$ratio, SE$id, median)), max(tapply(SE$ratio, SE$id, median))))
cat("**Table A3. Correlation-matrix pilot designs (20 replicates each): mean RPE**\n\n")
pids <- unique(R$id[R$kind == "pilot"])
A3 <- do.call(rbind, lapply(pids, function(id) {
  v <- vapply(SEL1, function(s) sprintf("%.3f", mean(R$rpe[R$id == id & R$sel == s])), "")
  data.frame(Design = id, t(v), check.names = FALSE)
}))
names(A3)[-1] <- vapply(SEL1, lab1, "")
md(A3)

## ======================================================================= Study 2
S0 <- rd("semisynth22_rows.csv.gz")
cat("# Study 2: actual predictor rows of 22 datasets\n\n")
fails <- S0[!is.na(S0$error), ]
cat("Failed baseline fits (replicates excluded from the pairs that involve them):\n\n")
md(setNames(as.data.frame(table(paste(fails$id, fails$method)), stringsAsFactors = FALSE),
  c("Design and method", "Replicates")))
S <- S0[is.na(S0$error), ]
dsn <- read.csv("inst/sign_prior_data/simulation/results/sim_designs.csv", stringsAsFactors = FALSE)
S <- merge(S, dsn[, c("id", "dataset", "family", "truth", "level", "signals", "signed",
  "prior_wrong")], by = "id")
S$sel <- paste(S$method, S$rule)
LAB2 <- c(lasso = "Lasso", adalasso_uni = "adalasso_uni", adalasso_lasso = "adalasso_lasso",
  uniLasso = "uniLasso", suni2D_zeta_tau = "suni2D, no prior",
  suni2D_sign = "suni2D, theory signs, marginal weights", suni2D_sign_max = "suni2D, theory signs, max weights",
  suni2D_sign_sp = "suni2D, theory signs, max weights, tau on signed only",
  suni2D_true = "suni2D, true signs, marginal weights (oracle)",
  suni2D_true_max = "suni2D, true signs, max weights (oracle)")
lab2 <- function(s) paste0(LAB2[[sub(" .*", "", s)]], ", ", RULE[[sub(".* ", "", s)]])
DMEAN <- aggregate(err ~ id + sel, S, mean)
best2 <- function(id, rule = "min") {
  m <- vapply(BASELINES, function(b) DMEAN$err[DMEAN$id == id & DMEAN$sel == paste(b, rule)], 0)
  paste(names(which.min(m)), rule)
}
BEST2 <- setNames(vapply(unique(S$id), best2, ""), unique(S$id))
per2 <- function(cand, ref, ids) {
  a <- S[S$sel == cand & S$id %in% ids, c("id", "rep", "err", "sse_std", "correct", "wrong")]
  if (identical(ref, "best")) {
    b <- do.call(rbind, lapply(ids, function(id) S[S$sel == BEST2[[id]] & S$id == id,
      c("id", "rep", "err", "sse_std", "correct", "wrong")]))
  } else {
    b <- S[S$sel == ref & S$id %in% ids, c("id", "rep", "err", "sse_std", "correct", "wrong")]
  }
  m <- merge(a, b, by = c("id", "rep"))
  do.call(rbind, lapply(split(m, m$id), function(z) data.frame(id = z$id[1], n = nrow(z),
    cls = cls(z$err.x - z$err.y), cls2 = cls(z$err.x - z$err.y, 2), ratio = mean(z$err.x) / mean(z$err.y),
    sse = mean(z$sse_std.x) / mean(z$sse_std.y), dcor = mean(z$correct.x - z$correct.y),
    drev = mean(z$wrong.x - z$wrong.y))))
}
cell <- function(p) sprintf("%s (%.2f)", lwh(p$cls), gm(p$ratio))
for (lv in c("real", "strong")) {
  cat(sprintf("**Table 2.1%s. %s noise: theory signs with max weights against each baseline** (designs lower / within / higher; GM error ratio in brackets)\n\n",
    if (lv == "real") "" else " (appendix)", if (lv == "real") "Realistic" else "Strong"))
  tab <- do.call(rbind, lapply(c("gaussian", "binomial"), function(fam) {
    ids <- unique(S$id[S$family == fam & S$level == lv])
    do.call(rbind, lapply(c(BASELINES, "best"), function(b) {
      ref_min <- if (b == "best") "best" else paste(b, "min")
      p1 <- per2("suni2D_sign_max 1se", ref_min, ids)
      data.frame(Outcome = sprintf("%s (%d designs)", if (fam == "gaussian") "Gaussian" else "Binary", length(ids)),
        Reference = if (b == "best") "best baseline per design" else LAB2[[b]],
        `CV min vs CV min` = cell(per2("suni2D_sign_max min", ref_min, ids)),
        `1-SE vs 1-SE` = if (b == "best") "" else cell(per2("suni2D_sign_max 1se", paste(b, "1se"), ids)),
        `suni2D 1-SE vs baseline CV min` = cell(p1), `Same at 2 SE` = lwh(p1$cls2), check.names = FALSE)
    }))
  }))
  md(tab)
  cat(sprintf("**Table 2.2%s. %s noise: every suni2D variant against lasso and the best baseline**\n\n",
    if (lv == "real") "" else " (appendix)", if (lv == "real") "Realistic" else "Strong"))
  tab <- do.call(rbind, lapply(c("gaussian", "binomial"), function(fam) {
    ids <- unique(S$id[S$family == fam & S$level == lv])
    do.call(rbind, lapply(c("suni2D_zeta_tau", "suni2D_sign", "suni2D_sign_max", "suni2D_sign_sp",
      "suni2D_true", "suni2D_true_max"), function(c0) {
      data.frame(Outcome = if (fam == "gaussian") "Gaussian" else "Binary", Fit = LAB2[[c0]],
        `CV min vs lasso CV min` = cell(per2(paste(c0, "min"), "lasso min", ids)),
        `1-SE vs lasso 1-SE` = cell(per2(paste(c0, "1se"), "lasso 1se", ids)),
        `1-SE vs lasso CV min` = cell(per2(paste(c0, "1se"), "lasso min", ids)),
        `1-SE vs best baseline CV min` = cell(per2(paste(c0, "1se"), "best", ids)), check.names = FALSE)
    }))
  }))
  md(tab)
  for (fam in c("gaussian", "binomial")) {
    ids <- unique(S$id[S$family == fam & S$level == lv])
    sub <- DMEAN[DMEAN$id %in% ids & !grepl("suni2D_true", DMEAN$sel), ]
    best <- do.call(rbind, lapply(split(sub, sub$id), function(z) z[which.min(z$err), ]))
    grp <- ifelse(grepl("^suni2D_sign", best$sel), "suni2D with theory signs",
      ifelse(grepl("^suni2D_zeta", best$sel), "suni2D without a prior", "a baseline"))
    cat(sprintf("Lowest mean error among practical fits, %s %s noise (%d designs): %s; by fit: %s\n\n", fam, lv,
      length(ids), paste(names(table(grp)), table(grp), sep = " ", collapse = ", "),
      paste(names(table(best$sel)), table(best$sel), sep = " ", collapse = ", ")))
  }
}
cat("**Best-band membership (share of replicates), by outcome and noise level**\n\n")
ib <- aggregate(in_best ~ sel + family + level, S, mean)
ib$col <- paste(ifelse(ib$family == "gaussian", "Gaussian", "Binary"),
  ifelse(ib$level == "real", "realistic", "strong"), sep = ", ")
ib <- reshape(ib[, c("sel", "col", "in_best")], idvar = "sel", timevar = "col", direction = "wide")
ib <- ib[order(match(sub(" .*", "", ib$sel), names(LAB2)), ib$sel), ]
ibtab <- data.frame(Fit = vapply(ib$sel, lab2, ""), check.names = FALSE)
for (cc in c("Gaussian, realistic", "Binary, realistic", "Gaussian, strong", "Binary, strong"))
  ibtab[[cc]] <- sprintf("%.3f", ib[[paste0("in_best.", cc)]])
md(ibtab)
detail2 <- function(id, sels) {
  x <- S[S$id == id, ]
  tab <- do.call(rbind, lapply(sels, function(s) {
    z <- x[x$sel == s, ]
    data.frame(Fit = lab2(s), Error = mc(z$err, 4), `Std. SSE` = mc(z$sse_std, 3),
      `Correct / omitted / reversed` = paste(f2(z$correct), f2(z$zero_sig), f2(z$wrong), sep = " / "),
      `False pos.` = f2(z$fp), `Prior violations` = f2(z$viol), `In best band` = sum(z$in_best, na.rm = TRUE),
      check.names = FALSE)
  }))
  cat(sprintf("**%s** (%d replicates)\n\n", id, length(unique(x$rep))))
  md(tab)
}
SEL2 <- c(paste(rep(BASELINES, each = 2), c("min", "1se")),
  paste(rep(c("suni2D_zeta_tau", "suni2D_sign", "suni2D_sign_max"), each = 2), c("min", "1se")))
cat("**Table 2.3. Examples**\n\n")
for (id in c("BostonHousing2_sparse_real", "CPS1985_sparse_real", "Auto_fit_real", "pension401k_fit_real")) detail2(id, SEL2)
cat("**Table 2.4. Signals whose recorded direction is wrong under the fitted truth (realistic noise)**: mean counts per replicate, true sign / omitted / follows the wrong prior\n\n")
mis_ids <- dsn$id[dsn$truth == "fit" & dsn$level == "real" & dsn$prior_wrong > 0]
md(do.call(rbind, lapply(mis_ids, function(id) {
  k <- dsn$prior_wrong[dsn$id == id]
  fate <- function(s) {
    z <- S[S$id == id & S$sel == s, ]
    sprintf("%.2f / %.2f / %.2f", mean(z$mis_true), k - mean(z$mis_true) - mean(z$mis_follow), mean(z$mis_follow))
  }
  e <- function(s) mean(S$err[S$id == id & S$sel == s])
  data.frame(Dataset = dsn$dataset[dsn$id == id], `Mislabeled signals` = k,
    `Lasso, CV min` = fate("lasso min"), `Lasso, 1-SE` = fate("lasso 1se"),
    `Theory max, CV min` = fate("suni2D_sign_max min"), `Theory max, 1-SE` = fate("suni2D_sign_max 1se"),
    `Error ratio, theory max 1-SE / lasso CV min` = sprintf("%.2f", e("suni2D_sign_max 1se") / e("lasso min")),
    `Error ratio, theory max CV min / lasso CV min` = sprintf("%.2f", e("suni2D_sign_max min") / e("lasso min")),
    `Mean error, lasso CV min / theory max 1-SE` = sprintf("%.4f / %.4f", e("lasso min"), e("suni2D_sign_max 1se")),
    `Total test MSE, theory max 1-SE vs lasso CV min` = if (dsn$family[dsn$id == id] == "gaussian")
      sprintf("%+.2f%%", 100 * ((1 + e("suni2D_sign_max 1se")) / (1 + e("lasso min")) - 1)) else "",
    check.names = FALSE)
})))
mis_tot <- function(s) {
  r <- vapply(mis_ids, function(id) {
    z <- S[S$id == id & S$sel == s, ]
    c(mean(z$mis_true), mean(z$mis_follow))
  }, numeric(2))
  k <- sum(dsn$prior_wrong[match(mis_ids, dsn$id)])
  sprintf("%.2f / %.2f / %.2f", sum(r[1, ]), k - sum(r[1, ]) - sum(r[2, ]), sum(r[2, ]))
}
cat(sprintf("Summed over the %d datasets (%d mislabeled signals), true sign / omitted / follows the wrong prior per replicate: lasso CV min %s; lasso 1-SE %s; theory max CV min %s; theory max 1-SE %s\n\n",
  length(mis_ids), sum(dsn$prior_wrong[match(mis_ids, dsn$id)]), mis_tot("lasso min"), mis_tot("lasso 1se"),
  mis_tot("suni2D_sign_max min"), mis_tot("suni2D_sign_max 1se")))
cat("**Table 2.5. Signal fates and coefficient error, realistic noise**: per-replicate means averaged over designs; standardized SSE as the geometric mean over designs of its ratio to lasso CV min\n\n")
SEL25 <- c(paste(rep(BASELINES, each = 2), c("min", "1se")),
  paste(rep(c("suni2D_zeta_tau", "suni2D_sign", "suni2D_sign_max"), each = 2), c("min", "1se")))
md(do.call(rbind, lapply(c("gaussian", "binomial"), function(fam) {
  ids <- unique(S$id[S$family == fam & S$level == "real"])
  a <- aggregate(cbind(correct, zero_sig, wrong, fp, viol, sse_std) ~ id + sel,
    S[S$id %in% ids & S$sel %in% SEL25, ], mean)
  a <- merge(a, setNames(a[a$sel == "lasso min", c("id", "sse_std")], c("id", "sse_lasso")), by = "id")
  do.call(rbind, lapply(SEL25, function(s) {
    b <- a[a$sel == s, ]
    data.frame(Outcome = sprintf("%s (%d designs, %.2f signals on average)", if (fam == "gaussian") "Gaussian" else "Binary",
      length(ids), mean(dsn$signals[dsn$id %in% ids])), Fit = lab2(s), Correct = f2(b$correct),
      Omitted = f2(b$zero_sig), Reversed = f2(b$wrong), `False pos.` = f2(b$fp),
      `Prior violations` = sprintf("%.3f", mean(b$viol)),
      `Std. SSE / lasso CV min (GM)` = sprintf("%.2f", gm(b$sse_std / b$sse_lasso)), check.names = FALSE)
  }))
})))
for (fam in c("gaussian", "binomial")) {
  z <- S[S$family == fam & S$level == "real" & S$sel == "suni2D_sign_max 1se", ]
  cat(sprintf("Theory max 1-SE, %s realistic noise: replicates with any prior violation %d of %d (mean %.4f per replicate)\n\n",
    fam, sum(z$viol > 0), nrow(z), mean(z$viol)))
}

## ======================================================================= Study 3
Q <- rd("robust_rows.csv.gz")
NFLIP <- c(m1_snr1 = 4, m6 = 3, boston = 2, cps = 2)
NSIG <- c(m1_snr1 = 15, m6 = 12, boston = 8, cps = 9)
NFLIP50 <- round(NSIG / 2)  # as robust_lib.R draws them: R rounds 4.5 to 4 and 7.5 to 8
ROWS3 <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso", "none", "true:sign", "flip25:sign",
  "flip50:sign", "flipall:sign", "true:max", "flip25:max", "flip50:max", "flipall:max", "noise:max")
LAB3 <- c(lasso = "Lasso", adalasso_uni = "adalasso_uni", adalasso_lasso = "adalasso_lasso",
  uniLasso = "uniLasso", none = "suni2D, no prior",
  `true:sign` = "Marginal weights: all signal signs correct", `flip25:sign` = "Marginal weights: 25% of signal signs flipped",
  `flip50:sign` = "Marginal weights: 50% flipped", `flipall:sign` = "Marginal weights: all flipped",
  `true:max` = "Max weights: all signal signs correct", `flip25:max` = "Max weights: 25% flipped",
  `flip50:max` = "Max weights: 50% flipped", `flipall:max` = "Max weights: all flipped", `noise:max` = "Max weights: random signs on nulls only",
  `half:sign` = "Marginal weights: half the signals signed, correct", `mix:sign` = "Marginal weights: mixed errors",
  `true_noise:max` = "Max weights: correct signals + random null signs",
  `noise:sign` = "Marginal weights: random signs on nulls only",
  `true_noise:sign` = "Marginal weights: correct signals + random null signs")
cat("# Study 3: wrong signs\n\n")
for (s in c("m6", "boston", "cps", "m1_snr1")) {
  x <- Q[Q$id == s, ]
  rows <- c(ROWS3, "half:sign", "mix:sign", "true_noise:max", "noise:sign", "true_noise:sign")
  tab <- do.call(rbind, lapply(intersect(rows, unique(x$fit)), function(f) {
    a <- x[x$fit == f & x$rule == "min", ]
    b <- x[x$fit == f & x$rule == "1se", ]
    data.frame(Fit = LAB3[[f]], `RPE, CV min` = mc(a$rpe), `RPE, 1-SE` = mc(b$rpe),
      `SSE, CV min / 1-SE` = paste(f2(a$sse, 2), f2(b$sse, 2), sep = " / "),
      `1-SE: correct / omitted / reversed` = paste(f2(b$true), f2(b$zero), f2(b$wrong), sep = " / "),
      `1-SE false pos.` = f2(b$fp), `In best band, CV min / 1-SE` = paste(sum(a$in_best), sum(b$in_best), sep = " / "),
      check.names = FALSE)
  }))
  bref <- table(x$best_ref[x$fit == "lasso" & x$rule == "min"])
  cat(sprintf("**%s** (%d replicates, %d signals; best band from %s)\n\n", s, length(unique(x$rep)), NSIG[[s]],
    paste(names(bref), bref, collapse = ", ")))
  md(tab)
}
cat("**Table 3.4. The deliberately mislabeled signals: correct sign / omitted / follows the wrong prior (mean counts per replicate)**\n\n")
md(do.call(rbind, lapply(c("m6", "boston", "cps"), function(s) {
  x <- Q[Q$id == s, ]
  do.call(rbind, lapply(c("flip25:sign", "flip25:max", "flip50:sign", "flip50:max", "flipall:sign", "flipall:max"), function(f) {
    nf <- if (grepl("flipall", f)) NSIG[[s]] else if (grepl("flip50", f)) NFLIP50[[s]] else NFLIP[[s]]
    fate <- function(r) {
      z <- x[x$fit == f & x$rule == r, ]
      sprintf("%.2f / %.2f / %.2f", mean(z$bad_true), nf - mean(z$bad_true) - mean(z$bad_follow), mean(z$bad_follow))
    }
    data.frame(Design = s, Prior = LAB3[[f]], `Mislabeled` = nf, `CV min` = fate("min"), `1-SE` = fate("1se"),
      check.names = FALSE)
  }))
})))
cat("**Paired RPE differences, wrong-prior fits against references (mean, paired MCSE)**\n\n")
pq <- function(s, a, ra, b, rb) {
  x <- Q[Q$id == s & Q$fit == a & Q$rule == ra, c("rep", "rpe")]
  y <- Q[Q$id == s & Q$fit == b & Q$rule == rb, c("rep", "rpe")]
  m <- merge(x, y, by = "rep")
  d <- m$rpe.x - m$rpe.y
  ## five decimals where four would print -0.0000 (0.0000)
  sprintf(if (abs(mean(d)) < 5e-5) "%+.5f (%.5f) %s" else "%+.4f (%.4f) %s", mean(d), sd(d) / sqrt(length(d)), cls(d))
}
md(do.call(rbind, lapply(c("m6", "boston", "cps", "m1_snr1"), function(s) {
  data.frame(Design = s,
    `flip25 marginal CV min - none CV min` = pq(s, "flip25:sign", "min", "none", "min"),
    `flip50 marginal CV min - none CV min` = pq(s, "flip50:sign", "min", "none", "min"),
    `flipall marginal CV min - none CV min` = pq(s, "flipall:sign", "min", "none", "min"),
    `flip25 marginal 1-SE - lasso 1-SE` = pq(s, "flip25:sign", "1se", "lasso", "1se"),
    `flip25 marginal 1-SE - adalasso_uni 1-SE` = pq(s, "flip25:sign", "1se", "adalasso_uni", "1se"),
    `flipall marginal 1-SE - lasso 1-SE` = pq(s, "flipall:sign", "1se", "lasso", "1se"),
    `random null signs marginal CV min - none CV min` = pq(s, "noise:sign", "min", "none", "min"),
    `random null signs marginal 1-SE - none 1-SE` = pq(s, "noise:sign", "1se", "none", "1se"),
    check.names = FALSE)
})))

## ======================================================================= Study 4
O <- rd("observed_rows.csv.gz")
raw <- read.csv("inst/sign_prior_data/results/raw.csv", stringsAsFactors = FALSE)
raw <- raw[!raw$failed, ]
pri <- read.csv("inst/sign_prior_data/sign_priors.csv", stringsAsFactors = FALSE)
NSIGNED <- tapply(pri$sign != 0, pri$dataset, sum)
suni <- raw[grepl("^suni2D_(zeta_tau|sign|sign_max)(@1se)?$", raw$model), ]
suni$method <- sub("@1se", "", suni$model)
suni$rule <- ifelse(grepl("@1se", suni$model), "1se", "min")
suni$loss <- suni$error
O <- O[is.na(O$error), ]
O$loss <- ifelse(O$family == "gaussian", O$mse, O$misclass)
O$sel <- paste(O$method, O$rule)
cols <- c("family", "id", "split", "method", "rule", "loss", "support", "signed_nonzero", "violations")
A <- rbind(suni[, cols], O[, cols])
A$sel <- paste(A$method, A$rule)
stopifnot(all(A$signed_nonzero <= NSIGNED[A$id]))
D <- aggregate(cbind(loss, support, signed_nonzero, violations) ~ family + id + sel, A, mean)
D <- merge(D, setNames(aggregate(violations ~ family + id + sel, A, function(v) all(v == 0)),
  c("family", "id", "sel", "zero_all")))
D$ret <- D$signed_nonzero / NSIGNED[D$id]
D <- merge(D, setNames(D[D$sel == "lasso min", c("id", "loss")], c("id", "loss_lasso")), by = "id")
D$ratio <- D$loss / D$loss_lasso
cmp4 <- function(cand, ref, k = 1) {
  vapply(unique(A$id), function(id) {
    a <- A[A$id == id & A$sel == cand, c("split", "loss")]
    b <- A[A$id == id & A$sel == ref, c("split", "loss")]
    m <- merge(a, b, by = "split")
    if (nrow(m) < 2L) NA_character_ else cls(m$loss.x - m$loss.y, k)
  }, "")
}
LAB4 <- c(lasso = "Lasso", adalasso_uni = "adalasso_uni", adalasso_lasso = "adalasso_lasso", uniLasso = "uniLasso",
  suni2D_zeta_tau = "suni2D, no prior", suni2D_sign = "suni2D, theory signs, marginal weights",
  suni2D_sign_max = "suni2D, theory signs, max weights")
SEL4 <- paste(rep(names(LAB4), each = 2), c("min", "1se"))
cat("# Study 4: observed outcomes\n\n")
cat("**Table 4.1. All 22 datasets, 100 splits each**\n\n")
md(do.call(rbind, lapply(SEL4, function(s) {
  z <- D[D$sel == s, ]
  k <- cmp4(s, "lasso min")
  data.frame(Fit = paste0(LAB4[[sub(" .*", "", s)]], ", ", RULE[[sub(".* ", "", s)]]),
    `Datasets with no violation on any split` = sum(z$zero_all),
    `Violations per split` = sprintf("%.3f", mean(z$violations)),
    `Signed predictors kept` = sprintf("%.0f%%", 100 * mean(z$ret)),
    `Error / lasso CV min, Gaussian (GM)` = sprintf("%.3f", gm(z$ratio[z$family == "gaussian"])),
    `Error / lasso CV min, binary (GM)` = sprintf("%.3f", gm(z$ratio[z$family == "binomial"])),
    `vs lasso CV min: L / W / H` = if (s == "lasso min") "" else lwh(k[!is.na(k)]), check.names = FALSE)
})))
cat("**Table 4.2. Like-for-like held-out comparisons (datasets lower / within / higher by one paired SE across splits)**\n\n")
md(do.call(rbind, lapply(c("min", "1se"), function(r) {
  do.call(rbind, lapply(BASELINES, function(b) {
    data.frame(Rule = RULE[[r]], Reference = LAB4[[b]],
      `theory, max weights` = lwh(na.omit(cmp4(paste("suni2D_sign_max", r), paste(b, r)))),
      `theory, marginal weights` = lwh(na.omit(cmp4(paste("suni2D_sign", r), paste(b, r)))),
      `no prior` = lwh(na.omit(cmp4(paste("suni2D_zeta_tau", r), paste(b, r)))), check.names = FALSE)
  }))
})))
cat("**suni2D 1-SE against each baseline at its CV minimum**\n\n")
md(do.call(rbind, lapply(BASELINES, function(b) data.frame(Reference = paste0(LAB4[[b]], ", CV min"),
  `theory, max weights, 1-SE` = lwh(na.omit(cmp4("suni2D_sign_max 1se", paste(b, "min")))),
  `theory, max weights, 1-SE, at 2 SE` = lwh(na.omit(cmp4("suni2D_sign_max 1se", paste(b, "min"), 2))),
  `theory, marginal weights, 1-SE` = lwh(na.omit(cmp4("suni2D_sign 1se", paste(b, "min")))),
  `no prior, 1-SE` = lwh(na.omit(cmp4("suni2D_zeta_tau 1se", paste(b, "min")))), check.names = FALSE))))
k <- cmp4("suni2D_sign_max 1se", "lasso min")
cat(sprintf("Datasets where theory max 1-SE is higher than lasso CV min: %s\n\n", paste(names(k)[k == "H"], collapse = ", ")))
cat("**Table 4.3. Theory signs with max weights at 1-SE against lasso at its CV minimum, per dataset**: mean held-out error difference as a percentage of lasso's error (paired SE over splits); for binary outcomes also the test deviance difference\n\n")
pct4 <- function(x, y) {
  d <- x - y
  sprintf("%+.3f%% (%.3f%%) %s", 100 * mean(d) / mean(y), 100 * sd(d) / sqrt(length(d)) / mean(y), cls(d))
}
T44 <- do.call(rbind, lapply(unique(A$id), function(id) {
  m <- merge(A[A$id == id & A$sel == "suni2D_sign_max 1se", c("split", "loss")],
    A[A$id == id & A$sel == "lasso min", c("split", "loss")], by = "split")
  fam <- A$family[A$id == id][1]
  dev <- ""
  if (fam == "binomial") {
    md2 <- merge(raw[raw$id == id & raw$model == "suni2D_sign_max@1se", c("split", "deviance")],
      O[O$id == id & O$sel == "lasso min", c("split", "deviance")], by = "split")
    dev <- pct4(md2$deviance.x, md2$deviance.y)
  }
  data.frame(Dataset = id, Error = if (fam == "gaussian") "MSE" else "misclassification", Splits = nrow(m),
    `Error difference, % of lasso (paired SE)` = pct4(m$loss.x, m$loss.y),
    `Deviance difference, % of lasso (paired SE)` = dev, check.names = FALSE)
}))
md(T44[order(T44$Error != "MSE", as.numeric(sub("%.*", "", T44[[4]]))), ])
vv <- reshape(D[grepl("1se$", D$sel), c("id", "sel", "violations")], idvar = "id", timevar = "sel", direction = "wide")
names(vv) <- sub("violations.", "", names(vv))
cat("**Mean violations per split at 1-SE, datasets with any violation**\n\n")
vv[, -1] <- round(vv[, -1], 2)
md(vv[rowSums(vv[, -1] > 0) > 0, ])
cat("**Table 4.4. Cigar: neighboring-state price (prior +) over 100 splits**\n\n")
co <- readRDS(file.path(dir, "observed_coef.rds"))
cig <- Filter(function(z) z$key$id == "Cigar", co)
sg <- t(vapply(cig, function(z) sign(vapply(z$coef, function(b) b[match("log_real_pimin", names(z$kept))], 0)),
  numeric(length(cig[[1]]$coef))))
CIGS <- rd("cigar_suni_pimin.csv")
ccig <- do.call(rbind, lapply(SEL4, function(s) {
  if (grepl("^suni2D", s)) {
    m <- if (grepl("1se", s)) paste0(sub(" .*", "", s), "@1se") else sub(" .*", "", s)
    z <- raw[raw$id == "Cigar" & raw$model == m, ]
    v <- CIGS$coef[CIGS$method == sub(" .*", "", s) & CIGS$rule == sub(".* ", "", s)]
    stopifnot(length(v) == 100L)
    pos <- sprintf("%d / %d / %d", sum(v > 0), sum(v == 0), sum(v < 0))
  } else {
    z <- O[O$id == "Cigar" & O$sel == s, ]
    z$error <- z$mse
    v <- sg[, s]
    pos <- sprintf("%d / %d / %d", sum(v > 0), sum(v == 0), sum(v < 0))
  }
  data.frame(Fit = paste0(LAB4[[sub(" .*", "", s)]], ", ", RULE[[sub(".* ", "", s)]]),
    `Held-out MSE` = sprintf("%.5f", mean(z$error)), `Neighboring price + / 0 / -` = pos,
    `Signed predictors kept (of 3)` = f2(z$signed_nonzero), Violations = f2(z$violations), check.names = FALSE)
}))
md(ccig)
cig4 <- function(cand, ref) {
  m <- merge(A[A$id == "Cigar" & A$sel == cand, c("split", "loss")],
    A[A$id == "Cigar" & A$sel == ref, c("split", "loss")], by = "split")
  pct4(m$loss.x, m$loss.y)
}
cat(sprintf("Cigar held-out MSE, paired over the 100 splits (%% of the reference): theory max 1-SE vs lasso CV min %s; vs lasso 1-SE %s. Against theory max 1-SE: uniLasso CV min %s, uniLasso 1-SE %s, suni2D no prior 1-SE %s\n\n",
  cig4("suni2D_sign_max 1se", "lasso min"), cig4("suni2D_sign_max 1se", "lasso 1se"),
  cig4("uniLasso min", "suni2D_sign_max 1se"), cig4("uniLasso 1se", "suni2D_sign_max 1se"),
  cig4("suni2D_zeta_tau 1se", "suni2D_sign_max 1se")))

## ======================================================================= Data-derived priors
## Formal run of inst/simulation/data_prior_weights with the package defaults:
## beta = "lasso", "relaxed" and "enet" (prior.anchor "none", first stage on the
## scale of suni2D's standardize = FALSE) and beta = "ridge" (standardized first
## stage, anchor "max"); in Studies 2 and 4 also the theory signs with lasso
## magnitudes (beta = "lasso", prior.control$sign = theory signs). Each fit uses
## the data, folds and grid of an archived replicate, so it pairs with the
## baselines and archived suni2D fits above. `uni` (suni2D without a prior) was
## rerun with them as a reproduction check. The defaults were chosen on
## replicates 101-130 (Study 1) and 1-30 (realistic designs of Study 2, splits of
## Study 4); "untouched" tables repeat the key comparisons without them.
PD <- "inst/simulation/data_prior_weights/results"
pfile <- function(study) file.path(PD, paste0(study, "_formal_rows.csv.gz"))
rdp <- function(study) read.csv(gzfile(pfile(study)), stringsAsFactors = FALSE)
LABD <- c(suni2D_lasso = "suni2D, lasso prior", suni2D_relaxed = "suni2D, relaxed-lasso prior",
  suni2D_enet = "suni2D, elastic-net prior", suni2D_ridge = "suni2D, ridge prior",
  suni2D_theory_lasso = "suni2D, theory signs with lasso magnitudes")
DPV <- names(LABD)[1:4]
SELD <- paste(rep(DPV, each = 2), c("min", "1se"))
labd <- function(s) paste0(LABD[[sub(" .*", "", s)]], ", ", RULE[[sub(".* ", "", s)]])
## per-design paired comparison of selection `cand` with `ref` on column `col`
## (X: one row per id, rep and selection `sel`)
pdx <- function(X, cand, ref, col, ids = unique(X$id)) {
  a <- X[X$sel == cand & X$id %in% ids, c("id", "rep", col)]
  b <- X[X$sel == ref & X$id %in% ids, c("id", "rep", col)]
  m <- merge(a, b, by = c("id", "rep"))
  m <- m[is.finite(m[[3]]) & is.finite(m[[4]]), ]
  m <- m[m$id %in% names(which(table(m$id) >= 2L)), ]
  do.call(rbind, lapply(split(m, m$id), function(z) {
    d <- z[[3]] - z[[4]]
    data.frame(id = z$id[1], cls = cls(d), cls2 = cls(d, 2), ratio = mean(z[[3]]) / mean(z[[4]]),
      diff = mean(d), se = sd(d) / sqrt(length(d)))
  }))
}
cd <- function(p) if (is.null(p) || !nrow(p)) "" else sprintf("%s (%.3f)", lwh(p$cls), gm(p$ratio))
## best-band cutoff per replicate: CV min + SE of the honest baseline with the
## lowest CV minimum (as panel_lib.R's membership())
bandcut <- function(cu, key = c("id", "rep")) {
  cu <- cu[cu$baseline %in% HONEST, ]
  cu <- cu[order(cu$id, cu[[key[2]]], cu$min), ]
  cu <- cu[!duplicated(cu[, key]), ]
  setNames(data.frame(cu$id, cu[[key[2]]], cu$min + cu$se), c(key, "cut"))
}
## fits that stopped with an error, per study
dp_fail <- list()
dp_note_fail <- function(F, study) {
  bad <- F[F$rule == "min" & !is.na(F$error) & nzchar(F$error), ]
  if (nrow(bad)) dp_fail[[study]] <<- data.frame(Study = study, Fit = bad$method,
    Case = paste(bad$id, bad$rep, sep = ":"), Error = substr(bad$error, 1, 80))
  F[is.na(F$error) | !nzchar(F$error), ]
}
dp_rep <- list()  # reproduction checks of `uni`
dp_sec <- list()  # median seconds per fit
dp_mv <- list()   # share of replicates where cv.1se moves zeta
zmove <- function(F, study) {
  mv <- merge(F[F$rule == "min", c("id", "rep", "method", "zeta_idx", "tau_col")],
    F[F$rule == "1se", c("id", "rep", "method", "zeta_idx", "tau_col")],
    by = c("id", "rep", "method"), suffixes = c("_min", "_1se"))
  z <- tapply(mv$zeta_idx_min != mv$zeta_idx_1se, mv$method, mean)
  t <- tapply(mv$tau_col_min != mv$tau_col_1se, mv$method, mean)
  data.frame(Study = study, method = names(z), zeta = as.numeric(z), tau = as.numeric(t[names(z)]))
}
secs <- function(F, study) {
  s <- F[F$rule == "min" & is.finite(F$seconds), ]
  m <- tapply(s$seconds, s$method, median)
  data.frame(Study = study, method = names(m), seconds = as.numeric(m))
}
cat("# Data-derived priors\n\n")
cat("Package defaults: lasso, relaxed-lasso and elastic-net priors with prior.anchor = \"none\"; ridge prior with a standardized first stage and prior.anchor = \"max\". The first stage is tuned by CV on the replicate's folds and refitted in every training fold.\n\n")

## ---------------------------------------------------------------- Study 1
if (file.exists(pfile("designed"))) {
  F1 <- dp_note_fail(rdp("designed"), "Study 1")
  F1$correct <- F1$pos_ok + F1$neg_ok
  F1$omit <- F1$pos_0 + F1$neg_0
  F1$rev <- F1$pos_rev + F1$neg_rev
  F1$fp <- F1$null_pos + F1$null_neg
  F1$sel <- paste(F1$method, F1$rule)
  F1 <- merge(F1, bandcut(rd("rashomon_cuts.csv.gz")[rd("rashomon_cuts.csv.gz")$kind == "main", ]),
    by = c("id", "rep"), all.x = TRUE)
  F1$in_best <- as.integer(F1$cvm <= F1$cut)
  chk <- merge(F1[F1$method == "uni", c("id", "rep", "rule", "rpe")],
    R[R$kind == "main" & R$method == "suni2D_plain", c("id", "rep", "rule", "rpe")], by = c("id", "rep", "rule"))
  dp_rep[["1"]] <- data.frame(Study = "1", Compared = sprintf("RPE, %d selections", nrow(chk)),
    `Largest absolute difference` = sprintf("%.1g", max(abs(chk$rpe.x - chk$rpe.y))), check.names = FALSE)
  dp_sec[["1"]] <- secs(F1, "Study 1")
  dp_mv[["1"]] <- zmove(F1, "Study 1")
  cols1 <- c("id", "rep", "sel", "rpe", "sse", "correct", "omit", "rev", "fp", "neg_ok", "in_best")
  X1 <- rbind(R[R$kind == "main" & R$id %in% DES1$id, cols1], F1[F1$method != "uni", cols1])
  X1 <- rbind(X1, do.call(rbind, lapply(DES1$id, function(id) {
    z <- X1[X1$id == id & X1$sel == best1(id), ]
    z$sel <- rep("best min", nrow(z))
    z
  })))
  nrep1 <- range(table(unique(F1[, c("id", "rep")])$id))
  cat(sprintf("## Study 1: designed sign conflicts (%d settings, %s replicates each)\n\n", length(unique(F1$id)),
    paste(unique(nrep1), collapse = "-")))
  t1 <- function(X) do.call(rbind, lapply(SELD, function(s) {
    r <- sub(".* ", "", s)
    p <- pdx(X, s, "lasso min", "rpe")
    data.frame(Fit = labd(s), `vs suni2D no prior, same rule` = cd(pdx(X, s, paste("suni2D_plain", r), "rpe")),
      `vs lasso CV min` = cd(p), `same, at 2 SE` = lwh(p$cls2),
      `vs adalasso_uni CV min` = cd(pdx(X, s, "adalasso_uni min", "rpe")),
      `vs adalasso_lasso CV min` = cd(pdx(X, s, "adalasso_lasso min", "rpe")),
      `vs best baseline CV min (post hoc)` = cd(pdx(X, s, "best min", "rpe")),
      `vs true signs 1-SE (oracle)` = cd(pdx(X, s, "suni2D_prior 1se", "rpe")), check.names = FALSE)
  }))
  cat("**Table D1. Study 1: each data prior against reference fits** (settings lower / within / higher by one paired SE; GM ratio of mean RPE in brackets)\n\n")
  md(t1(X1))
  cat("**Table D1u. Same, replicates 131-300 only** (replicates 101-130 were used to choose the defaults)\n\n")
  md(t1(X1[X1$rep >= 131, ]))
  SEL1b <- c("lasso min", "adalasso_uni min", "adalasso_lasso min", "suni2D_plain min", "suni2D_plain 1se",
    "suni2D_prior 1se", SELD)
  nsig1 <- mean(vapply(DES1$id, function(id) {
    z <- X1[X1$id == id, ][1, ]
    z$correct + z$omit + z$rev
  }, 0))
  cat(sprintf("**Table D2. Study 1: RPE, coefficient error and signal fates** (per-replicate means averaged over the 17 settings, %.1f signals on average; SSE comparison as in Table D1)\n\n", nsig1))
  md(do.call(rbind, lapply(SEL1b, function(s) {
    a <- aggregate(cbind(rpe, sse, correct, omit, rev, fp, neg_ok, in_best) ~ id, X1[X1$sel == s, ], mean)
    data.frame(Fit = if (s %in% SELD) labd(s) else lab1(s), RPE = f2(a$rpe, 3),
      `SSE vs lasso CV min` = if (s == "lasso min") "" else cd(pdx(X1, s, "lasso min", "sse")),
      `Correct / omitted / reversed` = paste(f2(a$correct), f2(a$omit), f2(a$rev), sep = " / "),
      `False pos.` = f2(a$fp), `Conflict effects correct (of 2)` = f2(a$neg_ok),
      `In best band` = sprintf("%.1f%%", 100 * mean(a$in_best)), check.names = FALSE)
  })))
  cat("**Table D2a. Study 1, every setting: mean RPE at the CV minimum** (class of the lasso prior against lasso CV min and against suni2D without a prior, by one paired SE)\n\n")
  KD1 <- c("lasso min", "adalasso_uni min", "adalasso_lasso min", "suni2D_plain min", "suni2D_prior 1se",
    paste(DPV, "min"))
  md(do.call(rbind, lapply(DES1$id, function(id) {
    v <- vapply(KD1, function(s) sprintf("%.3f", mean(X1$rpe[X1$id == id & X1$sel == s])), "")
    data.frame(Setting = id, t(v),
      `Lasso prior vs lasso CV min` = pdx(X1, "suni2D_lasso min", "lasso min", "rpe", id)$cls,
      `Lasso prior vs no prior` = pdx(X1, "suni2D_lasso min", "suni2D_plain min", "rpe", id)$cls, check.names = FALSE)
  })) |> setNames(c("Setting", vapply(KD1, function(s) if (s %in% SELD) labd(s) else lab1(s), ""),
    "Lasso prior vs lasso CV min", "Lasso prior vs no prior")))
  ## signs of the full-data first-stage priors
  pf1 <- file.path(PD, "designed_formal_priors.rds")
  if (file.exists(pf1)) {
    pr <- readRDS(pf1)
    dg <- do.call(rbind, lapply(pr, function(z) {
      b <- z$beta
      do.call(rbind, lapply(intersect(DPV, names(z$priors)), function(v) {
        pc <- z$priors[[v]]
        sig <- b != 0
        neg <- b < 0
        data.frame(id = z$id, method = v, sig_right = sum(sig & sign(pc) == sign(b)),
          sig_zero = sum(sig & pc == 0), sig_wrong = sum(sig & sign(pc) == -sign(b)),
          conf_right = sum(neg & pc < 0), conf_zero = sum(neg & pc == 0), conf_wrong = sum(neg & pc > 0),
          null_nonzero = sum(!sig & pc != 0))
      }))
    }))
    a <- aggregate(dg[, -(1:2)], list(id = dg$id, method = dg$method), mean)
    a <- aggregate(a[, -(1:2)], list(method = a$method), mean)
    a <- a[match(intersect(DPV, a$method), a$method), ]
    cat("**Table D3. Study 1: signs of the full-data first-stage coefficients** (per replicate, averaged over settings). A zero first-stage coefficient falls back to the univariate slope, whose sign is wrong for a conflict effect.\n\n")
    md(data.frame(`First stage` = sub("suni2D, ", "", LABD[a$method]),
      `Signals: right / zero / wrong sign` = sprintf("%.2f / %.2f / %.2f", a$sig_right, a$sig_zero, a$sig_wrong),
      `Conflict effects (of 2): right / zero / wrong` = sprintf("%.2f / %.2f / %.2f", a$conf_right, a$conf_zero, a$conf_wrong),
      `Nulls with a nonzero coefficient` = sprintf("%.2f", a$null_nonzero), check.names = FALSE))
  }
}

## ---------------------------------------------------------------- Study 2
if (file.exists(pfile("semisynth"))) {
  F2 <- dp_note_fail(rdp("semisynth"), "Study 2")
  F2 <- merge(F2, dsn[, c("id", "dataset", "family", "truth", "level", "signals", "signed", "prior_wrong")], by = "id")
  F2$sel <- paste(F2$method, F2$rule)
  F2 <- merge(F2, bandcut(rd("semisynth22_cuts.csv.gz")), by = c("id", "rep"), all.x = TRUE)
  F2$in_best <- as.integer(F2$cvm <= F2$cut)
  chk <- merge(F2[F2$method == "uni", c("id", "rep", "rule", "err")],
    S[S$method == "suni2D_zeta_tau", c("id", "rep", "rule", "err")], by = c("id", "rep", "rule"))
  dp_rep[["2"]] <- data.frame(Study = "2", Compared = sprintf("test errors, %d selections", nrow(chk)),
    `Largest absolute difference` = sprintf("%.1g", max(abs(chk$err.x - chk$err.y))), check.names = FALSE)
  dp_sec[["2"]] <- secs(F2, "Study 2")
  cols2 <- c("id", "rep", "sel", "family", "level", "err", "sse_std", "correct", "zero_sig", "wrong", "fp", "viol",
    "mis_true", "mis_follow", "in_best")
  X2 <- rbind(S[, cols2], F2[F2$method != "uni", cols2])
  X2 <- rbind(X2, do.call(rbind, lapply(names(BEST2), function(id) {
    z <- X2[X2$id == id & X2$sel == BEST2[[id]], ]
    z$sel <- rep("best min", nrow(z))
    z
  })))
  SEL2D <- c(SELD, "suni2D_theory_lasso min", "suni2D_theory_lasso 1se")
  t2 <- function(X, lv) do.call(rbind, lapply(c("gaussian", "binomial"), function(fam) {
    ids <- unique(X$id[X$family == fam & X$level == lv])
    do.call(rbind, lapply(SEL2D, function(s) {
      r <- sub(".* ", "", s)
      p <- pdx(X, s, "lasso min", "err", ids)
      data.frame(Outcome = sprintf("%s (%d designs)", if (fam == "gaussian") "Gaussian" else "Binary", length(ids)),
        Fit = labd(s), `vs suni2D no prior, same rule` = cd(pdx(X, s, paste("suni2D_zeta_tau", r), "err", ids)),
        `vs lasso CV min` = cd(p), `same, at 2 SE` = lwh(p$cls2),
        `vs best baseline CV min (post hoc)` = cd(pdx(X, s, "best min", "err", ids)),
        `vs theory signs, max weights, 1-SE` = cd(pdx(X, s, "suni2D_sign_max 1se", "err", ids)), check.names = FALSE)
    }))
  }))
  for (lv in c("real", "strong")) {
    nr <- range(table(unique(F2[F2$level == lv, c("id", "rep")])$id))
    cat(sprintf("## Study 2: actual predictor rows, %s noise (%s replicates per design)\n\n",
      if (lv == "real") "realistic" else "strong", paste(unique(nr), collapse = "-")))
    cat(sprintf("**Table D4%s. Study 2, %s noise: each data prior against reference fits** (designs lower / within / higher; GM error ratio)\n\n",
      if (lv == "real") "" else "s", if (lv == "real") "realistic" else "strong"))
    md(t2(X2, lv))
    if (lv == "real") {
      cat("**Table D4u. Same, replicates 31-100 only** (replicates 1-30 of the realistic designs were used to choose the defaults)\n\n")
      md(t2(X2[X2$rep >= 31, ], lv))
    }
    cat(sprintf("**Table D5%s. Study 2, %s noise: signal fates and coefficient error** (per-replicate means averaged over designs; std. SSE as the GM over designs of its ratio to lasso CV min)\n\n",
      if (lv == "real") "" else "s", if (lv == "real") "realistic" else "strong"))
    SEL25D <- c("lasso min", "adalasso_lasso min", "suni2D_zeta_tau min", "suni2D_zeta_tau 1se", "suni2D_sign_max min",
      "suni2D_sign_max 1se", SEL2D)
    md(do.call(rbind, lapply(c("gaussian", "binomial"), function(fam) {
      ids <- unique(X2$id[X2$family == fam & X2$level == lv])
      a <- aggregate(cbind(correct, zero_sig, wrong, fp, viol, sse_std, in_best) ~ id + sel,
        X2[X2$id %in% ids & X2$sel %in% SEL25D, ], mean)
      a <- merge(a, setNames(a[a$sel == "lasso min", c("id", "sse_std")], c("id", "sse_lasso")), by = "id")
      do.call(rbind, lapply(SEL25D, function(s) {
        b <- a[a$sel == s, ]
        data.frame(Outcome = sprintf("%s (%d designs)", if (fam == "gaussian") "Gaussian" else "Binary", length(ids)),
          Fit = if (s %in% SEL2D) labd(s) else lab2(s), Correct = f2(b$correct), Omitted = f2(b$zero_sig),
          Reversed = f2(b$wrong), `False pos.` = f2(b$fp), `Theory-sign violations` = sprintf("%.3f", mean(b$viol)),
          `Std. SSE / lasso CV min (GM)` = sprintf("%.2f", gm(b$sse_std / b$sse_lasso)),
          `In best band` = sprintf("%.1f%%", 100 * mean(b$in_best)), check.names = FALSE)
      }))
    })))
    for (fam in c("gaussian", "binomial")) {
      ids <- unique(X2$id[X2$family == fam & X2$level == lv])
      dm <- aggregate(err ~ id + sel, X2[X2$id %in% ids & X2$sel != "best min" & !grepl("suni2D_true", X2$sel), ], mean)
      best <- do.call(rbind, lapply(split(dm, dm$id), function(z) z[which.min(z$err), ]))
      grp <- ifelse(grepl("^suni2D_(sign|theory)", best$sel), "suni2D with theory signs",
        ifelse(best$sel %in% SELD, "suni2D with a data prior",
          ifelse(grepl("^suni2D_zeta", best$sel), "suni2D without a prior", "a baseline")))
      cat(sprintf("Lowest mean error among all practical fits (baselines, suni2D without a prior, with theory signs, with data priors), %s %s noise (%d designs): %s; by fit: %s\n\n",
        fam, lv, length(ids), paste(names(table(grp)), table(grp), sep = " ", collapse = ", "),
        paste(names(table(best$sel)), table(best$sel), sep = " ", collapse = ", ")))
    }
  }
  ## mislabeled signals of the fitted truth: theory signs with lasso magnitudes
  mis_tot2 <- function(s) {
    r <- vapply(mis_ids, function(id) {
      z <- X2[X2$id == id & X2$sel == s, ]
      c(mean(z$mis_true), mean(z$mis_follow))
    }, numeric(2))
    k <- sum(dsn$prior_wrong[match(mis_ids, dsn$id)])
    sprintf("%.2f / %.2f / %.2f", sum(r[1, ]), k - sum(r[1, ]) - sum(r[2, ]), sum(r[2, ]))
  }
  cat(sprintf("Mislabeled signals of the fitted truth (%d, realistic noise), true sign / omitted / follows the wrong prior per replicate: theory signs with lasso magnitudes CV min %s, 1-SE %s; lasso prior CV min %s, 1-SE %s; theory max weights 1-SE %s\n\n",
    sum(dsn$prior_wrong[match(mis_ids, dsn$id)]), mis_tot2("suni2D_theory_lasso min"), mis_tot2("suni2D_theory_lasso 1se"),
    mis_tot2("suni2D_lasso min"), mis_tot2("suni2D_lasso 1se"), mis_tot2("suni2D_sign_max 1se")))
}

## ---------------------------------------------------------------- Study 3
if (file.exists(pfile("robust"))) {
  F3 <- dp_note_fail(rdp("robust"), "Study 3")
  F3$sel <- paste(F3$method, F3$rule)
  F3 <- merge(F3, bandcut(rd("robust_cuts.csv.gz")), by = c("id", "rep"), all.x = TRUE)
  F3$in_best <- as.integer(F3$cvm <= F3$cut)
  Q$sel <- paste(Q$fit, Q$rule)
  chk <- merge(F3[F3$method == "uni", c("id", "rep", "rule", "rpe")],
    Q[Q$fit == "none", c("id", "rep", "rule", "rpe")], by = c("id", "rep", "rule"))
  dp_rep[["3"]] <- data.frame(Study = "3", Compared = sprintf("RPE, %d selections", nrow(chk)),
    `Largest absolute difference` = sprintf("%.1g", max(abs(chk$rpe.x - chk$rpe.y))), check.names = FALSE)
  dp_sec[["3"]] <- secs(F3, "Study 3")
  dp_mv[["3"]] <- zmove(F3, "Study 3")
  cols3 <- c("id", "rep", "sel", "rpe", "sse", "true", "zero", "wrong", "fp", "in_best")
  X3 <- rbind(Q[Q$fit %in% c(BASELINES, "none", "true:max"), cols3], F3[F3$method != "uni", cols3])
  DES3 <- c("m6", "boston", "cps", "m1_snr1")
  LAB3D <- c(LAB3[c(BASELINES, "none")], LABD[DPV], `true:max` = "suni2D, max weights, all signal signs correct (oracle)")
  cat("## Study 3 designs (no user-supplied signs)\n\n")
  cat("**Table D6. Study 3 designs: RPE at the CV minimum / at the 1-SE choice, and false positives at the CV minimum** (means over 200 replicates)\n\n")
  md(do.call(rbind, lapply(c(BASELINES, "none", DPV, "true:max"), function(f) {
    v <- vapply(DES3, function(s) {
      a <- X3[X3$id == s & X3$sel == paste(f, "min"), ]
      b <- X3[X3$id == s & X3$sel == paste(f, "1se"), ]
      sprintf("%.3f / %.3f; %.1f", mean(a$rpe), mean(b$rpe), mean(a$fp))
    }, "")
    data.frame(Fit = LAB3D[[f]], t(v), check.names = FALSE)
  })))
  pd3 <- function(s, cand, ref) {
    p <- pdx(X3, cand, ref, "rpe", s)
    if (is.null(p)) return("")
    sprintf(if (abs(p$diff) < 5e-5) "%+.5f (%.5f) %s" else "%+.4f (%.4f) %s", p$diff, p$se, p$cls)
  }
  cat("**Table D7. Study 3 designs: paired RPE differences of the data priors** (mean, paired MCSE, class)\n\n")
  CMP3 <- list(c("min", "none min", "CV min - suni2D no prior, CV min"),
    c("min", "adalasso_lasso min", "CV min - adalasso_lasso, CV min"),
    c("min", "lasso min", "CV min - lasso, CV min"),
    c("1se", "none 1se", "1-SE - suni2D no prior, 1-SE"))
  md(do.call(rbind, lapply(DPV, function(v) do.call(rbind, lapply(CMP3, function(cc) data.frame(
    Fit = sub("suni2D, ", "", LABD[[v]]), Comparison = cc[3],
    t(vapply(DES3, function(s) pd3(s, paste(v, cc[1]), cc[2]), "")), check.names = FALSE))))))
  fsc <- file.path(PD, "prior_scale_check.csv")
  if (file.exists(fsc)) {
    sc <- read.csv(fsc, stringsAsFactors = FALSE)
    sc$grp <- ifelse(sc$study == "Study 1", sub("_.*", "", sc$id), sc$id)
    cat("**Table D7a. Weights under prior.anchor = \"none\": Study 1 families and Study 3 designs** (full-data first stage of every replicate). Selected: weight |b_j| sd(x_j) / sd(y). Dropped: the univariate fallback, weight |cor(x_j, y)| with the sign of cor(x_j, y); a larger weight means a smaller penalty. \"Above the median\": dropped predictors whose weight exceeds the median weight of the selected ones (share: mean over replicates). Correct-sign / wrong-sign: signals whose marginal sign is / is not the true sign. Per-replicate means unless stated. From `data_prior_weights/prior_scale_check.R`.\n\n")
    GRP <- c("mixS", "mixN", "mixD", DES3)
    md(do.call(rbind, lapply(GRP, function(s) do.call(rbind, lapply(DPV[1:3], function(v) {
      z <- sc[sc$grp == s & sc$method == v, ]
      nsig <- z$signals_selected + z$dropped_ok + z$dropped_wrong
      data.frame(Study = z$study[1], Design = s, `First stage` = sub("suni2D, ", "", LABD[[v]]),
        `p, signals` = if (length(unique(z$p)) == 1L) sprintf("%d, %d", z$p[1], nsig[1]) else
          sprintf("%d-%d, %d", min(z$p), max(z$p), nsig[1]),
        `Selected (signals among them)` = sprintf("%.1f (%.1f)", mean(z$selected), mean(z$signals_selected)),
        `Median weight, selected` = sprintf("%.3f", median(z$median_selected, na.rm = TRUE)),
        `Median weight, dropped` = sprintf("%.3f", median(z$median_dropped, na.rm = TRUE)),
        `Dropped signals, correct / wrong sign` = sprintf("%.2f / %.2f", mean(z$dropped_ok), mean(z$dropped_wrong)),
        `Above the median, share` = sprintf("%.0f%%", 100 * mean(z$dropped_above / z$dropped, na.rm = TRUE)),
        `Above the median: correct-sign signals / wrong-sign signals / nulls` =
          sprintf("%.2f / %.2f / %.1f", mean(z$above_ok), mean(z$above_wrong), mean(z$above_null)),
        check.names = FALSE)
    })))))
  }
}

## ---------------------------------------------------------------- Study 4
if (file.exists(pfile("observed"))) {
  F4 <- dp_note_fail(rdp("observed"), "Study 4")
  famid <- unique(O[, c("id", "family")])
  F4 <- merge(F4, famid, by = "id")
  F4$split <- F4$rep
  F4$loss <- ifelse(F4$family == "gaussian", F4$mse, F4$misclass)
  F4$sel <- paste(F4$method, F4$rule)
  chk <- merge(F4[F4$method == "uni", c("id", "split", "rule", "loss")],
    suni[suni$method == "suni2D_zeta_tau", c("id", "split", "rule", "loss")], by = c("id", "split", "rule"))
  dp_rep[["4"]] <- data.frame(Study = "4", Compared = sprintf("test losses, %d selections", nrow(chk)),
    `Largest absolute difference` = sprintf("%.1g (relative)", max(abs(chk$loss.x / chk$loss.y - 1))), check.names = FALSE)
  dp_sec[["4"]] <- secs(F4, "Study 4")
  A4 <- rbind(A[, cols], F4[F4$method != "uni", cols])
  A4$sel <- paste(A4$method, A4$rule)
  A4$rep <- A4$split
  D4 <- aggregate(cbind(loss, support, signed_nonzero, violations) ~ family + id + sel, A4, mean)
  D4 <- merge(D4, setNames(aggregate(violations ~ family + id + sel, A4, function(v) all(v == 0)),
    c("family", "id", "sel", "zero_all")))
  D4$ret <- D4$signed_nonzero / NSIGNED[D4$id]
  D4 <- merge(D4, setNames(D4[D4$sel == "lasso min", c("id", "loss")], c("id", "loss_lasso")), by = "id")
  D4$ratio <- D4$loss / D4$loss_lasso
  SEL4D <- c("lasso min", "suni2D_zeta_tau min", "suni2D_zeta_tau 1se", "suni2D_sign_max 1se", SELD,
    "suni2D_theory_lasso min", "suni2D_theory_lasso 1se")
  t4 <- function(X, Dd) do.call(rbind, lapply(SEL4D, function(s) {
    z <- Dd[Dd$sel == s, ]
    r <- sub(".* ", "", s)
    nd <- s %in% c(SELD, "suni2D_theory_lasso min", "suni2D_theory_lasso 1se")
    data.frame(Fit = if (nd) labd(s) else paste0(LAB4[[sub(" .*", "", s)]], ", ", RULE[[r]]),
      `Datasets with no violation on any split` = sum(z$zero_all),
      `Violations per split` = sprintf("%.3f", mean(z$violations)),
      `Signed predictors kept` = sprintf("%.0f%%", 100 * mean(z$ret)),
      `Error / lasso CV min, Gaussian (GM)` = sprintf("%.3f", gm(z$ratio[z$family == "gaussian"])),
      `Error / lasso CV min, binary (GM)` = sprintf("%.3f", gm(z$ratio[z$family == "binomial"])),
      `vs lasso CV min` = if (s == "lasso min") "" else lwh(pdx(X, s, "lasso min", "loss")$cls),
      `vs suni2D no prior, same rule` = if (nd) lwh(pdx(X, s, paste("suni2D_zeta_tau", r), "loss")$cls) else "",
      `vs theory max weights 1-SE` = if (nd) lwh(pdx(X, s, "suni2D_sign_max 1se", "loss")$cls) else "",
      check.names = FALSE)
  }))
  cat(sprintf("## Study 4: observed outcomes (%d datasets, %s splits each)\n\n", length(unique(F4$id)),
    paste(unique(range(table(unique(F4[, c("id", "rep")])$id))), collapse = "-")))
  cat("**Table D8. Study 4: the data priors on observed outcomes** (Gaussian: test MSE; binary: misclassification; comparisons in datasets lower / within / higher by one paired SE across splits)\n\n")
  md(t4(A4, D4))
  cat("**Table D8u. Same comparisons, splits 31-100 only** (splits 1-30 were used to choose the defaults)\n\n")
  A4u <- A4[A4$split >= 31, ]
  md(do.call(rbind, lapply(SEL4D[-1], function(s) {
    r <- sub(".* ", "", s)
    nd <- s %in% c(SELD, "suni2D_theory_lasso min", "suni2D_theory_lasso 1se")
    data.frame(Fit = if (nd) labd(s) else paste0(LAB4[[sub(" .*", "", s)]], ", ", RULE[[r]]),
      `vs lasso CV min` = cd(pdx(A4u, s, "lasso min", "loss")),
      `vs suni2D no prior, same rule` = if (nd) cd(pdx(A4u, s, paste("suni2D_zeta_tau", r), "loss")) else "",
      `vs theory max weights 1-SE` = if (nd) cd(pdx(A4u, s, "suni2D_sign_max 1se", "loss")) else "",
      check.names = FALSE)
  })))
}

## ---------------------------------------------------------------- across studies
if (all(c("X1", "X2", "X3", "A4") %in% ls())) {
  g2 <- unique(X2$id[X2$family == "gaussian" & X2$level == "real"])
  b2 <- unique(X2$id[X2$family == "binomial" & X2$level == "real"])
  across <- function(ref1, ref2, ref3, ref4) do.call(rbind, lapply(c(SELD, "suni2D_theory_lasso min", "suni2D_theory_lasso 1se"), function(s) {
    th <- grepl("theory", s)
    data.frame(Fit = labd(s),
      `Study 1 (17 settings)` = if (th || is.null(ref1)) "" else cd(pdx(X1, s, ref1(s), "rpe")),
      `Study 2, Gaussian (51)` = cd(pdx(X2, s, ref2(s), "err", g2)),
      `Study 2, binary (15)` = cd(pdx(X2, s, ref2(s), "err", b2)),
      `Study 3 (4 designs)` = if (th || is.null(ref3)) "" else cd(pdx(X3, s, ref3(s), "rpe")),
      `Study 4 (22 datasets)` = cd(pdx(A4, s, ref4(s), "loss")), check.names = FALSE)
  }))
  same <- function(base) function(s) paste(base, sub(".* ", "", s))
  cat("## Across studies\n\n")
  cat("**Table D0a. Each data prior against suni2D without a prior at the same rule** (designs, settings or datasets lower / within / higher by one paired SE; GM error ratio). Study 2 at realistic noise.\n\n")
  md(across(same("suni2D_plain"), same("suni2D_zeta_tau"), same("none"), same("suni2D_zeta_tau")))
  cat("**Table D0b. Each data prior against the lasso's CV minimum**\n\n")
  lmin <- function(s) "lasso min"
  md(across(lmin, lmin, lmin, lmin))
  cat("**Table D0c. Each data prior against the sign-prior fit of each study at its 1-SE choice** (Study 1: true signs; Studies 2 and 4: theory signs, max weights; Study 3: max weights, all signal signs correct)\n\n")
  md(across(function(s) "suni2D_prior 1se", function(s) "suni2D_sign_max 1se", function(s) "true:max 1se",
    function(s) "suni2D_sign_max 1se"))
}

## ---------------------------------------------------------------- checks, cost
if (length(dp_rep)) {
  cat("**Reproduction: suni2D without a prior, rerun with the data priors, against the archived fit**\n\n")
  md(do.call(rbind, dp_rep))
  cat("**Fits that stopped with an error**\n\n")
  if (length(dp_fail)) md(do.call(rbind, dp_fail)) else cat("None.\n\n")
  wfiles <- list.files(PD, pattern = "_formal_warnings[.]csv$", full.names = TRUE)
  if (length(wfiles)) {
    W <- do.call(rbind, lapply(wfiles, function(f) {
      w <- read.csv(f, stringsAsFactors = FALSE)
      if (!nrow(w)) return(NULL)
      w$study <- sub("_formal_warnings[.]csv$", "", basename(f))
      w
    }))
    if (!is.null(W) && nrow(W)) {
      W$type <- ifelse(grepl("raised", W$warning), "weight floor",
        ifelse(grepl("largest lambda|no predictor|kept no", W$warning), "first stage found no signal",
          ifelse(grepl("pass limit", W$warning), "second stage: pass limit reached, later grid cells dropped",
            ifelse(grepl("converge", W$warning), "univariate logistic fit did not converge", "other"))))
      cat("**Warnings** (fits with at least one warning of each type, from the full-data fit or any fold refit)\n\n")
      tw <- aggregate(rep ~ study + method + type, unique(W[, c("study", "id", "rep", "method", "type")]), length)
      names(tw)[4] <- "fits"
      md(tw[order(tw$study, tw$method, tw$type), ])
    }
  }
  ## full-data first stages that kept no predictor (prior_nnz == 0)
  FS <- c(`Study 1` = "F1", `Study 2` = "F2", `Study 3` = "F3", `Study 4` = "F4")
  nz <- do.call(rbind, lapply(names(FS), function(st) {
    if (!exists(FS[[st]])) return(NULL)
    F <- get(FS[[st]])
    F <- F[F$rule == "min" & F$method %in% DPV[1:3], ]
    data.frame(study = st, id = sub("_(fit|sparse|theory)_(real|strong)$", "", F$id), method = F$method,
      none = F$prior_nnz == 0)
  }))
  if (!is.null(nz)) {
    cat("**Full-data lasso-type first stages that kept no predictor** (every predictor then keeps its univariate slope)\n\n")
    md(do.call(rbind, lapply(split(nz, list(nz$study, nz$method), drop = TRUE), function(z) {
      tb <- sort(table(z$id[z$none]), decreasing = TRUE)
      data.frame(Study = z$study[1], Fit = sub("suni2D, ", "", LABD[[z$method[1]]]),
        `Fits with no predictor` = sprintf("%d of %d", sum(z$none), nrow(z)),
        `By dataset` = if (length(tb)) paste(names(tb), tb, collapse = ", ") else "", check.names = FALSE)
    })))
  }
  cat("**Median seconds per cv.suni2D fit** (first-stage CV and its refits in the folds included; shared nodes, so rough)\n\n")
  sc <- do.call(rbind, dp_sec)
  tsc <- reshape(sc, idvar = "method", timevar = "Study", direction = "wide")
  names(tsc) <- sub("seconds.", "", names(tsc))
  tsc <- tsc[order(match(tsc$method, c("uni", names(LABD)))), ]
  tsc[, -1] <- lapply(tsc[, -1, drop = FALSE], function(v) ifelse(is.na(v), "", sprintf("%.1f", v)))
  md(tsc)
  if (length(dp_mv)) {
    cat("**Share of replicates where the 1-SE choice moves zeta (or the tau column) away from the CV minimum**\n\n")
    mvt <- do.call(rbind, dp_mv)
    mvt$zeta <- sprintf("%.3f", mvt$zeta)
    mvt$tau <- sprintf("%.3f", mvt$tau)
    md(mvt[order(mvt$Study, match(mvt$method, c("uni", names(LABD)))), ])
  }
}
sink()
message("wrote ", out)
