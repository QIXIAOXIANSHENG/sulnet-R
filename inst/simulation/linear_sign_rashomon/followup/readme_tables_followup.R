## Markdown tables for followup/README.md, written to results/readme_tables.md.
## Rscript readme_tables_followup.R [results_dir]
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
res_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results")
x <- readRDS(file.path(res_dir, "followup_summary.rds"))
mag <- read.csv(file.path(res_dir, "q2_magnitude.csv"))
lab <- function(s) {
  s <- sub("_E98_snr5", " E98", s)
  s <- sub("_snr", " SNR ", s)
  s <- sub("_p(\\d+)", ", p = \\1", s)
  s <- sub("_n(\\d+)", ", n = \\1", s)
  sub("_rect", ", rect. grid", s)
}
f3 <- function(v) formatC(v, format = "f", digits = 3)
f2 <- function(v) formatC(v, format = "f", digits = 2)
pct <- function(v) paste0(formatC(100 * v, format = "f", digits = 0), "%")
arrow <- function(a, b, f = f3) ifelse(f(a) == f(b), f(a), paste(f(a), "->", f(b)))
md <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
out <- character()
add <- function(title, df) out <<- c(out, "", paste("###", title), "", md(df))

## ---------------------------------------------------------------- Q1
e <- x$q1_gridend
r <- x$q1_rules
g <- function(s, fit, grid, rule, m) r[r$setting == s & r$fit == fit & r$grid == grid & r$rule == rule, m]
q1 <- data.frame(
  setting = lab(e$setting),
  `tau = 0 row CV min at the main grid's end` = pct(e$main_tau0_min_at_end),
  `... in the added part` = pct(e$long_tau0_min_in_ext),
  `2-D CV min in the added part` = pct(e$long_2d_min_in_ext),
  `1-SE set reaches the added part` = pct(e$long_1se_set_in_ext),
  `adalasso_uni (tau = 0 row) RPE` = arrow(e$ada0_main, e$ada0_long),
  `1-SE rule RPE` = arrow(sapply(e$setting, g, "plain", "main", "anch1", "rpe"),
    sapply(e$setting, g, "plain", "long", "anch1", "rpe")),
  `1-SE rule bad twists` = arrow(sapply(e$setting, g, "plain", "main", "anch1", "bad_tw"),
    sapply(e$setting, g, "plain", "long", "anch1", "bad_tw"), f2),
  `best-signs member RPE` = arrow(sapply(e$setting, g, "plain", "main", "orc_tw", "rpe"),
    sapply(e$setting, g, "plain", "long", "orc_tw", "rpe")),
  `best RPE anywhere on the grid` = arrow(e$orc_main, e$orc_long),
  check.names = FALSE)
add("Q1. Main grid (1e-4) -> extended grid (1e-6), plain suni2D", q1)
pr <- data.frame(setting = lab(e$setting),
  `prior 1-SE rule RPE` = arrow(sapply(e$setting, g, "prior", "main", "anch1", "rpe"),
    sapply(e$setting, g, "prior", "long", "anch1", "rpe")),
  `prior best-signs member RPE` = arrow(sapply(e$setting, g, "prior", "main", "orc_tw", "rpe"),
    sapply(e$setting, g, "prior", "long", "orc_tw", "rpe")),
  check.names = FALSE)
add("Q1. The same for the true-sign prior fit", pr)

## ---------------------------------------------------------------- Q2
q <- x$q2_signals
qm <- q[q$grid == "main", ]
ql <- q[q$grid == "long", ]
stopifnot(identical(qm$setting, ql$setting))
mg <- mag[match(qm$setting, mag$setting), ]
q2a <- data.frame(setting = lab(qm$setting),
  `reversed signals` = qm$n_fixable,
  `true sign inside the 1-SE set` = paste(pct(qm$share_true_1se), "/", pct(ql$share_true_1se)),
  `true sign anywhere on the grid` = paste(pct(qm$share_true_grid), "/", pct(ql$share_true_grid)),
  `... on the tau = Inf row` = pct(ql$share_true_inf_row),
  `along tau at adalasso_uni's zeta: true / zero / still reversed` =
    paste(pct(qm$fate_true), "/", pct(qm$fate_zero), "/", pct(qm$fate_wrong)),
  check.names = FALSE)
add("Q2. Fate of each signal adalasso_uni reverses (main grid / extended grid)", q2a)
q2b <- data.frame(setting = lab(ql$setting),
  `signals with a true-signed cell` = mg$n_true_anywhere,
  `lowest-CV such cell: CV excess (SE)` = f2(ql$med_best_excess_se),
  `... RPE minus adalasso_uni's` = f3(ql$med_best_drpe),
  `... size gamma/beta` = f3(ql$med_coef_ratio),
  `largest true-signed size anywhere` = f2(mg$med_max_ratio),
  `largest inside the 1-SE set` = ifelse(is.na(mg$med_max_ratio_1se), "-", f2(mg$med_max_ratio_1se)),
  `size > 0.25 of truth inside the 1-SE set` = pct(mg$share_fixable_ratio_1se_gt_0.25),
  check.names = FALSE)
add("Q2. Reversed signals that do take the true sign somewhere (extended grid; medians)", q2b)

## ---------------------------------------------------------------- Q3
id <- x$q3_anchor_identity
p <- x$q3_paired
pp <- function(cmp, ru, m) sapply(id$setting, function(s) p[p$setting == s & p$comparison == cmp & p$rule == ru, m])
q3a <- data.frame(setting = lab(id$setting),
  `zeta scale factor (full data)` = f2(id$zeta_ratio),
  `CV error difference, mean (max)` = paste0(pct(id$cvm_rel_mean), " (", pct(id$cvm_rel_max), ")"),
  `same cell chosen` = pct(id$same_cells),
  `1-SE rule RPE, max minus median` = paste0(f3(pp("p1max - p1median", "anch1", "d_rpe")), " (",
    f3(pp("p1max - p1median", "anch1", "d_rpe_se")), ")"),
  `false positives, max minus median` = f2(pp("p1max - p1median", "anch1", "d_fp")),
  check.names = FALSE)
add("Q3a. Main-study prior (s_j |cor_j| on every predictor): anchor \"max\" vs \"median\"", q3a)
qr <- x$q3_rules
gq <- function(v, ru, m) sapply(id$setting, function(s) qr[qr$setting == s & qr$variant == v & qr$rule == ru, m])
ada <- sapply(id$setting, function(s) x$q1_gridend$ada_glmnet[x$q1_gridend$setting == s])
q3b <- data.frame(setting = lab(id$setting),
  adalasso_uni = f3(ada),
  `plain suni2D 1-SE` = f3(gq("plain", "anch1", "rpe")),
  `true-sign prior, median (main study) 1-SE` = f3(gq("p1median", "anch1", "rpe")),
  `beta = true signs, max: tau = 0 row` = f3(gq("sign_max", "ada0", "rpe")),
  `... 1-SE` = f3(gq("sign_max", "anch1", "rpe")),
  `beta = true signs, median: 1-SE` = f3(gq("sign_median", "anch1", "rpe")),
  `beta = sample signs on the signals, max: 1-SE` = f3(gq("supp_max", "anch1", "rpe")),
  check.names = FALSE)
add("Q3b. RPE of the 1-SE rule (anchored at each fit's tau = 0 row) by prior form and anchor", q3b)
q3c <- do.call(rbind, lapply(c("mixS_snr5", "mixN_snr5", "mixD_snr5", "mixD_snr10"), function(s) {
  do.call(rbind, lapply(c("plain", "p1median", "sign_max", "sign_median", "supp_max"), function(v) {
    do.call(rbind, lapply(c("ada0", "anch1"), function(ru) {
      a <- qr[qr$setting == s & qr$variant == v & qr$rule == ru, ]
      data.frame(setting = lab(s), fit = v, model = ru, RPE = f3(a$rpe), reversed = f2(a$rev),
        `bad twists` = f2(a$bad_tw), `conflict signs (of 2)` = f2(a$conf_ok),
        `signals at 0` = f2(a$zero), `false positives` = f2(a$fp), check.names = FALSE)
    }))
  }))
}))
q3c$fit <- c(plain = "plain suni2D", p1median = "true-sign prior, median", sign_max = "beta = true signs, max",
  sign_median = "beta = true signs, median", supp_max = "beta = sample signs on signals, max")[q3c$fit]
q3c$model <- c(ada0 = "tau = 0 row (CV min)", anch1 = "1-SE rule")[q3c$model]
add("Q3b. Signs and support (selected settings)", q3c)
writeLines(out, file.path(res_dir, "readme_tables.md"))
cat("written", file.path(res_dir, "readme_tables.md"), "\n")
