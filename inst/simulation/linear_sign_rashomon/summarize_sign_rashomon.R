## Summaries of the sign-Rashomon study.
## Rscript summarize_sign_rashomon.R [reps_dir] [out_dir]
## Writes summary_long.csv (mean and Monte Carlo SE per setting x method x
## metric), rashomon_set.csv, sign_fate.csv, endpoint_check.csv, summary.rds
## and tables.md.
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "sign_rashomon_settings.R"))
reps_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results", "reps")
out_dir <- if (length(args) >= 2L) args[2L] else file.path(here, "results")
fs <- list.files(reps_dir, pattern = "[.]rds$", full.names = TRUE)
rs <- lapply(fs, readRDS)
setting <- vapply(rs, `[[`, "", "design")
cat(length(rs), "replicate files\n")

## ------------------------------------------------------------ method rows
## label, source ("base" = separately fitted baseline, "plain" / "prior" =
## a cell of the suni2D grid chosen by a rule)
METHODS <- data.frame(
  key = c("adalasso_uni", "uniLasso", "uniLasso_loo",
    "plain_ada0", "plain_uniInf", "plain_ada05", "plain_ada1", "plain_orc_tw0",
    "plain_cvmin", "plain_anch05", "plain_anch1", "plain_orc_tw",
    "prior_ada0", "prior_uniInf", "prior_cvmin", "prior_anch05", "prior_anch1", "prior_orc_tw"),
  label = c("adalasso_uni", "uniLasso", "uniLasso (LOO)",
    "suni2D tau = 0 row (CV min)", "suni2D tau = Inf row (CV min)",
    "adalasso_uni path, 1/2-SE rule", "adalasso_uni path, 1-SE rule",
    "adalasso_uni path, best signs in 1-SE set",
    "suni2D CV min", "suni2D 1/2-SE rule", "suni2D 1-SE rule",
    "suni2D best signs in 1-SE set",
    "suni2D+sign tau = 0 row (CV min)", "suni2D+sign tau = Inf row (CV min)", "suni2D+sign CV min",
    "suni2D+sign 1/2-SE rule", "suni2D+sign 1-SE rule",
    "suni2D+sign best signs in 1-SE set"),
  stringsAsFactors = FALSE)
METRICS <- c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp", "df", "new_wrong",
  "Wsig_true", "Wsig_zero", "Wnull_zero", "frac")

rule_row <- function(rules, name) {
  i <- grep(paste0("^", name, "([.]col)?$"), rownames(rules))
  rules[i, ]
}
rep_values <- function(r) {
  out <- matrix(NA_real_, nrow(METHODS), length(METRICS),
    dimnames = list(METHODS$key, METRICS))
  for (m in c("adalasso_uni", "uniLasso", "uniLasso_loo")) {
    v <- r$base[m, ]
    out[m, intersect(METRICS, names(v))] <- v[intersect(METRICS, names(v))]
  }
  for (k in METHODS$key[grepl("^(plain|prior)_", METHODS$key)]) {
    src <- if (startsWith(k, "plain_")) r$rules else r$prior$rules
    v <- rule_row(src, sub("^(plain|prior)_", "", k))
    out[k, ] <- v[METRICS]
  }
  out
}
vals <- lapply(rs, rep_values)

## ------------------------------------------------------------ long summary
long <- do.call(rbind, lapply(names(designs), function(s) {
  idx <- which(setting == s)
  if (!length(idx)) return(NULL)
  A <- simplify2array(vals[idx])          # method x metric x rep
  ada <- A["plain_ada0", "rpe", ]
  do.call(rbind, lapply(METHODS$key, function(k) {
    data.frame(setting = s, method = k, label = METHODS$label[METHODS$key == k],
      metric = c(METRICS, "rpe_minus_ada0"),
      mean = c(apply(A[k, , , drop = FALSE], 2, mean, na.rm = TRUE),
        mean(A[k, "rpe", ] - ada)),
      se = c(apply(A[k, , , drop = FALSE], 2, sd, na.rm = TRUE),
        sd(A[k, "rpe", ] - ada)) / sqrt(length(idx)),
      reps = length(idx), stringsAsFactors = FALSE)
  }))
}))

## ------------------------------------------------------------ 1-SE set
rset <- do.call(rbind, lapply(names(designs), function(s) {
  idx <- which(setting == s)
  if (!length(idx)) return(NULL)
  one <- function(variant) {
    get <- function(r) if (variant == "plain") r else r$prior
    S <- t(sapply(rs[idx], function(r) get(r)$Rset))
    ada_rev <- sapply(rs[idx], function(r) rule_row(r$rules, "ada0")[["rev"]])
    orc <- t(sapply(rs[idx], function(r) rule_row(get(r)$rules, "orc_rev")))
    data.frame(setting = s, variant = variant, reps = length(idx),
      reps_ada_rev = sum(ada_rev > 0),
      ref_is_ada = mean(S[, "ref_is_ada"]),
      set_size = mean(S[, "size"]), set_share_grid = mean(S[, "frac_grid"]),
      share_fewer_badtw = mean(S[, "share_fewer_badtw"]),
      share_better = mean(S[, "share_better"]),
      ## among replicates where adalasso_uni reverses a sign
      p_member_fixes_all_rev = mean(orc[ada_rev > 0, "rev"] == 0),
      share_members_fix_all_rev = mean(S[ada_rev > 0, "share_Wsig_fixed"], na.rm = TRUE),
      p_member_true_sign = mean(S[ada_rev > 0, "max_Wsig_true"] > 0),
      se_rpe_units = mean(S[, "thr_se"]),
      stringsAsFactors = FALSE)
  }
  rbind(one("plain"), one("prior"))
}))

## ------------------------------------------------------------ fate of signs
fate <- do.call(rbind, lapply(names(designs), function(s) {
  idx <- which(setting == s)
  if (!length(idx)) return(NULL)
  do.call(rbind, lapply(c("plain_ada05", "plain_ada1", "plain_orc_tw0", "plain_cvmin",
    "plain_anch05", "plain_anch1", "plain_orc_tw",
    "prior_anch05", "prior_anch1"), function(k) {
    A <- t(sapply(vals[idx], function(v) v[k, ]))
    pri <- startsWith(k, "prior_")
    ada <- t(sapply(vals[idx], function(v) v[if (pri) "prior_ada0" else "plain_ada0", ]))
    nW_null <- sapply(rs[idx], function(r) length(if (pri) r$prior$W else r$W)) - ada[, "rev"]
    data.frame(setting = s, method = k,
      ada_rev_total = sum(ada[, "rev"]),
      rev_to_true = sum(A[, "Wsig_true"]), rev_to_zero = sum(A[, "Wsig_zero"]),
      rev_still = sum(ada[, "rev"]) - sum(A[, "Wsig_true"]) - sum(A[, "Wsig_zero"]),
      ada_fp_total = sum(nW_null), fp_to_zero = sum(A[, "Wnull_zero"]),
      new_wrong_total = sum(A[, "new_wrong"]),
      stringsAsFactors = FALSE)
  }))
}))

## ------------------------------------------------------------ endpoints
endpoint <- do.call(rbind, lapply(names(designs), function(s) {
  idx <- which(setting == s)
  if (!length(idx)) return(NULL)
  ca <- t(sapply(rs[idx], `[[`, "check_ada"))
  cu <- t(sapply(rs[idx], `[[`, "check_uni"))
  cl <- t(sapply(rs[idx], `[[`, "check_uniloo"))
  pa <- t(sapply(rs[idx], function(r) r$prior$check_ada))
  data.frame(setting = s, reps = length(idx),
    ada_rpe_base = mean(ca[, "rpe_base"]), ada_rpe_row = mean(ca[, "rpe_suni"]),
    ada_dist = mean(ca[, "dist"]), ada_dist_max = max(ca[, "dist"]),
    ada_sign_disagree = mean(ca[, "sign_disagree"]),
    ada_oracle_base = mean(ca[, "oracle_base"]), ada_oracle_row = mean(ca[, "oracle_suni"]),
    prior_ada_dist = mean(pa[, "dist"]),
    uni_rpe_base = mean(cu[, "rpe_base"]), uni_rpe_row = mean(cu[, "rpe_suni"]),
    uni_dist = mean(cu[, "dist"]), uni_sign_disagree = mean(cu[, "sign_disagree"]),
    uni_oracle_base = mean(cu[, "oracle_base"]), uni_oracle_row = mean(cu[, "oracle_suni"]),
    uniloo_rpe_base = mean(cl[, "rpe_base"]), uniloo_oracle_base = mean(cl[, "oracle_base"]),
    warnings = sum(sapply(rs[idx], function(r) length(r$warnings) + length(r$prior$warnings))),
    seconds = mean(sapply(rs[idx], `[[`, "seconds")),
    stringsAsFactors = FALSE)
}))

## ------------------------------------------------------------ matched budgets
## suni2D rule minus the adalasso_uni-path rule with the same loss budget
PAIRS <- list(c("plain_anch05", "plain_ada05"), c("plain_anch1", "plain_ada1"),
  c("plain_orc_tw", "plain_orc_tw0"), c("prior_anch1", "plain_ada1"))
PMET <- c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp")
paired <- do.call(rbind, lapply(names(designs), function(s) {
  idx <- which(setting == s)
  if (!length(idx)) return(NULL)
  do.call(rbind, lapply(PAIRS, function(pr) {
    D <- t(sapply(vals[idx], function(v) v[pr[1], PMET] - v[pr[2], PMET]))
    data.frame(setting = s, method = pr[1], versus = pr[2], metric = PMET,
      mean = colMeans(D), se = apply(D, 2, sd) / sqrt(length(idx)),
      stringsAsFactors = FALSE)
  }))
}))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(paired, file.path(out_dir, "paired_vs_adalasso_path.csv"), row.names = FALSE)
## one row per replicate x method (the compact record kept in the repository)
per_rep <- do.call(rbind, lapply(seq_along(rs), function(i) {
  v <- vals[[i]]
  data.frame(setting = setting[i], rep = rs[[i]]$rep, method = rownames(v),
    signif(v, 6), row.names = NULL, stringsAsFactors = FALSE)
}))
write.csv(per_rep, file.path(out_dir, "replicate_metrics.csv"), row.names = FALSE)
write.csv(long, file.path(out_dir, "summary_long.csv"), row.names = FALSE)
write.csv(rset, file.path(out_dir, "rashomon_set.csv"), row.names = FALSE)
write.csv(fate, file.path(out_dir, "sign_fate.csv"), row.names = FALSE)
write.csv(endpoint, file.path(out_dir, "endpoint_check.csv"), row.names = FALSE)
saveRDS(list(long = long, rset = rset, fate = fate, endpoint = endpoint, paired = paired,
  methods = METHODS, versions = rs[[1]]$versions), file.path(out_dir, "summary.rds"))

## ------------------------------------------------------------ markdown
f2 <- function(x, d = 2) formatC(x, digits = d, format = "f")
SETS <- names(designs)[names(designs) %in% unique(setting)]
short <- function(s) {
  d <- designs[[s]]
  b <- FAMILY_BASE[[d$family]]
  paste0(d$family, if (grepl("E98", s)) " E98" else "", " SNR ", d$snr,
    if (d$p != b[["p"]]) paste0(" p ", d$p) else "",
    if (d$n != b[["n"]]) paste0(" n ", d$n) else "",
    if (!is.null(d$tau.grid)) " rect" else "",
    if (!is.null(d$lambda.factor)) " lf 1e-6" else "")
}
metric_table <- function(metric, keys, digits = 2, se = FALSE) {
  hdr <- paste0("| | ", paste(vapply(SETS, short, ""), collapse = " | "), " |")
  sep <- paste0("|---|", paste(rep("---:", length(SETS)), collapse = "|"), "|")
  body <- vapply(keys, function(k) {
    cells <- vapply(SETS, function(s) {
      z <- long[long$setting == s & long$method == k & long$metric == metric, ]
      if (!nrow(z) || is.na(z$mean)) return("")
      if (se) paste0(f2(z$mean, digits), " (", f2(z$se, digits), ")") else f2(z$mean, digits)
    }, "")
    paste0("| ", METHODS$label[METHODS$key == k], " | ", paste(cells, collapse = " | "), " |")
  }, "")
  c(hdr, sep, body)
}
KEYS <- c("adalasso_uni", "uniLasso", "uniLasso_loo", "plain_ada05", "plain_ada1",
  "plain_orc_tw0", "plain_cvmin", "plain_anch05",
  "plain_anch1", "plain_orc_tw", "prior_cvmin", "prior_anch05", "prior_anch1", "prior_orc_tw")
md <- c(
  "# Sign-Rashomon study: tables",
  "",
  sprintf("%d replicate files; replicates %s per setting. Means over replicates; parentheses give Monte Carlo SEs.",
    length(rs), paste(range(sapply(rs, `[[`, "rep")), collapse = "-")),
  "",
  "## Population RPE", "", metric_table("rpe", KEYS, 3, se = TRUE), "",
  "## RPE minus the suni2D tau = 0 row (paired)", "",
  metric_table("rpe_minus_ada0", KEYS[-(1:3)], 3, se = TRUE), "",
  "## Reversed signs (signals estimated with the opposite sign)", "",
  metric_table("rev", KEYS, 2), "",
  "## Bad twists (nonzero estimates opposite to their univariate sign and to the truth)", "",
  metric_table("bad_tw", KEYS, 2), "",
  "## Conflict signals with the true (negative) sign, out of 2", "",
  metric_table("conf_ok", KEYS, 2), "",
  "## Signals set to zero (out of 23 in mixS, 17 in mixN, 38 in mixD)", "",
  metric_table("zero", KEYS, 2), "",
  "## False positives", "", metric_table("fp", KEYS, 2), "",
  "## New wrong signs (wrong nonzero signs not present in the tau = 0 model)", "",
  metric_table("new_wrong", KEYS[-(1:3)], 2), "",
  "## Share of the way to sign saturation, t / tau_sat (0 = adalasso_uni, 1 = sign-constrained)", "",
  metric_table("frac", setdiff(KEYS[-(1:3)], c("plain_ada05", "plain_ada1", "plain_orc_tw0")), 2), "",
  "## suni2D rule minus the adalasso_uni-path rule with the same budget (paired; SE in parentheses)", "",
  "Negative RPE / reversal / bad-twist / zero / FP differences and positive conflict-sign differences favour suni2D.", "",
  paste0("| setting | comparison | ", paste(PMET, collapse = " | "), " |"),
  paste0("|---|---|", paste(rep("---:", length(PMET)), collapse = "|"), "|"),
  unlist(lapply(SETS, function(s) vapply(PAIRS, function(pr) {
    z <- paired[paired$setting == s & paired$method == pr[1] & paired$versus == pr[2], ]
    paste0("| ", short(s), " | ", METHODS$label[METHODS$key == pr[1]], " - ",
      METHODS$label[METHODS$key == pr[2]], " | ",
      paste(paste0(f2(z$mean, 3), " (", f2(z$se, 3), ")"), collapse = " | "), " |")
  }, ""))),
  "",
  "## The 1-SE set", "",
  "| setting | variant | reps with an adalasso_uni reversal | baseline is adalasso_uni | set size (cells) | share with fewer bad twists | share with fewer bad twists, all good twists kept, no new wrong sign | reps (with a reversal) where some member has no reversal | share of members fixing all reversals | reps where some member gives a reversed signal its true sign |",
  "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
  apply(rset, 1, function(z) paste0("| ", short(z[["setting"]]), " | ", z[["variant"]], " | ",
    z[["reps_ada_rev"]], " | ", f2(as.numeric(z[["ref_is_ada"]])), " | ",
    f2(as.numeric(z[["set_size"]]), 0), " | ", f2(as.numeric(z[["share_fewer_badtw"]])), " | ",
    f2(as.numeric(z[["share_better"]])), " | ", f2(as.numeric(z[["p_member_fixes_all_rev"]])), " | ",
    f2(as.numeric(z[["share_members_fix_all_rev"]])), " | ", f2(as.numeric(z[["p_member_true_sign"]])), " |")),
  "",
  "## What happens to adalasso_uni's wrong signs (totals over replicates)", "",
  "| setting | method | reversed in tau = 0 model | -> true sign | -> 0 | still reversed | false positives in tau = 0 model | -> 0 | new wrong signs |",
  "|---|---|---:|---:|---:|---:|---:|---:|---:|",
  apply(fate, 1, function(z) paste0("| ", short(z[["setting"]]), " | ",
    METHODS$label[METHODS$key == z[["method"]]], " | ",
    paste(trimws(z[c("ada_rev_total", "rev_to_true", "rev_to_zero", "rev_still",
      "ada_fp_total", "fp_to_zero", "new_wrong_total")]), collapse = " | "), " |")),
  "",
  "## Endpoint check", "",
  "| setting | adalasso_uni RPE | tau = 0 row RPE | distance (mean / max) | sign disagreements | path oracle: adalasso_uni / tau = 0 row | uniLasso RPE | tau = Inf row RPE | path oracle: uniLasso / tau = Inf row | uniLasso (LOO) RPE |",
  "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
  apply(endpoint, 1, function(z) {
    v <- function(n) as.numeric(z[[n]])
    paste0("| ", short(z[["setting"]]), " | ", f2(v("ada_rpe_base"), 3), " | ", f2(v("ada_rpe_row"), 3),
      " | ", f2(v("ada_dist"), 3), " / ", f2(v("ada_dist_max"), 3), " | ", f2(v("ada_sign_disagree")),
      " | ", f2(v("ada_oracle_base"), 3), " / ", f2(v("ada_oracle_row"), 3),
      " | ", f2(v("uni_rpe_base"), 3), " | ", f2(v("uni_rpe_row"), 3),
      " | ", f2(v("uni_oracle_base"), 3), " / ", f2(v("uni_oracle_row"), 3),
      " | ", f2(v("uniloo_rpe_base"), 3), " |")
  })
)
writeLines(md, file.path(out_dir, "tables.md"))
cat("wrote", file.path(out_dir, "tables.md"), "\n")
