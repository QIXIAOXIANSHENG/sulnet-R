## Summaries of the follow-up.  Rscript summarize_followup.R [fu_reps] [main_reps] [out_dir] [ncores]
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "sign_rashomon_settings.R"))
fu_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results", "reps")
main_dir <- if (length(args) >= 2L) args[2L] else file.path(here, "..", "results", "reps")
out_dir <- if (length(args) >= 3L) args[3L] else file.path(here, "results")
ncores <- if (length(args) >= 4L) as.integer(args[4L]) else 1L
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
settings <- grep("_lf6$", names(designs), value = TRUE, invert = TRUE)

load_pair <- function(s, rep) {
  f <- file.path(fu_dir, sprintf("%s_r%03d.rds", s, rep))
  m <- file.path(main_dir, sprintf("%s_r%03d.rds", s, rep))
  if (!file.exists(f)) return(NULL)
  list(fu = readRDS(f), main = readRDS(m))
}
lap <- function(X, FUN) {
  if (ncores > 1L) parallel::mclapply(X, FUN, mc.cores = ncores) else lapply(X, FUN)
}
MET <- c("rpe", "rev", "zero", "fp", "bad_tw", "conf_ok", "Wsig_true", "frac")
RULES <- c("ada0", "uniInf", "cvmin", "cv1se", "anch1", "anch05", "ada1", "orc_tw", "orc_rev")
mse <- function(v) sd(v) / sqrt(length(v))

q1_rules <- q1_paired <- q1_end <- q2_sig <- q3_rules <- q3_paired <- q3_id <- list()
for (s in settings) {
  P <- Filter(Negate(is.null), lap(FORMAL_REPS, function(r) load_pair(s, r)))
  if (!length(P)) next
  nrep <- length(P)
  cat(s, nrep, "replicates\n")
  ada_glm <- sapply(P, function(p) p$main$base["adalasso_uni", "rpe"])

  ## ------------------------------------------------------------ Q1
  get_rules <- function(fit, grid) lapply(P, function(p) {
    if (grid == "main") {
      if (fit == "plain") p$main$rules else p$main$prior$rules
    } else {
      if (fit == "plain") p$fu$lf6$rules else p$fu$prior_lf6$rules
    }
  })
  for (fit in c("plain", "prior")) {
    RM <- get_rules(fit, "main")
    RL <- get_rules(fit, "long")
    for (ru in RULES) {
      am <- t(sapply(RM, function(x) x[ru, MET]))
      al <- t(sapply(RL, function(x) x[ru, MET]))
      for (g in c("main", "long")) {
        a <- if (g == "main") am else al
        q1_rules[[length(q1_rules) + 1L]] <- data.frame(setting = s, fit = fit, grid = g,
          rule = ru, reps = nrep, t(colMeans(a)), rpe_se = mse(a[, "rpe"]))
      }
      kL <- sapply(RL, function(x) x[ru, "k"])
      aL <- sapply(RL, function(x) x[ru, "a"])
      kM <- sapply(RM, function(x) x[ru, "k"])
      aM <- sapply(RM, function(x) x[ru, "a"])
      d <- al - am
      q1_paired[[length(q1_paired) + 1L]] <- data.frame(setting = s, fit = fit, rule = ru,
        share_changed = mean(kL != kM | aL != aM),
        share_in_ext = mean(kL > P[[1]]$fu$lf6$nz_main),
        d_rpe = mean(d[, "rpe"]), d_rpe_se = mse(d[, "rpe"]),
        d_rev = mean(d[, "rev"]), d_bad_tw = mean(d[, "bad_tw"]),
        d_conf_ok = mean(d[, "conf_ok"]), d_zero = mean(d[, "zero"]), d_fp = mean(d[, "fp"]),
        d_Wsig_true = mean(d[, "Wsig_true"]))
    }
  }
  end <- t(sapply(P, function(p) {
    L <- p$fu$lf6
    nzm <- L$nz_main
    g <- L$grid
    thr <- L$Rset[["ref_cvm"]] + L$Rset[["ref_se"]]
    inR <- !is.na(g$cvm) & g$cvm <= thr
    na <- ncol(g$cvm)
    c(main_tau0_min_at_end = p$main$rules["ada0", "k"] == nzm,
      long_tau0_min_in_ext = L$rules["ada0", "k"] > nzm,
      long_2d_min_in_ext = L$rules["cvmin", "k"] > nzm,
      long_1se_set_in_ext = any(inR[-seq_len(nzm), ]),
      long_1se_set_ext_share = sum(inR[-seq_len(nzm), ]) / sum(inR),
      orc_main = min(p$main$grid$met$rpe, na.rm = TRUE),
      orc_long = min(g$met$rpe, na.rm = TRUE),
      orc_long_ext = min(g$met$rpe[-seq_len(nzm), ], na.rm = TRUE),
      ada0_main = p$main$rules["ada0", "rpe"], ada0_long = L$rules["ada0", "rpe"],
      ada_glmnet = p$main$base["adalasso_uni", "rpe"],
      ref_change_se = (L$Rset[["ref_cvm"]] - p$main$Rset[["ref_cvm"]]) / p$main$Rset[["ref_se"]],
      shared_cvm_diff = L$shared_cvm_diff,
      prior_shared_cvm_diff = p$fu$prior_lf6$shared_cvm_diff,
      refit_diff = p$fu$check_refit,
      member_true_main = p$main$Rset[["max_Wsig_true"]] > 0,
      member_true_long = L$Rset[["max_Wsig_true"]] > 0,
      nW = p$main$Rset[["nW"]])
  }))
  q1_end[[s]] <- data.frame(setting = s, reps = nrep, t(colMeans(end)),
    max_shared_cvm_diff = max(end[, "shared_cvm_diff"]),
    max_prior_shared_cvm_diff = max(end[, "prior_shared_cvm_diff"]),
    max_refit_diff = max(end[, "refit_diff"]),
    d_orc_se = mse(end[, "orc_long"] - end[, "orc_main"]))

  ## ------------------------------------------------------------ Q2
  for (g in c("main", "long")) {
    sig <- do.call(rbind, lapply(P, function(p) {
      q <- if (g == "main") p$fu$q2_main else p$fu$q2_long
      if (is.null(q)) return(NULL)
      cbind(q$sig, rep = p$fu$rep)
    }))
    rp <- do.call(rbind, lapply(P, function(p) {
      q <- if (g == "main") p$fu$q2_main else p$fu$q2_long
      if (is.null(q)) NULL else c(q$rep, rep_any_true = any(q$sig$any_true),
        rep_any_true_1se = any(q$sig$any_true_1se))
    }))
    if (is.null(sig)) next
    fx <- sig[sig$fixable, , drop = FALSE]
    tr <- fx[fx$any_true, , drop = FALSE]
    med <- function(v) if (length(v)) median(v) else NA_real_
    q2_sig[[length(q2_sig) + 1L]] <- data.frame(setting = s, grid = g,
      reps = nrep, reps_with_rev = nrow(rp),
      n_rev = nrow(sig), n_fixable = nrow(fx),
      share_true_1se = mean(fx$any_true_1se), share_true_grid = mean(fx$any_true),
      share_true_inf_row = mean(fx$any_true_inf),
      share_true_ext = mean(fx$any_true_ext),
      fate_true = mean(fx$fate_tau_at_ada_zeta == "true"),
      fate_zero = mean(fx$fate_tau_at_ada_zeta == "zero"),
      fate_wrong = mean(fx$fate_tau_at_ada_zeta == "wrong"),
      share_cells_true = mean(fx$share_true),
      med_best_excess_se = med(tr$best_excess_se),
      share_best_within_2se = if (nrow(tr)) mean(tr$best_excess_se <= 2) else NA_real_,
      med_best_drpe = med(tr$best_drpe), med_orc_drpe = med(tr$orc_drpe),
      med_coef_ratio = med(tr$best_coef_ratio),
      med_log10_zeta_ratio = med(tr$best_log10_zeta_ratio), med_frac = med(tr$best_frac),
      share_best_in_ext = if (nrow(tr)) mean(tr$best_in_ext) else NA_real_,
      rep_share_any_true = mean(rp[, "rep_any_true"]),
      rep_share_any_true_1se = mean(rp[, "rep_any_true_1se"]),
      rep_share_all_true = mean(rp[, "all_any"]),
      rep_share_all_true_1se = mean(rp[, "all_any_1se"]),
      rep_med_all_excess_se = med(rp[rp[, "all_any"] == 1, "all_best_excess_se"]),
      rep_med_all_drpe = med(rp[rp[, "all_any"] == 1, "all_best_drpe"]),
      n_not_fixable = sum(!sig$fixable),
      not_fixable_share_true = if (any(!sig$fixable)) mean(sig$any_true[!sig$fixable]) else NA_real_)
  }

  ## ------------------------------------------------------------ Q3
  V <- list(plain = function(p) p$main$rules, p1median = function(p) p$main$prior$rules,
    p1max = function(p) p$fu$q3$p1max$rules, sign_max = function(p) p$fu$q3$sign_max$rules,
    sign_median = function(p) p$fu$q3$sign_median$rules,
    supp_max = function(p) p$fu$q3$supp_max$rules)
  A <- lapply(V, function(f) lapply(P, f))
  for (v in names(V)) for (ru in c("ada0", "uniInf", "cvmin", "cv1se", "anch1", "orc_tw")) {
    a <- t(sapply(A[[v]], function(x) x[ru, MET]))
    q3_rules[[length(q3_rules) + 1L]] <- data.frame(setting = s, variant = v, rule = ru,
      reps = nrep, t(colMeans(a)), rpe_se = mse(a[, "rpe"]),
      rpe_minus_ada_glmnet = mean(a[, "rpe"] - ada_glm))
  }
  pairs <- list(c("p1max", "p1median"), c("sign_max", "sign_median"),
    c("sign_max", "supp_max"), c("sign_max", "p1median"), c("p1median", "plain"))
  for (pr in pairs) for (ru in c("ada0", "cvmin", "cv1se", "anch1", "orc_tw")) {
    a <- t(sapply(A[[pr[1]]], function(x) x[ru, MET]))
    b <- t(sapply(A[[pr[2]]], function(x) x[ru, MET]))
    d <- a - b
    q3_paired[[length(q3_paired) + 1L]] <- data.frame(setting = s,
      comparison = paste(pr, collapse = " - "), rule = ru,
      d_rpe = mean(d[, "rpe"]), d_rpe_se = mse(d[, "rpe"]),
      d_rev = mean(d[, "rev"]), d_bad_tw = mean(d[, "bad_tw"]),
      d_conf_ok = mean(d[, "conf_ok"]), d_zero = mean(d[, "zero"]), d_fp = mean(d[, "fp"]))
  }
  idn <- t(sapply(P, function(p) p$fu$identity))
  q3_id[[s]] <- data.frame(setting = s, same_cells = mean(idn[, "same_cells"]),
    cvm_rel_mean = mean(idn[, "cvm_rel"]), cvm_rel_max = max(idn[, "cvm_rel"]),
    zeta_ratio = mean(idn[, "zeta_ratio_min"]),
    zeta_ratio_exact = all(abs(idn[, "zeta_ratio_max"] / idn[, "zeta_ratio_min"] - 1) < 1e-10))
}
bind <- function(x) { x <- do.call(rbind, x); rownames(x) <- NULL; x }
res <- list(q1_rules = bind(q1_rules), q1_paired = bind(q1_paired), q1_gridend = bind(q1_end),
  q2_signals = bind(q2_sig), q3_rules = bind(q3_rules), q3_paired = bind(q3_paired),
  q3_anchor_identity = bind(q3_id))
for (nm in names(res)) write.csv(res[[nm]], file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE)
saveRDS(res, file.path(out_dir, "followup_summary.rds"))
cat("written to", out_dir, "\n")
