## Study 5 summaries (sourced by common/linear/summarize_linear.R).
## The main and long-grid analyses are summarized as in
## inst/simulation/linear_sign_rashomon/summarize_sign_rashomon.R (same method
## keys, metrics and tables); the core panel as in the other studies.
## Writes into results/:
##   replicate_metrics.csv.gz   replicate x grid (main / long) x method key x metric
##   summary_long.csv           mean and Monte Carlo SE per setting x grid x method x metric
##                              (+ rpe_minus_ada0: paired difference from the tau = 0 path's
##                              CV minimum)
##   rashomon_set.csv           the empirical 1-SE region (CV minimum of the plain grid's
##                              tau = 0 and tau = Inf endpoints + 1 SE)
##   sign_fate.csv              fate of the coefficients that are wrong at the matched
##                              adaptive path's minimum (W): reversed signals that become
##                              correct / zero / stay reversed; false positives set to zero;
##                              newly introduced errors
##   endpoint_check.csv         grid endpoints vs the separately fitted adalasso_uni and uniLasso
##   paired_vs_adalasso_path.csv  suni2D rule minus the adaptive-path rule with the same budget
##   grid_end.csv               boundary selections: share of replicates whose tau = 0 or 2-D
##                              CV minimum is at the smallest zeta of the main grid, falls in
##                              the extension of the long grid, or ends the long grid
##   core_*                     the core panel (core_replicates.csv.gz, core_summary.csv,
##                              core_paired.csv, core_tau_categories.csv, ...)
##   reuse_check.csv            mixD_snr5 main analysis vs the archived replicate metrics
##   tables.md, figures/region_<setting>.pdf, figures/replicates.pdf
sys.source(file.path(STUDY_DIR, "tasks.R"), envir = environment())
st <- study_settings()
files <- list_reps(REPS_DIR)
files <- files[intersect(st$setting, names(files))]

METHODS <- data.frame(
  key = c("adalasso_uni", "uniLasso", "uniLasso_loo",
    "plain_ada0", "plain_uniInf", "plain_ada05", "plain_ada1", "plain_orc_tw0",
    "plain_cvmin", "plain_cv1se", "plain_anch05", "plain_anch1", "plain_orc_tw",
    "prior_ada0", "prior_uniInf", "prior_cvmin", "prior_cv1se", "prior_anch05", "prior_anch1",
    "prior_orc_tw"),
  label = c("adalasso_uni (glmnet, CV min)", "uniLasso (CV min)", "uniLasso LOO (CV min)",
    "adaptive path (tau = 0 column), CV min", "tau = Inf column, CV min",
    "adaptive path, 1/2-SE rule", "adaptive path, 1-SE rule",
    "adaptive path, best signs in 1-SE set (oracle)",
    "suni2D CV min", "suni2D package 1-SE (cv.1se)", "suni2D anchored 1/2-SE",
    "suni2D anchored 1-SE", "suni2D best signs in 1-SE set (oracle)",
    "true directions: tau = 0 column, CV min", "true directions: tau = Inf column, CV min",
    "true directions: CV min", "true directions: package 1-SE",
    "true directions: anchored 1/2-SE", "true directions: anchored 1-SE",
    "true directions: best signs in 1-SE set (oracle)"),
  stringsAsFactors = FALSE)
extra <- c(anch0 = "anchored 0-SE", tau1 = "fixed zeta 1-SE", tau0se = "fixed zeta 0-SE",
           orc_rev = "fewest reversals (oracle)", orc_W = "recover baseline errors (oracle)")
prior_extra <- c(extra, ada05 = "adaptive path 1/2-SE", ada1 = "adaptive path 1-SE",
                 orc_tw0 = "adaptive path fewest bad twists (oracle)")
METHODS <- rbind(METHODS, data.frame(key = paste0("plain_", names(extra)), label = unname(extra)),
  data.frame(key = paste0("prior_", names(prior_extra)),
             label = paste("true directions,", unname(prior_extra))))
METHODS$label <- sub("best signs", "fewest bad twists", METHODS$label)
METRICS <- c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp", "df", "new_wrong",
  "Wsig_true", "Wsig_zero", "Wnull_zero", "frac", "correct", "sign_acc", "good_tw",
  "W_wrong", "cvm", "k", "a", "zeta", "tau_inf", "tau_zero", "first", "last",
  "above_half", "above_one", "correct_lost", "correct_gained", "new_reversals", "new_fp",
  "lost_to_zero", "lost_to_reversal")

# Compare each coefficient with the adaptive minimum in its own variant.
extend_rules <- function(fit, beta, nz, ref) {
  rule <- fit$rules
  s <- sign(beta)
  h <- sign(fit$rule_coef[-1L, , drop = FALSE])
  stopifnot(ncol(h) == nrow(rule), nrow(h) == length(s),
            all(colSums(h * s == -1) == rule[, "rev"]))
  b <- h[, match("ada0", rownames(rule))]
  correct <- h * s == 1
  old <- b * s == 1
  t <- cbind(rule, tau_inf = is.infinite(rule[, "tau"]), tau_zero = rule[, "tau"] == 0,
    first = rule[, "k"] == 1, last = rule[, "k"] == nz,
    above_half = rule[, "cvm"] > ref[["ref_cvm"]] + ref[["ref_se"]] / 2,
    above_one = rule[, "cvm"] > ref[["ref_cvm"]] + ref[["ref_se"]],
    correct_lost = colSums(old & !correct), correct_gained = colSums(!old & correct),
    new_reversals = colSums(b * s != -1 & h * s == -1),
    new_fp = colSums(b == 0 & s == 0 & h != 0), lost_to_zero = colSums(old & h == 0),
    lost_to_reversal = colSums(old & h * s == -1))
  stopifnot(all(t[, "new_wrong"] == t[, "new_reversals"] + t[, "new_fp"]),
            all(t[, "correct_lost"] == t[, "lost_to_zero"] + t[, "lost_to_reversal"]),
            all(colSums(correct) == sum(old) - t[, "correct_lost"] + t[, "correct_gained"]))
  t
}

rule_row <- function(rules, name) {
  i <- grep(paste0("^", name, "([.]col)?$"), rownames(rules))
  rules[i[1], ]
}
rep_values <- function(base, rules, prules, s_count) {
  out <- matrix(NA_real_, nrow(METHODS), length(METRICS),
    dimnames = list(METHODS$key, METRICS))
  for (m in c("adalasso_uni", "uniLasso", "uniLasso_loo")) {
    v <- base[m, ]
    k <- intersect(METRICS, names(v))
    out[m, k] <- v[k]
  }
  for (k in METHODS$key[grepl("^(plain|prior)_", METHODS$key)]) {
    src <- if (startsWith(k, "plain_")) rules else prules
    if (is.null(src)) next
    nm <- sub("^(plain|prior)_", "", k)
    stopifnot(nm %in% rownames(src))
    v <- rule_row(src, nm)
    kk <- intersect(METRICS, names(v))
    out[k, kk] <- v[kk]
  }
  out[, "correct"] <- s_count - out[, "rev"] - out[, "zero"]
  out
}

## one pass over the files: everything the summaries need, without the grids
## (kept only for the first replicate of each setting, for the region figure)
slim <- function(r, keep_grid) {
  s_count <- sum(as.numeric(r$truth$beta) != 0)
  m <- r$main
  L <- r$long
  D <- r$numerics$deep
  values <- function(a, p, nz) {
    rep_values(m$base, extend_rules(a, m$beta, nz, a$Rset),
      extend_rules(p, m$beta, nz, a$Rset), s_count)
  }
  list(rep = r$rep, s = s_count, status = r$status,
    deep = if (!is.null(D)) list(vals = values(D$plain, D$prior, D$nzeta),
      Rset = D$plain$Rset, prior_Rset = D$prior$Rset, nW = length(D$plain$W),
      prior_nW = length(D$prior$W), rules = D$plain$rules, prior_rules = D$prior$rules),
    main = list(vals = values(m, m$prior, nrow(m$grid$cvm)),
      Rset = m$Rset, prior_Rset = m$prior$Rset, nW = length(m$W), prior_nW = length(m$prior$W),
      rules = m$rules, prior_rules = m$prior$rules,
      check_ada = m$check_ada, check_uni = m$check_uni, check_uniloo = m$check_uniloo,
      prior_check_ada = m$prior$check_ada,
      warnings = length(m$warnings) + length(m$prior$warnings), seconds = r$seconds,
      grid = if (keep_grid) m$grid, prior_grid = if (keep_grid) m$prior$grid),
    long = if (!is.null(L)) list(vals = values(L$plain, L$prior, L$nzeta),
      Rset = L$plain$Rset, prior_Rset = L$prior$Rset, nW = length(L$plain$W),
      prior_nW = length(L$prior$W), rules = L$plain$rules, prior_rules = L$prior$rules,
      check_ada = L$plain$check_ada, check_uni = L$plain$check_uni,
      prior_check_ada = L$prior$check_ada, nz_main = L$nz_main, nzeta = L$nzeta,
      grid_cvm = L$plain$grid$cvm, thr = L$plain$Rset[["ref_cvm"]] + L$plain$Rset[["ref_se"]]))
}
R <- list()
for (s in names(files)) {
  fs <- files[[s]]
  R[[s]] <- c(list(slim(readRDS(fs[1]), TRUE)),
    map_files(fs[-1], function(r) slim(r, FALSE), NCORES))
  R[[s]] <- R[[s]][!vapply(R[[s]], is.null, TRUE)]
  R[[s]] <- R[[s]][vapply(R[[s]], function(x) identical(x$status, "ok"), TRUE)]
  message(sprintf("  %-50s %4d replicates", s, length(R[[s]])))
}

## ------------------------------------------------------------ original summaries
grids <- c("main", "long", "deep")
per_rep <- bind(lapply(names(R), function(s) bind(lapply(R[[s]], function(x) {
  bind(lapply(grids, function(g) {
    if (is.null(x[[g]])) return(NULL)
    v <- x[[g]]$vals
    data.frame(setting = s, grid = g, rep = x$rep, method = rownames(v), signif(v, 7),
      row.names = NULL, stringsAsFactors = FALSE)
  }))
}))))
write_gz(per_rep, file.path(OUT_DIR, "replicate_metrics.csv.gz"))

long <- bind(lapply(names(R), function(s) bind(lapply(grids, function(g) {
  X <- Filter(Negate(is.null), lapply(R[[s]], function(x) x[[g]]$vals))
  if (!length(X)) return(NULL)
  A <- simplify2array(X)
  ada <- A["plain_ada0", "rpe", ]
  bind(lapply(METHODS$key, function(k) {
    data.frame(setting = s, grid = g, method = k, label = METHODS$label[METHODS$key == k],
      metric = c(METRICS, "rpe_minus_ada0"),
      mean = c(apply(A[k, , , drop = FALSE], 2, fmean), fmean(A[k, "rpe", ] - ada)),
      se = c(apply(A[k, , , drop = FALSE], 2, mc_se), mc_se(A[k, "rpe", ] - ada)),
      reps = c(apply(is.finite(A[k, , , drop = FALSE]), 2, sum),
               sum(is.finite(A[k, "rpe", ] - ada))), stringsAsFactors = FALSE)
  }))
}))))
write_csv(long, file.path(OUT_DIR, "summary_long.csv"))

rset <- bind(lapply(names(R), function(s) bind(lapply(grids, function(g) {
  Y <- Filter(Negate(is.null), lapply(R[[s]], `[[`, g))
  if (!length(Y)) return(NULL)
  one <- function(variant) {
    S <- t(sapply(Y, function(y) if (variant == "plain") y$Rset else y$prior_Rset))
    ada_rev <- sapply(Y, function(y)
      rule_row(if (variant == "plain") y$rules else y$prior_rules, "ada0")[["rev"]])
    orc <- t(sapply(Y, function(y) {
      rule_row(if (variant == "plain") y$rules else y$prior_rules, "orc_rev")
    }))
    data.frame(setting = s, grid = g, variant = variant, reps = length(Y),
      reps_ada_rev = sum(ada_rev > 0), ref_is_ada = mean(S[, "ref_is_ada"]),
      set_size = mean(S[, "size"]), set_share_grid = mean(S[, "frac_grid"]),
      share_fewer_badtw = mean(S[, "share_fewer_badtw"]), share_better = mean(S[, "share_better"]),
      p_member_fixes_all_rev = mean(orc[ada_rev > 0, "rev"] == 0),
      share_members_fix_all_rev = fmean(S[ada_rev > 0, "share_Wsig_fixed"]),
      p_member_true_sign = mean(S[ada_rev > 0, "max_Wsig_true"] > 0),
      se_rpe_units = mean(S[, "thr_se"]), share_fewer_rev = mean(S[, "share_fewer_rev"]),
      share_badtw0 = mean(S[, "share_badtw0"]), share_true = mean(S[, "share_Wsig_true"]),
      min_badtw = mean(S[, "min_badtw"]), max_recovered = mean(S[, "max_Wsig_true"]),
      worst_rpe = mean(S[, "worst_rpe"]), excess_uni = mean(S[, "excess_uni"]),
      ref_cvm = mean(S[, "ref_cvm"]), ref_se = mean(S[, "ref_se"]), stringsAsFactors = FALSE)
  }
  rbind(one("plain"), one("prior"))
}))))
write_csv(rset, file.path(OUT_DIR, "rashomon_set.csv"))

FATE_KEYS <- grep("^(plain|prior)_", METHODS$key, value = TRUE)
fate <- bind(lapply(names(R), function(s) bind(lapply(grids, function(g) {
  Y <- Filter(Negate(is.null), lapply(R[[s]], `[[`, g))
  if (!length(Y)) return(NULL)
  bind(lapply(FATE_KEYS, function(k) {
    A <- t(sapply(Y, function(y) y$vals[k, ]))
    pri <- startsWith(k, "prior_")
    ada <- t(sapply(Y, function(y) y$vals[if (pri) "prior_ada0" else "plain_ada0", ]))
    nW_null <- sapply(Y, function(y) if (pri) y$prior_nW else y$nW) - ada[, "rev"]
    data.frame(setting = s, grid = g, method = k, reps = length(Y),
      ada_rev_total = sum(ada[, "rev"]), rev_to_true = sum(A[, "Wsig_true"]),
      rev_to_zero = sum(A[, "Wsig_zero"]),
      rev_still = sum(ada[, "rev"]) - sum(A[, "Wsig_true"]) - sum(A[, "Wsig_zero"]),
      ada_fp_total = sum(nW_null), fp_to_zero = sum(A[, "Wnull_zero"]),
      new_wrong_total = sum(A[, "new_wrong"]),
      correct_lost = sum(A[, "correct_lost"]), correct_gained = sum(A[, "correct_gained"]),
      new_reversals = sum(A[, "new_reversals"]), new_fp = sum(A[, "new_fp"]),
      lost_to_zero = sum(A[, "lost_to_zero"]), lost_to_reversal = sum(A[, "lost_to_reversal"]),
      stringsAsFactors = FALSE)
  }))
}))))
write_csv(fate, file.path(OUT_DIR, "sign_fate.csv"))

endpoint <- bind(lapply(names(R), function(s) {
  Y <- R[[s]]
  ca <- t(sapply(Y, function(x) x$main$check_ada))
  cu <- t(sapply(Y, function(x) x$main$check_uni))
  cl <- t(sapply(Y, function(x) x$main$check_uniloo))
  pa <- t(sapply(Y, function(x) x$main$prior_check_ada))
  la <- t(sapply(Y, function(x) x$long$check_ada))
  data.frame(setting = s, reps = length(Y),
    ada_rpe_base = mean(ca[, "rpe_base"]), ada_rpe_row = mean(ca[, "rpe_suni"]),
    ada_dist = mean(ca[, "dist"]), ada_dist_max = max(ca[, "dist"]),
    ada_sign_disagree = mean(ca[, "sign_disagree"]),
    ada_oracle_base = mean(ca[, "oracle_base"]), ada_oracle_row = mean(ca[, "oracle_suni"]),
    prior_ada_dist = mean(pa[, "dist"]),
    long_ada_rpe_row = mean(la[, "rpe_suni"]), long_ada_dist = mean(la[, "dist"]),
    long_ada_dist_max = max(la[, "dist"]),
    uni_rpe_base = mean(cu[, "rpe_base"]), uni_rpe_row = mean(cu[, "rpe_suni"]),
    uni_dist = mean(cu[, "dist"]), uni_sign_disagree = mean(cu[, "sign_disagree"]),
    uni_oracle_base = mean(cu[, "oracle_base"]), uni_oracle_row = mean(cu[, "oracle_suni"]),
    uniloo_rpe_base = mean(cl[, "rpe_base"]), uniloo_oracle_base = mean(cl[, "oracle_base"]),
    warnings = sum(sapply(Y, function(x) x$main$warnings)),
    seconds_main = mean(sapply(Y, function(x) x$main$seconds[["main"]])),
    seconds_long = mean(sapply(Y, function(x) x$main$seconds[["long"]])),
    seconds_core = mean(sapply(Y, function(x) x$main$seconds[["core"]])),
    stringsAsFactors = FALSE)
}))
write_csv(endpoint, file.path(OUT_DIR, "endpoint_check.csv"))

PAIRS5 <- list(c("plain_anch05", "plain_ada05"), c("plain_anch1", "plain_ada1"),
  c("plain_orc_tw", "plain_orc_tw0"), c("prior_anch1", "plain_ada1"),
  c("plain_cv1se", "plain_ada1"), c("plain_cvmin", "plain_ada0"),
  c("prior_cvmin", "prior_ada0"), c("prior_anch05", "prior_ada05"),
  c("prior_anch1", "prior_ada1"), c("prior_cv1se", "prior_ada1"),
  c("prior_orc_tw", "prior_orc_tw0"), c("prior_anch1", "plain_anch1"))
PMET <- c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp", "correct")
paired5 <- bind(lapply(names(R), function(s) bind(lapply(grids, function(g) {
  Y <- Filter(Negate(is.null), lapply(R[[s]], `[[`, g))
  if (!length(Y)) return(NULL)
  bind(lapply(PAIRS5, function(pr) {
    D <- t(sapply(Y, function(y) y$vals[pr[1], PMET] - y$vals[pr[2], PMET]))
    data.frame(setting = s, grid = g, method = pr[1], versus = pr[2], metric = PMET,
      mean = colMeans(D), se = apply(D, 2, mc_se), n = nrow(D), stringsAsFactors = FALSE)
  }))
}))))
write_csv(paired5, file.path(OUT_DIR, "paired_vs_adalasso_path.csv"))

gridend <- bind(lapply(names(R), function(s) {
  Y <- R[[s]]
  e <- t(sapply(Y, function(x) {
    nzm <- x$long$nz_main
    nzl <- x$long$nzeta
    rm <- x$main$rules
    rl <- x$long$rules
    inR <- !is.na(x$long$grid_cvm) & x$long$grid_cvm <= x$long$thr
    c(main_ada0_at_end = rm["ada0", "k"] == nzm, main_cvmin_at_end = rm["cvmin", "k"] == nzm,
      main_cv1se_at_end = rm["cv1se", "k"] == nzm, main_anch1_at_end = rm["anch1", "k"] == nzm,
      main_ada0_at_top = rm["ada0", "k"] == 1,
      prior_main_ada0_at_end = x$main$prior_rules["ada0", "k"] == nzm,
      long_ada0_in_ext = rl["ada0", "k"] > nzm, long_cvmin_in_ext = rl["cvmin", "k"] > nzm,
      long_anch1_in_ext = rl["anch1", "k"] > nzm,
      long_ada0_at_end = rl["ada0", "k"] == nzl, long_cvmin_at_end = rl["cvmin", "k"] == nzl,
      long_1se_set_in_ext = any(inR[-seq_len(nzm), ]),
      long_1se_set_ext_share = sum(inR[-seq_len(nzm), ]) / max(1, sum(inR)))
  }))
  data.frame(setting = s, reps = nrow(e), t(colMeans(e)), stringsAsFactors = FALSE)
}))
write_csv(gridend, file.path(OUT_DIR, "grid_end.csv"))

## ------------------------------------------------------------ core panel
colc <- collect(files, function(r) list(core = r$core), NCORES)
cids <- unique(colc$sel$id)
cpairs <- make_pairs(list(
  pair_df(id = setdiff(cids, "suni_uni.min"), ref = "suni_uni.min"),
  pair_df(id = grep("^suni_", cids, value = TRUE), ref = "adalasso_uni.min"),
  pair_df(id = setdiff(cids, "lasso.min"), ref = "lasso.min")), cids)
csumm <- write_standard(OUT_DIR, colc, cpairs, prefix = "core_")

## ------------------------------------------------------------ reuse check
arch_file <- file.path(STUDY_DIR, "archived", "rashomon_replicate_metrics_mixD_snr5.csv.gz")
if (file.exists(arch_file) && "mixD_snr5" %in% names(R)) {
  arch <- utils::read.csv(arch_file, stringsAsFactors = FALSE)
  new <- per_rep[per_rep$setting == "mixD_snr5" & per_rep$grid == "main", ]
  m <- merge(arch, new, by = c("setting", "rep", "method"), suffixes = c(".archived", ".new"))
  if (nrow(m)) {
    mets <- intersect(c("rpe", "rev", "bad_tw", "conf_ok", "zero", "fp", "df", "new_wrong",
      "Wsig_true", "Wsig_zero", "Wnull_zero"), names(arch))
    reuse <- bind(lapply(split(m, m$method), function(d) {
      data.frame(setting = "mixD_snr5", method = d$method[1], reps = nrow(d),
        rpe_archived = mean(d$rpe.archived), rpe_new = mean(d$rpe.new),
        max_abs_diff = max(vapply(mets, function(v) {
          max(abs(d[[paste0(v, ".archived")]] - d[[paste0(v, ".new")]]), na.rm = TRUE)
        }, 0)), stringsAsFactors = FALSE)
    }))
    reuse$identical <- reuse$max_abs_diff < 1e-5
    write_csv(reuse, file.path(OUT_DIR, "reuse_check.csv"))
  }
}

## ------------------------------------------------------------ tables
md <- c("# Study 5 (Rashomon region): tables", "",
  "Mean (Monte Carlo SE). RPE: population. 'adaptive path' = the tau = 0 column of",
  "the univariate suni2D grid (negative-threshold grid, 100 zeta x 20 tau positions;",
  "long and deep extend to 1e-6 and 1e-8 times zeta_max). Anchored and adaptive rules use",
  "the smaller plain endpoint minimum and its SE. Package 1-SE uses the 2-D minimum and its SE.",
  "Every prior or true-direction fit is oracle-assisted. Oracle selections also use the truth.",
  "Sign transitions use each variant's own adaptive minimum. Generated by summarize_linear.R.", "")
KEY_ROWS <- c("adalasso_uni", "plain_ada0", "plain_ada1", "plain_cvmin", "plain_cv1se",
  "plain_anch1", "plain_anch05", "prior_anch1", "uniLasso", "uniLasso_loo",
  "plain_orc_tw0", "plain_orc_tw")
for (s in names(R)) {
  for (g in grids) {
    z <- long[long$setting == s & long$grid == g, ]
    if (!nrow(z)) next
    cell <- function(k, m, d = 3) {
      v <- z[z$method == k & z$metric == m, ]
      if (nrow(v)) mean_se(v$mean, v$se, d) else ""
    }
    tab <- data.frame(selection = METHODS$label[match(KEY_ROWS, METHODS$key)],
      RPE = vapply(KEY_ROWS, cell, "", m = "rpe"),
      correct = vapply(KEY_ROWS, cell, "", m = "correct", d = 2),
      reversed = vapply(KEY_ROWS, cell, "", m = "rev", d = 2),
      omitted = vapply(KEY_ROWS, cell, "", m = "zero", d = 2),
      fp = vapply(KEY_ROWS, cell, "", m = "fp", d = 2), stringsAsFactors = FALSE)
    md <- c(md, paste0("## ", s, " (", g, " grid; ", z$reps[1], " replicates)"), "", md_table(tab))
  }
  cz <- csumm[csumm$setting == s & csumm$metric %in% c("rpe", "correct", "reversed", "omitted", "fp"), ]
  if (nrow(cz)) {
    sel <- c("lasso.min", "lasso.1se", "adalasso_uni.min", "adalasso_uni.1se",
      "adalasso_lasso.min", "uniLasso_loo.min", "asymLASSO.min", "suni_uni.min", "suni_uni.1se",
      "suni_lasso.min", "suni_enet.min", "suni_ridge.min", "suni_relaxed.min")
    cell2 <- function(id, m, d = 3) {
      v <- cz[cz$id == id & cz$metric == m, ]
      if (nrow(v)) mean_se(v$mean, v$se, d) else ""
    }
    md <- c(md, paste0("## ", s, ": core panel (rectangular suni2D grid, own rules)"), "",
      md_table(data.frame(selection = sel, RPE = vapply(sel, cell2, "", m = "rpe"),
        correct = vapply(sel, cell2, "", m = "correct", d = 2),
        reversed = vapply(sel, cell2, "", m = "reversed", d = 2),
        omitted = vapply(sel, cell2, "", m = "omitted", d = 2),
        fp = vapply(sel, cell2, "", m = "fp", d = 2), stringsAsFactors = FALSE)))
  }
  fz <- fate[fate$setting == s & fate$grid == "main", ]
  if (nrow(fz)) {
    md <- c(md, paste0("## ", s, ": fate of the coefficients wrong at the adaptive path's minimum (main grid, totals over replicates)"),
      "", md_table(data.frame(selection = fz$method, reversed_at_ada0 = fz$ada_rev_total,
        to_true_sign = fz$rev_to_true, to_zero = fz$rev_to_zero, still_reversed = fz$rev_still,
        fp_at_ada0 = fz$ada_fp_total, fp_to_zero = fz$fp_to_zero, new_errors = fz$new_wrong_total,
        correct_lost = fz$correct_lost, correct_gained = fz$correct_gained, stringsAsFactors = FALSE)))
  }
}
ge <- gridend
md <- c(md, "## Grid ends (share of replicates)", "",
  md_table(data.frame(setting = ge$setting, reps = ge$reps,
    `tau=0 min at smallest zeta (main)` = f2(ge$main_ada0_at_end, 3),
    `2-D min at smallest zeta (main)` = f2(ge$main_cvmin_at_end, 3),
    `tau=0 min in extension (long)` = f2(ge$long_ada0_in_ext, 3),
    `tau=0 min at end of long grid` = f2(ge$long_ada0_at_end, 3),
    `1-SE region reaches extension` = f2(ge$long_1se_set_in_ext, 3),
    check.names = FALSE, stringsAsFactors = FALSE)))
writeLines(md, file.path(OUT_DIR, "tables.md"))

## ------------------------------------------------------------ figures
fig_dir <- file.path(OUT_DIR, "figures")
dir.create(fig_dir, showWarnings = FALSE)
for (s in names(R)) {
  x <- R[[s]][[1]]
  gr <- x$main$grid
  if (is.null(gr)) next
  thr <- x$main$Rset[["ref_cvm"]] + x$main$Rset[["ref_se"]]
  rules <- x$main$rules
  panels <- list(`validation loss (CV)` = gr$cvm, `population RPE` = gr$met$rpe,
    `reversed signals` = gr$met$rev,
    `correctly signed signals` = x$s - gr$met$rev - gr$met$zero,
    `false positives` = gr$met$fp)
  grDevices::pdf(file.path(fig_dir, paste0("region_", s, ".pdf")), width = 11, height = 8.5)
  graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
  nz <- nrow(gr$cvm)
  na <- ncol(gr$cvm)
  marks <- c(ada0 = 1, uniInf = 2, cvmin = 8, cv1se = 3, anch1 = 17, ada1 = 4)
  for (nm in names(panels)) {
    M <- panels[[nm]]
    if (nm %in% c("validation loss (CV)", "population RPE")) {
      ## the null-model end dominates the scale: cap at the median cell
      cap <- stats::quantile(M, 0.5, na.rm = TRUE)
      M <- pmin(M, cap)
    }
    graphics::image(seq_len(na), seq_len(nz), t(M), xlab = "tau position (1 = Inf ... last = 0)",
      ylab = "zeta index (1 = largest)", main = nm, ylim = c(nz + 0.5, 0.5),
      col = grDevices::hcl.colors(40, "viridis"))
    graphics::contour(seq_len(na), seq_len(nz), t(!is.na(gr$cvm) & gr$cvm <= thr) * 1,
      levels = 0.5, add = TRUE, drawlabels = FALSE, col = "white", lwd = 2)
    for (k in names(marks)) {
      graphics::points(rules[k, "a"], rules[k, "k"], pch = marks[[k]], col = "red", cex = 1.6,
        lwd = 2)
    }
  }
  graphics::plot.new()
  graphics::legend("center", c("1-SE region (white outline)", "tau = 0 column CV min",
    "tau = Inf column CV min", "2-D CV min", "package 1-SE", "anchored 1-SE",
    "adaptive path 1-SE"), pch = c(NA, marks), col = c("white", rep("red", 6)), lwd = c(2, rep(NA, 6)),
    bg = "grey60", cex = 0.9)
  graphics::mtext(paste0(s, ", replicate ", x$rep, " (main grid)"), outer = TRUE, cex = 1.1)
  grDevices::dev.off()
}
grDevices::pdf(file.path(fig_dir, "replicates.pdf"), width = 11, height = 8.5)
for (s in names(R)) {
  keys <- c("adalasso_uni", "plain_ada0", "plain_ada1", "plain_cvmin", "plain_cv1se",
    "plain_anch1", "prior_anch1")
  V <- lapply(R[[s]], function(x) x$main$vals[keys, ])
  graphics::par(mfrow = c(2, 2), mar = c(9, 4, 2.5, 1), oma = c(0, 0, 2, 0))
  for (m in c("rpe", "correct", "rev", "fp")) {
    M <- sapply(V, function(v) v[, m])
    graphics::boxplot(t(M), names = keys, las = 2, main = m, col = "grey85")
    graphics::points(seq_along(keys), rowMeans(M), pch = 18, col = "red", cex = 1.4)
  }
  graphics::mtext(paste(s, "- replicate-level values (main grid; red = mean)"), outer = TRUE)
}
grDevices::dev.off()
