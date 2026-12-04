## Formal run, Study 3 (inst/simulation/sign_prior_robustness): the
## package-default data priors (FORMAL_VARIANTS of prior_lib.R) on the designs
## m1_snr1, m6, boston and cps, replicates 1-200. No user-supplied sign is
## involved: the fits are compared with suni2D without a prior and with the
## baselines of the panel (sign_baseline_panel/results/robust_rows.csv.gz).
## The data and folds are regenerated from the study's seeds (setting_data)
## and the grid is the study's (SUNI_COMMON: negative-threshold tau grid, 20
## positions, lambda.factor 1e-4, standardize = FALSE).
ROB <- file.path(ROOT, "sign_robustness")
source(file.path(ROB, "robust_lib.R"))
source(file.path(ROB, "robust_settings.R"))
REAL <- load_real(ROB)
ROB_SETTINGS <- c("m1_snr1", "m6", "boston", "cps")
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "1:200")))
ROBUST_VARIANTS <- FORMAL_VARIANTS

study_tasks <- function() {
  tk <- expand.grid(rep = REPS, id = ROB_SETTINGS, stringsAsFactors = FALSE)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  tk$cost <- c(m1_snr1 = 2e4, m6 = 1e5, boston = 3e3, cps = 4e3)[tk$id]
  tk
}

study_run <- function(tk) {
  set <- SETTINGS[[tk$id]]
  d <- setting_data(set, tk$rep, REAL)
  st <- sign(d$beta)
  nsig <- sum(st != 0)
  zero_pr <- double(length(st))
  common <- SUNI_COMMON[setdiff(names(SUNI_COMMON), "method")]
  rows <- list()
  priors <- list()
  warns <- list()
  for (v in ROBUST_VARIANTS) {
    t0 <- proc.time()[["elapsed"]]
    cv <- tryCatch(fit_variant(v, d$x, d$y, d$foldid, common), error = function(e) conditionMessage(e))
    sec <- proc.time()[["elapsed"]] - t0
    if (is.character(cv)) {
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = c("min", "1se"), cvm = NA,
        seconds = sec, error = cv)
      next
    }
    pi <- prior_info(cv)
    for (rule in c("min", "1se")) {
      sel <- cv[[if (rule == "min") "cv.min" else "cv.1se"]]
      ka <- cell_index(cv, sel)
      coef <- matrix(cell_coef(cv, sel))
      cnt <- sign_counts(coef, st, zero_pr)
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = rule, cvm = cell_cvm(cv, sel),
        zeta_idx = ka[["k"]], tau_col = ka[["a"]], rpe = d$rpe_fun(coef),
        sse = sum((coef[-1L] - d$beta)^2), true = cnt[, "true"], wrong = cnt[, "wrong"],
        zero = nsig - cnt[, "true"] - cnt[, "wrong"], fp = cnt[, "fp"], df = cnt[, "df"],
        prior_nnz = pi[["prior_nnz"]], prior_lambda = pi[["prior_lambda"]], prior_kappa = pi[["prior_kappa"]],
        seconds = if (rule == "min") sec else NA_real_, error = NA_character_)
    }
    if (!is.null(cv$suni2D.fit$prior)) priors[[v]] <- cv$suni2D.fit$prior$coef
    if (length(cv$warnings)) warns[[v]] <- cv$warnings
  }
  cols <- unique(unlist(lapply(rows, names)))
  df <- do.call(rbind, lapply(rows, function(r) {
    for (m in setdiff(cols, names(r))) r[[m]] <- NA
    r[cols]
  }))
  list(id = tk$id, rep = tk$rep, rows = df, priors = priors, warnings = warns, beta = d$beta)
}
