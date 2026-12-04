## Study 1 of the sign-prior report: the 17 designed sign-conflict settings
## (inst/simulation/linear_sign_rashomon), replicates PRIOR_REPS (101-130 by
## default). The data and folds are regenerated from the study's seeds, so
## the fits pair with the archived panel rows (rashomon_rows.csv.gz). The
## grid is the study's: tau.grid = "negative_threshold", 20 positions,
## lambda.factor 1e-4.
RASH <- file.path(ROOT, "sign_rashomon")
source(file.path(RASH, "sign_rashomon_lib.R"))
source(file.path(RASH, "sign_rashomon_settings.R"))
REPORT_SETTINGS <- setdiff(names(designs), c("mixS_snr5_rect", "mixD_snr10_lf6", "mixD_snr20_lf6"))
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "101:130")))

study_tasks <- function() {
  tk <- expand.grid(rep = REPS, id = REPORT_SETTINGS, stringsAsFactors = FALSE)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  tk$cost <- vapply(tk$id, function(i) as.numeric(designs[[i]]$n) * designs[[i]]$p, 0)
  tk
}

## Fates of the coefficients (intercept first) under the truth of d, as in
## sign_baseline_panel/task_rashomon.R
fates <- function(coef, d) {
  coef <- as.matrix(coef)
  a0 <- coef[1L, ]
  G <- coef[-1L, , drop = FALSE]
  b <- d$beta
  sb <- sign(b)
  sg <- sign(G)
  cnt <- function(mask, cond) {
    if (!any(mask)) return(rep(0, ncol(G)))
    colSums(cond[mask, , drop = FALSE])
  }
  conf <- seq_along(b) %in% d$conflict
  data.frame(
    rpe = (a0^2 + quad_form(G - b, d$blk)) / d$sigma^2,
    sse = colSums((G - b)^2),
    pos_ok = cnt(sb > 0, sg > 0), pos_0 = cnt(sb > 0, sg == 0), pos_rev = cnt(sb > 0, sg < 0),
    neg_ok = cnt(sb < 0, sg < 0), neg_0 = cnt(sb < 0, sg == 0), neg_rev = cnt(sb < 0, sg > 0),
    null_pos = cnt(sb == 0, sg > 0), null_neg = cnt(sb == 0, sg < 0),
    conf_ok = cnt(conf, sg == sb), conf_0 = cnt(conf, sg == 0), conf_rev = cnt(conf, sg == -sb),
    df = colSums(sg != 0))
}

study_run <- function(tk) {
  des <- designs[[tk$id]]
  d <- design_data(des, tk$rep, des$seed)
  lf <- if (is.null(des$lambda.factor)) SULNET_LMR else des$lambda.factor
  tg <- if (is.null(des$tau.grid)) "negative_threshold" else des$tau.grid
  common <- list(standardize = FALSE, lambda.factor = lf, tau.grid = tg, ntau = 20L)
  rows <- list()
  priors <- list()
  warns <- list()
  for (v in DESIGNED_VARIANTS) {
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
      rows[[length(rows) + 1L]] <- data.frame(method = v, rule = rule, cvm = cell_cvm(cv, sel),
        zeta_idx = ka[["k"]], tau_col = ka[["a"]], fates(cell_coef(cv, sel), d),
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
  list(id = tk$id, rep = tk$rep, rows = df, priors = priors, warnings = warns,
    beta = d$beta)
}
