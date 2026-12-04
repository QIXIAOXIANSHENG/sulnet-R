## Baseline panel for the sign-prior robustness study
## (inst/simulation/sign_prior_robustness): settings m1_snr1, m6, boston and
## cps, replicates 1-200.
##
## One task = one archived replicate. The data, folds and priors are
## regenerated from the study's seeds; the four baselines are refitted (CV
## minimum and 1-SE). For every archived suni2D fit (28 prior scenario x
## interface combinations) the full-data suni2D grid is refitted, so the
## coefficients -- and the coefficient SSE -- of any grid cell are available.
## Scored cells: the fit's own CV minimum and 1-SE choice (archived), and two
## cells inside the best honest baseline cutoff (lowest CV minimum among
## lasso, adalasso_uni and adalasso_lasso, plus its SE):
##   agree  fewest nonzero estimates opposite to a supplied sign, then the
##          lowest CV loss (uses only the prior and CV)
##   truth  most correctly signed signals, then fewest reversed signals,
##          fewest false positives, lowest CV loss (an oracle: what the
##          eligible part of the grid contains)
## Checks: the refitted lasso / adalasso_uni / uniLasso CV minima and the
## refitted grid cells must reproduce the archived RPEs and CV losses.
ROB <- file.path(ROOT, "sign_robustness")
source(file.path(ROB, "robust_lib.R"))
source(file.path(ROB, "robust_settings.R"))
REAL <- load_real(ROB)
ROB_SETTINGS <- c("m1_snr1", "m6", "boston", "cps")

study_tasks <- function() {
  tk <- expand.grid(rep = FORMAL_REPS, id = ROB_SETTINGS, stringsAsFactors = FALSE)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  tk$archive <- file.path(ROB, "results", "reps", paste0(tk$name, ".rds"))
  tk$cost <- c(m1_snr1 = 2e4, m6 = 1e5, boston = 3e3, cps = 4e3)[tk$id]
  tk
}

refit_full <- function(x, y, pr, interface) {
  extra <- switch(interface,
    none = list(),
    sign = list(beta = sign_prior_fun(pr)(x, y), prior.anchor = "median"),
    max = list(beta = pr, prior.anchor = "max"),
    max_sp = list(beta = pr, prior.anchor = "max", sign.penalty = "prior"))
  suppressWarnings(do.call(sulnet::suni2D, c(list(x = x, y = y), SUNI_COMMON, extra)))
}

study_run <- function(tk) {
  set <- SETTINGS[[tk$id]]
  q <- readRDS(tk$archive)
  stopifnot(q$rep == tk$rep)
  d <- setting_data(set, tk$rep, REAL)
  st <- sign(d$beta)
  stopifnot(identical(unname(st), unname(q$st)))
  nsig <- sum(st != 0)
  pri <- make_priors(st, set$seed + 5e5 + tk$rep)
  stopifnot(identical(pri, q$priors))
  score <- function(coef, pr) {
    coef <- as.matrix(coef)
    cnt <- sign_counts(coef, st, pr)
    data.frame(rpe = d$rpe_fun(coef), sse = colSums((coef[-1L, , drop = FALSE] - d$beta)^2),
      true = cnt[, "true"], wrong = cnt[, "wrong"], zero = nsig - cnt[, "true"] - cnt[, "wrong"],
      fp = cnt[, "fp"], viol = cnt[, "viol"], bad_follow = cnt[, "bad_follow"],
      bad_true = cnt[, "bad_true"], df = cnt[, "df"])
  }
  pan <- panel_all(d$x, d$y, d$foldid)
  bad <- !vapply(pan, is.list, TRUE)
  if (any(bad)) stop("baseline failed: ", paste(names(pan)[bad], unlist(pan[bad]), collapse = "; "))
  cuts <- panel_cutoffs(pan)
  honest <- c("lasso", "adalasso_uni", "adalasso_lasso")
  bref <- honest[which.min(cuts$min[honest])]
  best_cut <- cuts$cut[[bref]]
  rows <- list()
  zero_pr <- double(length(st))
  chk <- c()
  for (m in names(pan)) {
    sel <- panel_selections(pan[[m]])
    for (rule in names(sel)) {
      rows[[length(rows) + 1L]] <- data.frame(fit = m, rule = rule, cvm = sel[[rule]]$cvm,
        score(sel[[rule]]$coef, zero_pr), n_elig = NA_integer_)
    }
    if (m %in% rownames(q$base)) {
      chk[paste0(m, "_rpe")] <- abs(d$rpe_fun(matrix(sel$min$coef)) - q$base[m, "rpe"])
      chk[paste0(m, "_cvm")] <- abs(sel$min$cvm - q$base[m, "cvm"])
    }
  }
  for (f in names(q$fits)) {
    g <- q$fits[[f]]
    parts <- strsplit(f, ":", fixed = TRUE)[[1L]]
    pr <- if (f == "none") zero_pr else q$priors[[parts[1L]]]
    interface <- if (f == "none") "none" else parts[2L]
    full <- refit_full(d$x, d$y, pr, interface)
    nz <- length(g$zeta)
    stopifnot(isTRUE(all.equal(full$zeta, g$zeta)))
    cells <- c(min = g$sel["cvmin", "k"] + (g$sel["cvmin", "a"] - 1L) * nz,
      `1se` = g$sel["cv1se", "k"] + (g$sel["cv1se", "a"] - 1L) * nz)
    elig <- which(is.finite(g$cvm) & g$cvm <= best_cut)
    if (length(elig)) {
      cells["agree"] <- elig[order(g$counts$viol[elig], g$cvm[elig], elig)[1L]]
      cells["truth"] <- elig[order(-g$counts$true[elig], g$counts$wrong[elig], g$counts$fp[elig],
        g$cvm[elig], elig)[1L]]
    }
    for (rule in names(cells)) {
      u <- cells[[rule]]
      k <- (u - 1L) %% nz + 1L
      a <- (u - 1L) %/% nz + 1L
      coef <- c(full$gamma0[k, a], as.numeric(full$gamma[[a]][, k]))
      sc <- score(coef, pr)
      chk[paste(f, rule)] <- abs(sc$rpe - g$rpe[u])
      rows[[length(rows) + 1L]] <- data.frame(fit = f, rule = rule, cvm = g$cvm[u], sc,
        n_elig = length(elig))
    }
  }
  df <- do.call(rbind, rows)
  df <- cbind(df, membership(df$cvm, cuts))
  list(id = tk$id, rep = tk$rep, rows = df, best_ref = bref,
    cuts = data.frame(baseline = names(cuts$min), min = unname(cuts$min), se = unname(cuts$se)),
    check = chk, seconds = vapply(pan, `[[`, 0, "seconds"))
}
