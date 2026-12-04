## Baseline panel for the sign-Rashomon study (inst/simulation/linear_sign_rashomon):
## the 20 designed settings (replicates 101-300) and the 16 designs of the
## correlation-matrix pilot (semisynth/, replicates 101-120).
##
## One task = one archived replicate. The data and folds are regenerated from
## the study's seeds; the four baselines are refitted (CV minimum and 1-SE);
## the archived suni2D selections (plain grid and true-sign grid) are read
## from the replicate file. Every selection is scored against the truth
## (exact population RPE, coefficient SSE, the fate of every positive,
## negative and null coefficient) and its CV loss tested against each
## baseline's cutoff. Checks: the refitted adalasso_uni and uniLasso CV-minimum
## coefficients must equal the archived ones.
RASH <- file.path(ROOT, "sign_rashomon")
SS_DIR <- file.path(RASH, "semisynth")
source(file.path(SS_DIR, "semisynth_lib.R"))   # sources ../sign_rashomon_lib.R
source(file.path(RASH, "sign_rashomon_settings.R"))
PILOT <- readRDS(file.path(SS_DIR, "results", "pilot_designs.rds"))

## archived suni2D selections kept in the panel
SUNI_RULES <- c("cvmin", "cv1se", "anch1", "ada0", "ada1", "uniInf", "orc_rev", "orc_tw")

study_tasks <- function() {
  main <- expand.grid(rep = FORMAL_REPS, id = names(designs), stringsAsFactors = FALSE)
  main$kind <- rep("main", nrow(main))
  pil <- expand.grid(rep = 101:120, id = names(PILOT), stringsAsFactors = FALSE)
  pil$kind <- rep("pilot", nrow(pil))
  tk <- rbind(main, pil)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  tk$archive <- ifelse(tk$kind == "main",
    file.path(RASH, "results", "reps", paste0(tk$name, ".rds")),
    file.path(SS_DIR, "results", "pilot", paste0(tk$name, ".rds")))
  tk$cost <- vapply(seq_len(nrow(tk)), function(i) {
    des <- if (tk$kind[i] == "main") designs[[tk$id[i]]] else PILOT[[tk$id[i]]]
    as.numeric(des$n) * if (is.null(des$Sigma)) des$p else ncol(des$Sigma)
  }, 0)
  tk
}

## Fates of the coefficients of coef ((p + 1) x K, intercept first) under the
## truth of d (from design_data()).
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
  des <- if (tk$kind == "main") designs[[tk$id]] else PILOT[[tk$id]]
  r <- readRDS(tk$archive)
  stopifnot(r$rep == tk$rep)
  d <- design_data(des, tk$rep, des$seed)
  stopifnot(isTRUE(all.equal(unname(d$beta), unname(r$beta))))
  pan <- panel_all(d$x, d$y, d$foldid)
  bad <- !vapply(pan, is.list, TRUE)
  if (any(bad)) stop("baseline failed: ", paste(names(pan)[bad], unlist(pan[bad]), collapse = "; "))
  cuts <- panel_cutoffs(pan)
  rows <- list()
  for (m in names(pan)) {
    sel <- panel_selections(pan[[m]])
    for (rule in names(sel)) {
      rows[[length(rows) + 1L]] <- data.frame(method = m, rule = rule, cvm = sel[[rule]]$cvm,
        fates(sel[[rule]]$coef, d))
    }
  }
  rows[[length(rows) + 1L]] <- data.frame(method = "uniLasso_loo", rule = "min", cvm = NA_real_,
    fates(r$base_coef[, "uniLasso_loo"], d))
  for (g in c("plain", "prior")) {
    obj <- if (g == "plain") r else r$prior
    rn <- rownames(obj$rules)
    for (rule in intersect(SUNI_RULES, rn)) {
      j <- match(rule, rn)
      rows[[length(rows) + 1L]] <- data.frame(method = paste0("suni2D_", g), rule = rule,
        cvm = obj$rules[j, "cvm"], fates(obj$rule_coef[, j], d))
    }
  }
  df <- do.call(rbind, rows)
  df <- cbind(df, membership(df$cvm, cuts))
  matched <- r$Rset[["ref_cvm"]] + r$Rset[["ref_se"]]
  df$in_matched <- as.integer(df$cvm <= matched)
  ## checks against the archive
  chk <- c(
    ada_coef = max(abs(pan$adalasso_uni$path[, pan$adalasso_uni$imin] - r$base_coef[, "adalasso_uni"])),
    uni_coef = max(abs(pan$uniLasso$path[, pan$uniLasso$imin] - r$base_coef[, "uniLasso"])),
    rpe_plain_cvmin = abs(df$rpe[df$method == "suni2D_plain" & df$rule == "cvmin"] -
      r$rules["cvmin", "rpe"]),
    rpe_prior_cv1se = abs(df$rpe[df$method == "suni2D_prior" & df$rule == "cv1se"] -
      r$prior$rules["cv1se", "rpe"]))
  list(id = tk$id, rep = tk$rep, kind = tk$kind, rows = df,
    cuts = data.frame(baseline = names(cuts$min), min = unname(cuts$min), se = unname(cuts$se)),
    matched = c(cut = matched, ref_is_ada = r$Rset[["ref_is_ada"]]),
    check = chk, seconds = vapply(pan, `[[`, 0, "seconds"))
}
