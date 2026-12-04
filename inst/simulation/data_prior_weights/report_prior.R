## Tables of the data-derived prior study -> results/report_tables.md
##   Rscript inst/simulation/data_prior_weights/report_prior.R   (package root)
## Inputs: results/designed_rows.csv.gz and results/semisynth_rows.csv.gz
## (collect_prior.R on Argon), the archived baseline panel
## (../sign_baseline_panel/results) for the same replicates, and
## results/designed_priors.rds for the first-stage sign diagnostics.
HERE <- "inst/simulation/data_prior_weights"
PANEL <- "inst/simulation/sign_baseline_panel/results"
rd <- function(f) read.csv(gzfile(f), stringsAsFactors = FALSE)
## rows of a study and, when collected, of its round 2 (<study>2_rows)
rd2 <- function(study) {
  a <- rd(file.path(HERE, "results", paste0(study, "_rows.csv.gz")))
  f2 <- file.path(HERE, "results", paste0(study, "2_rows.csv.gz"))
  if (!file.exists(f2)) return(a)
  b <- rd(f2)
  for (m in setdiff(names(a), names(b))) b[[m]] <- NA
  for (m in setdiff(names(b), names(a))) a[[m]] <- NA
  rbind(a, b[names(a)])
}
out <- character()
put <- function(...) out <<- c(out, paste0(...))
fmt <- function(x, d = 3) formatC(x, digits = d, format = "f")
md_table <- function(df, digits = 3) {
  df[] <- lapply(df, function(v) if (is.numeric(v)) ifelse(is.na(v), "", fmt(v, digits)) else v)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

NEW <- c("uni", "lasso_max", "lasso_max_sp", "lasso_med", "lasso_none", "lasso_none_sp",
  "ridge_max", "ridge_med", "ridge_none", "lasso_max_std", "ridge_max_std",
  "lasso_none_1se", "lasso_max_1se", "ridge_1se", "lasso_excl", "enet_none", "enet_max",
  "relaxed_none", "relaxed_max", "theory_lasso_none", "theory_lasso_max", "theory_ridge_none")
BASE <- c("lasso", "adalasso_uni", "adalasso_lasso", "uniLasso")

## per-design paired comparison of metric m between fits a and b (each a
## "method/rule" key): lower / within / higher at +-1 SE, and the GM ratio
paired <- function(d, a, b, m, k = 1) {
  A <- d[d$key == a, c("id", "rep", m)]
  B <- d[d$key == b, c("id", "rep", m)]
  x <- merge(A, B, by = c("id", "rep"))
  x <- x[is.finite(x[[3]]) & is.finite(x[[4]]), ]
  per <- do.call(rbind, lapply(split(x, x$id), function(z) {
    dd <- z[[3]] - z[[4]]
    data.frame(id = z$id[1], md = mean(dd), se = sd(dd) / sqrt(nrow(z)),
      ma = mean(z[[3]]), mb = mean(z[[4]]))
  }))
  per$se[is.na(per$se)] <- 0
  cls <- ifelse(per$md < -k * per$se, "lower", ifelse(per$md > k * per$se, "higher", "within"))
  r <- per$ma / per$mb
  c(lower = sum(cls == "lower"), within = sum(cls == "within"), higher = sum(cls == "higher"),
    gm = exp(mean(log(r[is.finite(log(r))]))), md = mean(per$md))
}
lwh <- function(v) sprintf("%d / %d / %d (%.3f)", v[["lower"]], v[["within"]], v[["higher"]], v[["gm"]])

summ <- function(d, keys, metrics) {
  do.call(rbind, lapply(keys, function(k) {
    z <- d[d$key == k, ]
    pd <- aggregate(z[metrics], list(id = z$id), mean, na.rm = TRUE)
    data.frame(fit = k, as.list(colMeans(pd[metrics])), check.names = FALSE)
  }))
}
cmp_rows <- function(d, pairs, m) {
  do.call(rbind, lapply(pairs, function(p) {
    data.frame(first = p[1], second = p[2], result = lwh(paired(d, p[1], p[2], m)))
  }))
}
HEAD <- list(c("lasso_max", "lasso_med"), c("lasso_max", "lasso_none"), c("lasso_none", "lasso_med"),
  c("lasso_max_sp", "lasso_max"), c("lasso_none_sp", "lasso_none"),
  c("ridge_med", "ridge_max"), c("ridge_none", "ridge_max"), c("lasso_none", "ridge_max"),
  c("lasso_max_std", "lasso_max"), c("ridge_max_std", "ridge_max"),
  ## round 2
  c("lasso_none_1se", "lasso_none"), c("lasso_max_1se", "lasso_max"), c("ridge_1se", "ridge_none"),
  c("lasso_excl", "lasso_none"), c("lasso_excl", "adalasso_lasso"),
  c("enet_none", "lasso_none"), c("enet_max", "lasso_max"), c("enet_none", "ridge_none"),
  c("relaxed_none", "lasso_none"), c("relaxed_max", "lasso_max"),
  c("theory_lasso_none", "theory_signs"), c("theory_lasso_max", "theory_signs"),
  c("theory_ridge_none", "theory_signs"), c("theory_lasso_none", "lasso_none"),
  c("theory_ridge_none", "ridge_none"), c("theory_lasso_max", "theory_lasso_none"))
## =================================================================== Study 1
put("# Data-derived prior weights: tables")
put("")
s1f <- file.path(HERE, "results", "designed_rows.csv.gz")
if (file.exists(s1f)) {
s1 <- rd2("designed")
reps1 <- sort(unique(s1$rep))
ids1 <- sort(unique(s1$id))
ar <- rd(file.path(PANEL, "rashomon_rows.csv.gz"))
ar <- ar[ar$kind == "main" & ar$rep %in% reps1 & ar$id %in% ids1, ]
ar <- ar[ar$method %in% c(BASE, "suni2D_plain", "suni2D_prior") &
  ar$rule %in% c("min", "1se", "cvmin", "cv1se"), ]
ar$rule[ar$rule == "cvmin"] <- "min"
ar$rule[ar$rule == "cv1se"] <- "1se"
ar$method[ar$method == "suni2D_plain"] <- "arch_uni"
ar$method[ar$method == "suni2D_prior"] <- "true_signs"
cm <- intersect(names(s1), names(ar))
d1 <- rbind(s1[, cm], ar[, cm])
d1$correct <- d1$pos_ok + d1$neg_ok
d1$omitted <- d1$pos_0 + d1$neg_0
d1$reversed <- d1$pos_rev + d1$neg_rev
d1$fp <- d1$null_pos + d1$null_neg
d1$key <- paste(d1$method, d1$rule, sep = "/")
## best band: CV loss within the best honest baseline's min + SE
cuts1 <- rd(file.path(PANEL, "rashomon_cuts.csv.gz"))
cuts1 <- cuts1[cuts1$kind == "main" & cuts1$baseline %in% BASE[1:3], ]
best1 <- do.call(rbind, lapply(split(cuts1, paste(cuts1$id, cuts1$rep)), function(z) {
  j <- which.min(z$min)
  data.frame(id = z$id[1], rep = z$rep[1], cut = z$min[j] + z$se[j])
}))
d1 <- merge(d1, best1, by = c("id", "rep"), all.x = TRUE)
d1$in_best <- as.numeric(d1$cvm <= d1$cut)

put("Generated by `report_prior.R`. Study 1: ", length(ids1), " designed settings x replicates ",
  min(reps1), "-", max(reps1), ". Each variant is paired with the archived baselines of the ",
  "same replicates (same data and folds).")
put("")
put("## Reproduction")
put("")
chk <- merge(d1[d1$method == "uni", c("id", "rep", "rule", "rpe")],
  d1[d1$method == "arch_uni", c("id", "rep", "rule", "rpe")], by = c("id", "rep", "rule"))
put("- Study 1: `uni` vs the archived suni2D without a prior, ", nrow(chk),
  " selections: largest |RPE difference| ", signif(max(abs(chk$rpe.x - chk$rpe.y)), 3), ".")

keys1 <- c(paste0(rep(c(BASE, "true_signs", NEW[NEW %in% s1$method]), each = 2), "/", c("min", "1se")))
keys1 <- keys1[keys1 %in% d1$key]
put("")
put("## Study 1: designed sign conflicts")
put("")
put("### Means over settings (each setting averaged over its replicates)")
put("")
put("RPE ratio: geometric mean over settings of the ratio of mean RPE to `uni` at the same rule. ",
  "Signals: correct / omitted / reversed per replicate. FP: nonzero nulls. Best band: share of ",
  "replicates whose selected CV loss is within the best honest baseline's minimum + SE.")
put("")
t1 <- summ(d1, keys1, c("rpe", "sse", "correct", "omitted", "reversed", "fp", "conf_ok", "in_best"))
t1$rpe_vs_uni <- vapply(t1$fit, function(k) {
  r <- sub(".*/", "", k)
  if (!startsWith(k, "uni/") && paste0("uni/", r) %in% d1$key) paired(d1, k, paste0("uni/", r), "rpe")[["gm"]] else NA
}, 0)
put(md_table(t1[, c("fit", "rpe", "rpe_vs_uni", "sse", "correct", "omitted", "reversed", "fp",
  "conf_ok", "in_best")]))
put("")
put("### Paired comparisons over the ", length(ids1), " settings")
put("")
put("Settings where the first fit's mean RPE is lower / within / higher (+-1 paired SE) than ",
  "the second's; GM ratio of mean RPE in brackets.")
put("")
P1 <- list()
for (v in NEW[NEW %in% s1$method & NEW != "uni"]) for (r in c("min", "1se")) {
  P1[[length(P1) + 1L]] <- c(paste0(v, "/", r), paste0("uni/", r))
}
for (v in c("lasso_max", "lasso_none", "ridge_max", "relaxed_none", "enet_none", "lasso_excl")) for (r in c("min", "1se")) {
  for (b in c("lasso/min", "adalasso_lasso/min", "adalasso_uni/min")) {
    P1[[length(P1) + 1L]] <- c(paste0(v, "/", r), b)
  }
}
for (h in HEAD) for (r in c("min", "1se")) P1[[length(P1) + 1L]] <- paste0(h, "/", r)
P1 <- Filter(function(p) all(p %in% d1$key), P1)
put(md_table(cmp_rows(d1, P1, "rpe")))
put("")
put("Same comparisons for coefficient SSE:")
put("")
put(md_table(cmp_rows(d1, P1, "sse")))

## RPE per setting
put("")
put("### RPE per setting")
put("")
pk <- c("uni/min", "uni/1se", "lasso_max/min", "lasso_max/1se", "lasso_none/min", "lasso_none/1se",
  "ridge_max/min", "ridge_max/1se", "relaxed_none/min", "enet_none/min", "lasso_excl/min",
  "lasso/min", "adalasso_lasso/min", "true_signs/1se")
pk <- pk[pk %in% d1$key]
ps <- do.call(cbind, lapply(pk, function(k) {
  z <- d1[d1$key == k, ]
  a <- tapply(z$rpe, z$id, mean)
  a[ids1]
}))
colnames(ps) <- pk
put(md_table(data.frame(setting = ids1, ps, check.names = FALSE)))

## first-stage sign diagnostics (full-data priors)
pr1f <- file.path(HERE, "results", "designed_priors.rds")
if (file.exists(pr1f)) {
  pr1 <- readRDS(pr1f)
  pr2f <- file.path(HERE, "results", "designed2_priors.rds")
  if (file.exists(pr2f)) {
    pr2 <- readRDS(pr2f)
    for (k in intersect(names(pr1), names(pr2))) pr1[[k]]$priors <- c(pr1[[k]]$priors, pr2[[k]]$priors)
  }
  diag1 <- do.call(rbind, lapply(pr1, function(z) {
    b <- z$beta
    vv <- intersect(c("lasso_max", "lasso_max_1se", "enet_max", "relaxed_max", "ridge_max", "ridge_1se"),
      names(z$priors))
    do.call(rbind, lapply(vv, function(v) {
      pc <- z$priors[[v]]
      sig <- b != 0
      data.frame(id = z$id, type = sub("_max", "", v),
        sig_right = sum(sig & sign(pc) == sign(b)), sig_zero = sum(sig & pc == 0),
        sig_wrong = sum(sig & sign(pc) == -sign(b)), null_nonzero = sum(!sig & pc != 0),
        nsig = sum(sig), nnull = sum(!sig))
    }))
  }))
  put("")
  put("### First-stage priors on the full data (per replicate, averaged over settings)")
  put("")
  put("Signals whose prior has the true sign / is zero (falls back to the univariate slope) / ",
    "has the wrong sign, and nulls with a nonzero prior.")
  put("")
  a <- aggregate(diag1[, c("sig_right", "sig_zero", "sig_wrong", "null_nonzero", "nsig", "nnull")],
    list(type = diag1$type, id = diag1$id), mean)
  a2 <- aggregate(a[, -(1:2)], list(type = a$type), mean)
  put(md_table(a2, 2))
}

}

## =================================================================== Study 2
s2f <- file.path(HERE, "results", "semisynth_rows.csv.gz")
if (file.exists(s2f)) {
  s2 <- rd2("semisynth")
  reps2 <- sort(unique(s2$rep))
  ids2 <- sort(unique(s2$id))
  as <- rd(file.path(PANEL, "semisynth22_rows.csv.gz"))
  as <- as[as$id %in% ids2 & as$rep %in% reps2 &
    as$method %in% c(BASE, "suni2D_zeta_tau", "suni2D_sign_max"), ]
  as$method[as$method == "suni2D_zeta_tau"] <- "arch_uni"
  as$method[as$method == "suni2D_sign_max"] <- "theory_signs"
  cm <- intersect(names(s2), names(as))
  d2 <- rbind(s2[, cm], as[, cm])
  d2$key <- paste(d2$method, d2$rule, sep = "/")
  bin_ids <- unique(as$id[!is.na(as$err2)])
  cuts2 <- rd(file.path(PANEL, "semisynth22_cuts.csv.gz"))
  cuts2 <- cuts2[cuts2$baseline %in% BASE[1:3] & cuts2$id %in% ids2, ]
  best2 <- do.call(rbind, lapply(split(cuts2, paste(cuts2$id, cuts2$rep)), function(z) {
    j <- which.min(z$min)
    data.frame(id = z$id[1], rep = z$rep[1], cut = z$min[j] + z$se[j])
  }))
  d2 <- merge(d2, best2, by = c("id", "rep"), all.x = TRUE)
  d2$in_best <- as.numeric(d2$cvm <= d2$cut)
  chk2 <- merge(d2[d2$method == "uni", c("id", "rep", "rule", "err")],
    d2[d2$method == "arch_uni", c("id", "rep", "rule", "err")], by = c("id", "rep", "rule"))
  put("")
  put("## Study 2: real predictor rows, simulated outcomes (realistic noise)")
  put("")
  put(length(ids2), " designs x replicates ", min(reps2), "-", max(reps2), ". Reproduction: `uni` vs ",
    "the archived suni2D without a prior, ", nrow(chk2), " selections: largest |error difference| ",
    signif(max(abs(chk2$err.x - chk2$err.y), na.rm = TRUE), 3), ".")
  keys2 <- c(paste0(rep(c(BASE, "theory_signs", NEW), each = 2), "/", c("min", "1se")))
  keys2 <- keys2[keys2 %in% d2$key]
  P2 <- list()
  for (v in NEW[NEW != "uni"]) for (r in c("min", "1se")) P2[[length(P2) + 1L]] <- c(paste0(v, "/", r), paste0("uni/", r))
  for (v in c("lasso_max", "lasso_none", "ridge_max", "lasso_max_std", "relaxed_none", "enet_none", "lasso_excl", "theory_lasso_none", "theory_ridge_none")) for (r in c("min", "1se")) {
    for (b in c("lasso/min", "adalasso_lasso/min", "adalasso_uni/min")) P2[[length(P2) + 1L]] <- c(paste0(v, "/", r), b)
  }
  for (h in HEAD) for (r in c("min", "1se")) P2[[length(P2) + 1L]] <- paste0(h, "/", r)
  P2 <- Filter(function(p) all(p %in% d2$key), P2)
  for (fam in c("gaussian", "binomial")) {
    dd <- d2[if (fam == "binomial") d2$id %in% bin_ids else !d2$id %in% bin_ids, ]
    nd <- length(unique(dd$id))
    put("")
    put("### ", if (fam == "gaussian") "Gaussian" else "Binary", " outcomes (", nd, " designs)")
    put("")
    put("Error: excess test MSE / sigma^2 (Gaussian) or excess deviance (binary). Ratio: GM over ",
      "designs of mean error relative to `uni` at the same rule. `theory_signs` is the archived ",
      "theory-sign max-weight fit (not data-derived).")
    put("")
    t2 <- summ(dd, keys2, c("err", "sse_std", "correct", "zero_sig", "wrong", "fp", "in_best"))
    t2$err_vs_uni <- vapply(t2$fit, function(k) {
      r <- sub(".*/", "", k)
      if (!startsWith(k, "uni/") && paste0("uni/", r) %in% dd$key) paired(dd, k, paste0("uni/", r), "err")[["gm"]] else NA
    }, 0)
    put(md_table(t2[, c("fit", "err", "err_vs_uni", "sse_std", "correct", "zero_sig", "wrong", "fp", "in_best")]))
    put("")
    put("Paired comparisons of the error (designs lower / within / higher, GM ratio):")
    put("")
    put(md_table(cmp_rows(dd, P2, "err")))
  }
}
## =================================================================== Study 4
s4f <- file.path(HERE, "results", "observed_rows.csv.gz")
if (file.exists(s4f)) {
  s4 <- rd2("observed")
  reps4 <- sort(unique(s4$rep))
  ao <- rd(file.path(PANEL, "observed_rows.csv.gz"))
  ao <- ao[ao$split %in% reps4 & ao$method %in% BASE, ]
  names(ao)[names(ao) == "split"] <- "rep"
  raw <- read.csv("inst/sign_prior_data/results/raw.csv", stringsAsFactors = FALSE)
  raw <- raw[raw$split %in% reps4 & raw$model %in% c("suni2D_zeta_tau", "suni2D_zeta_tau@1se",
    "suni2D_sign_max", "suni2D_sign_max@1se"), ]
  raw$rule <- ifelse(grepl("@1se", raw$model), "1se", "min")
  raw$method <- ifelse(grepl("sign_max", raw$model), "theory_signs", "arch_uni")
  raw$mse <- ifelse(raw$family == "gaussian", raw$error, NA)
  raw$misclass <- ifelse(raw$family == "binomial", raw$error, NA)
  names(raw)[names(raw) == "split"] <- "rep"
  famid <- unique(ao[, c("id", "family")])
  cm <- c("id", "rep", "method", "rule", "mse", "misclass", "deviance", "support",
    "signed_nonzero", "violations")
  d4 <- rbind(s4[, cm], ao[, cm], raw[, cm])
  d4 <- merge(d4, famid, by = "id")
  d4$key <- paste(d4$method, d4$rule, sep = "/")
  chk4 <- merge(d4[d4$method == "uni", c("id", "rep", "rule", "mse", "deviance")],
    d4[d4$method == "arch_uni", c("id", "rep", "rule", "mse", "deviance")], by = c("id", "rep", "rule"))
  put("")
  put("## Study 4: observed outcomes")
  put("")
  put(length(unique(s4$id)), " datasets x splits ", min(reps4), "-", max(reps4), ". Reproduction: `uni` ",
    "vs the archived suni2D without a prior (raw.csv), ", nrow(chk4), " selections: largest relative ",
    "test-MSE difference ", signif(max(abs(chk4$mse.x / chk4$mse.y - 1), na.rm = TRUE), 3),
    ", largest deviance difference ", signif(max(abs(chk4$deviance.x - chk4$deviance.y), na.rm = TRUE), 3), ".")
  keys4 <- c(paste0(rep(c(BASE, "theory_signs", NEW), each = 2), "/", c("min", "1se")))
  keys4 <- keys4[keys4 %in% d4$key]
  P4 <- list()
  for (v in NEW[NEW != "uni"]) for (r in c("min", "1se")) P4[[length(P4) + 1L]] <- c(paste0(v, "/", r), paste0("uni/", r))
  for (v in c("lasso_max", "lasso_none", "ridge_max", "lasso_max_std", "relaxed_none", "enet_none", "lasso_excl", "theory_lasso_none", "theory_ridge_none")) for (r in c("min", "1se")) {
    for (b in c("lasso/min", "adalasso_lasso/min", "adalasso_uni/min")) P4[[length(P4) + 1L]] <- c(paste0(v, "/", r), b)
  }
  for (h in HEAD) for (r in c("min", "1se")) P4[[length(P4) + 1L]] <- paste0(h, "/", r)
  P4 <- Filter(function(p) all(p %in% d4$key), P4)
  for (fam in c("gaussian", "binomial")) {
    dd <- d4[d4$family == fam, ]
    m <- if (fam == "gaussian") "mse" else "deviance"
    put("")
    put("### ", if (fam == "gaussian") "Gaussian" else "Binary", " outcomes (", length(unique(dd$id)),
      " datasets)")
    put("")
    put("Test ", m, " relative to `uni` at the same rule (GM over datasets), support, signed ",
      "predictors kept and prior violations against the theory signs, per split.")
    put("")
    t4 <- summ(dd, keys4, c("support", "signed_nonzero", "violations"))
    t4$ratio_vs_uni <- vapply(t4$fit, function(k) {
      r <- sub(".*/", "", k)
      if (!startsWith(k, "uni/") && paste0("uni/", r) %in% dd$key) paired(dd, k, paste0("uni/", r), m)[["gm"]] else NA
    }, 0)
    if (fam == "binomial") {
      t4$misclass <- summ(dd, keys4, "misclass")$misclass
    }
    put(md_table(t4))
    put("")
    put("Paired comparisons of the test ", m, " (datasets lower / within / higher, GM ratio):")
    put("")
    put(md_table(cmp_rows(dd, P4, m)))
  }
}

## ---- fit failures, run time and the 1-SE rule (all studies, both rounds)
SLAB <- c(s1 = "Study 1", s2 = "Study 2", s4 = "Study 4")
have <- names(SLAB)[vapply(names(SLAB), exists, NA)]
put("")
put("## Fit failures, run time and the 1-SE rule")
put("")
put("Fits that stopped with an error (one per replicate or split; data set:replicate):")
put("")
fails <- do.call(rbind, lapply(have, function(nm) {
  s <- get(nm)
  s <- s[s$rule == "min", ]
  bad <- !is.na(s$error) & nzchar(s$error)
  if (!any(bad)) return(NULL)
  do.call(rbind, lapply(split(s[bad, ], s$method[bad]), function(z) data.frame(study = SLAB[[nm]],
    method = z$method[1L], failed = as.character(nrow(z)),
    of = as.character(sum(s$method == z$method[1L])),
    cases = paste(sub("_real$", "", paste0(z$id, ":", z$rep)), collapse = ", "))))
}))
if (is.null(fails)) put("None.") else put(md_table(fails))
put("")
put("Median seconds per cv.suni2D fit, first-stage CV and its refits in the folds included:")
put("")
secs <- lapply(have, function(nm) {
  s <- get(nm)
  s <- s[s$rule == "min" & !is.na(s$seconds), ]
  tapply(s$seconds, s$method, median)
})
meth <- unique(unlist(lapply(secs, names)))
meth <- meth[order(match(meth, NEW))]
tsec <- data.frame(method = meth)
for (i in seq_along(have)) tsec[[SLAB[[have[i]]]]] <- unname(secs[[i]][meth])
put(md_table(tsec, 1))
put("")
put("Study 1: share of replicates where cv.1se selects another zeta (or tau column) than cv.min:")
put("")
mv <- merge(s1[s1$rule == "min", c("id", "rep", "method", "zeta_idx", "tau_col")],
  s1[s1$rule == "1se", c("id", "rep", "method", "zeta_idx", "tau_col")],
  by = c("id", "rep", "method"), suffixes = c("_min", "_1se"))
tmv <- do.call(rbind, lapply(split(mv, mv$method), function(z) data.frame(method = z$method[1L],
  zeta_moves = mean(z$zeta_idx_min != z$zeta_idx_1se, na.rm = TRUE),
  tau_moves = mean(z$tau_col_min != z$tau_col_1se, na.rm = TRUE))))
put(md_table(tmv[order(match(tmv$method, NEW)), ], 2))

## ---- sizes of the full-data first-stage priors (prior_sizes.R on Argon)
fsz <- file.path(HERE, "results", "prior_sizes.csv")
if (file.exists(fsz)) {
  ps <- read.csv(fsz, stringsAsFactors = FALSE)
  ps$real <- grepl("^observed", ps$study)
  ## would the 1e-5 floor of betaFIT raise a prior? With anchor "max" the
  ## priors are rescaled by max|cor| / median prior, so the test is on the
  ## ratios; with "none" the largest weight is max(largest prior, max|cor|),
  ## an upper bound (max|cor| includes the predictors that have a prior).
  ## Binary data: |cor| stands in for the standardized logistic slopes.
  anc <- ifelse(grepl("_max|ridge_max", ps$variant), "max",
    ifelse(grepl("_med", ps$variant), "median", "none"))
  ok <- !is.na(ps$smin) & ps$smin > 0
  fl <- rep(NA, nrow(ps))
  fl[ok & anc == "max"] <- with(ps[ok & anc == "max", ], smin / smed < 1e-5 * pmax(smax / smed, 1))
  fl[ok & anc == "none"] <- with(ps[ok & anc == "none", ], smin < 1e-5 * pmax(smax, maxcor))
  fl[!ok] <- FALSE
  ps$floor <- fl
  put("")
  put("## Sizes of the first-stage priors")
  put("")
  put("Full-data priors on the standardized scale |b_j| sd(x_j) / sd(y) (binary: |b_j| sd(x_j)), ",
    "from `prior_sizes.R` (round 1 and 2 of Studies 1 and 4). `none`: fits where the first stage ",
    "kept no predictor. `floor`: fits where the 1e-5 weight floor added to betaFIT after the ",
    "study would raise at least one prior (exact for anchor max, an upper bound for none, not ",
    "computed for median).")
  for (rl in c(FALSE, TRUE)) {
    z <- ps[ps$real == rl, ]
    put("")
    put("### ", if (rl) "Study 4 (observed outcomes, real predictors)" else "Study 1 (designed)")
    put("")
    tz <- do.call(rbind, lapply(split(z, z$variant), function(v) data.frame(variant = v$variant[1L],
      fits = as.character(nrow(v)), none = as.character(sum(v$nnz == 0)),
      min_lt_1e5 = as.character(sum(v$smin < 1e-5, na.rm = TRUE)),
      median_lt_1e5 = as.character(sum(v$smed < 1e-5, na.rm = TRUE)),
      smallest = formatC(min(v$smin, na.rm = TRUE), digits = 2, format = "g"),
      floor = if (all(is.na(v$floor))) "" else as.character(sum(v$floor, na.rm = TRUE)))))
    put(md_table(tz[order(match(tz$variant, NEW)), ]))
  }
}

dir.create(file.path(HERE, "results"), showWarnings = FALSE)
writeLines(out, file.path(HERE, "results", "report_tables.md"))
cat("wrote", file.path(HERE, "results", "report_tables.md"), "\n")
