## Summarize the semi-synthetic simulation.
##   Rscript summarize_sim.R <sim_designs.rds> <sim_reps_dir[,dir2,...]> <out_dir>
## (several rep folders: the main run and the supplementary sign.penalty =
## "prior" run, same simulated data). Writes sim_replicates.csv (one row per
## design, replicate and model), sim_by_design.csv (means per design and
## model), sim_paired.csv, sim_tables.md (pooled over datasets) and
## sim_tables_by_dataset.md.
args <- commandArgs(trailingOnly = TRUE)
designs <- readRDS(args[1])
rep_dir <- args[2]
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

info <- do.call(rbind, lapply(designs, function(d) data.frame(design = d$id,
  dataset = d$dataset, family = d$family, truth = d$truth, level = d$level,
  signals = sum(d$beta != 0), r2 = d$r2)))
files <- list.files(strsplit(rep_dir, ",")[[1]], "^r[0-9]+\\.rds$", recursive = TRUE,
  full.names = TRUE)
long <- do.call(rbind, lapply(files, function(f) readRDS(f)$res))
long <- merge(info, long, by = "design")
write.csv(long, file.path(out_dir, "sim_replicates.csv"), row.names = FALSE)

mets <- c("err", "err2", "wrong", "wrong_w", "zero_sig", "correct", "fp", "df", "viol",
  "mis_follow", "mis_true")
key <- paste(long$design, long$model)
byd <- do.call(rbind, lapply(split(long, key), function(d) {
  ok <- is.na(d$error) & is.finite(d$err)
  m <- colMeans(d[ok, mets, drop = FALSE], na.rm = TRUE)
  data.frame(d[1, c("design", "dataset", "family", "truth", "level", "signals", "r2", "model")],
    n_ok = sum(ok), t(m), err_se = stats::sd(d$err[ok]) / sqrt(sum(ok)))
}))
las <- byd[byd$model == "lasso", c("design", "err", "err2")]
names(las)[2:3] <- c("lasso_err", "lasso_err2")
byd <- merge(byd, las, by = "design")
byd$rel_err <- byd$err / byd$lasso_err
byd <- byd[order(byd$family, byd$dataset, byd$truth, byd$level, byd$model), ]
write.csv(byd, file.path(out_dir, "sim_by_design.csv"), row.names = FALSE)

## ---------------------------------------------------------------- tables
f2 <- function(v) ifelse(is.na(v), "-", formatC(v, format = "f", digits = 2))
f3 <- function(v) ifelse(is.na(v), "-", formatC(v, format = "f", digits = 3))
pct <- function(v) ifelse(is.na(v), "-", paste0(formatC(100 * v, format = "f", digits = 1), "%"))
md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
lbl <- c(lasso = "lasso", `lasso@1se` = "lasso 1-SE", adalasso_uni = "adalasso_uni",
  adalasso_uni_1se = "adalasso_uni 1-SE", adalasso_lasso = "adalasso_lasso",
  uniLasso = "uniLasso", suni2D_zeta_tau = "suni2D", `suni2D_zeta_tau@1se` = "suni2D 1-SE",
  suni2D_zeta_tau_std = "suni2D std",
  suni2D_sign = "suni2D + theory signs", `suni2D_sign@1se` = "suni2D + theory signs, 1-SE",
  suni2D_sign_max = "suni2D + theory signs (max)", `suni2D_sign_max@1se` = "suni2D + theory signs (max), 1-SE",
  suni2D_true = "suni2D + true signs", `suni2D_true@1se` = "suni2D + true signs, 1-SE",
  suni2D_true_max = "suni2D + true signs (max)", `suni2D_true_max@1se` = "suni2D + true signs (max), 1-SE",
  suni2D_sign_sp = "suni2D + theory signs (max, tau on signed only)",
  `suni2D_sign_sp@1se` = "suni2D + theory signs (max, tau on signed only), 1-SE",
  suni2D_true_sp = "suni2D + true signs (max, tau on signed only)",
  `suni2D_true_sp@1se` = "suni2D + true signs (max, tau on signed only), 1-SE")
gm <- function(v) exp(mean(log(v[is.finite(v) & v > 0])))
out <- c("# Semi-synthetic simulation on the sign-prior datasets", "",
  sprintf("%d designs (%d datasets x 3 truths x 2 signal levels), %d replicates each.",
    length(designs), length(unique(info$dataset)), max(table(long$design[long$model == "lasso"]))))
for (fam in c("gaussian", "binomial")) {
  for (tr in c("theory", "fit", "sparse")) {
    sub <- byd[byd$family == fam & byd$truth == tr, ]
    if (!nrow(sub)) next
    ms <- names(lbl)[names(lbl) %in% sub$model]
    rows <- lapply(ms, function(m) {
      v <- c()
      for (lv in c("real", "strong")) {
        s <- sub[sub$model == m & sub$level == lv, ]
        all <- sub[sub$level == lv, ]
        best_err <- tapply(all$err, all$design, min, na.rm = TRUE)
        v <- c(v,
          f3(gm(s$rel_err)),
          sprintf("%s / %s", f2(mean(s$wrong)), pct(mean(s$wrong_w))),
          f2(mean(s$zero_sig)),
          as.character(sum(s$err <= best_err[s$design] * (1 + 1e-9))))
      }
      v
    })
    tab <- data.frame(model = unname(lbl[ms]), do.call(rbind, rows), check.names = FALSE)
    names(tab) <- c("model",
      "real: error / lasso", "real: wrong signs / weighted", "real: signals at 0", "real: best error",
      "strong: error / lasso", "strong: wrong signs / weighted", "strong: signals at 0", "strong: best error")
    nds <- length(unique(sub$dataset))
    title <- sprintf("## %s, %s truth (%d datasets)", fam, tr, nds)
    note <- c("Error: geometric mean over datasets of the model's mean test error divided by the lasso's",
      if (fam == "gaussian") "(RPE)." else "(excess deviance over the true model).",
      "Wrong signs: mean number of true signals estimated with the opposite sign, averaged over datasets;",
      "weighted: the share of total |beta_j| sd(x_j) carried by those signals. \"Best error\": number of",
      "datasets on which the model has the lowest mean test error.")
    out <- c(out, "", title, "", note, "", md(tab))
  }
  ## where the theory prior is wrong (fit and sparse truths)
  sub <- byd[byd$family == fam & byd$truth %in% c("fit", "sparse"), ]
  ms <- intersect(c("lasso", "adalasso_uni", "uniLasso", "suni2D_zeta_tau", "suni2D_zeta_tau@1se",
    "suni2D_sign", "suni2D_sign@1se", "suni2D_sign_max", "suni2D_sign_max@1se",
    "suni2D_sign_sp", "suni2D_sign_sp@1se"), sub$model)
  mis_tab <- do.call(rbind, lapply(ms, function(m) {
    s <- sub[sub$model == m, ]
    data.frame(model = lbl[[m]], `estimate has the (wrong) prior sign` = f2(sum(s$mis_follow) / length(unique(s$dataset))),
      `estimate has the true sign` = f2(sum(s$mis_true) / length(unique(s$dataset))), check.names = FALSE)
  }))
  if (is.null(mis_tab)) next
  out <- c(out, "", sprintf("## %s: coefficients whose theory sign is wrong (fit and sparse truths)", fam), "",
    "Per dataset, summed over the fit and sparse truths and both signal levels: mean number of such",
    "coefficients estimated with the prior's (wrong) sign and with the true sign.", "", md(mis_tab))
}
## wrong signs on the predictors that have a theory prior, theory truth (the
## prior is right there, so these are violations of a correct prior)
vt <- byd[byd$truth == "theory", ]
ms <- intersect(names(lbl), vt$model)
vtab <- do.call(rbind, lapply(ms, function(m) {
  v <- c()
  for (fam in c("gaussian", "binomial")) for (lv in c("real", "strong")) {
    s <- vt[vt$model == m & vt$family == fam & vt$level == lv, ]
    v <- c(v, if (nrow(s)) f2(mean(s$viol)) else "-")
  }
  v
}))
vtab <- data.frame(model = unname(lbl[ms]), vtab, check.names = FALSE)
names(vtab)[-1] <- c("gaussian real", "gaussian strong", "binomial real", "binomial strong")
out <- c(out, "", "## Theory truth: wrong signs on the predictors that have a theory prior", "",
  "Mean number per replicate, averaged over datasets (the prior is right here by construction;",
  "the rest of the wrong signs in the tables above are on predictors without a prior).", "",
  md(vtab))

## paired comparisons: per design, the replicate-wise error difference A - B
## (same simulated data); "lower" = mean difference below -2 SE, "higher" =
## above +2 SE, else "same"
pairs <- list(
  c("suni2D_true_max@1se", "lasso"), c("suni2D_true_max@1se", "adalasso_uni"),
  c("suni2D_true_max@1se", "suni2D_true_max"), c("suni2D_true@1se", "suni2D_zeta_tau@1se"),
  c("suni2D_true", "suni2D_zeta_tau"), c("suni2D_sign_max", "lasso"),
  c("suni2D_sign_max@1se", "lasso"), c("suni2D_sign_max@1se", "suni2D_sign_max"),
  c("suni2D_sign@1se", "suni2D_zeta_tau@1se"), c("suni2D_sign", "suni2D_zeta_tau"),
  c("suni2D_true_max@1se", "suni2D_sign_max@1se"),
  c("suni2D_sign_sp", "suni2D_sign_max"), c("suni2D_sign_sp@1se", "suni2D_sign_max@1se"),
  c("suni2D_sign_sp@1se", "lasso"), c("suni2D_sign_sp", "lasso"),
  c("suni2D_true_sp@1se", "suni2D_true_max@1se"), c("suni2D_true_sp@1se", "lasso"))
ptab <- list()
for (pr in pairs) {
  a <- long[long$model == pr[1], c("design", "rep", "family", "truth", "err", "wrong")]
  b <- long[long$model == pr[2], c("design", "rep", "err", "wrong")]
  if (!nrow(a) || !nrow(b)) next
  ab <- merge(a, b, by = c("design", "rep"), suffixes = c(".a", ".b"))
  ab <- ab[is.finite(ab$err.a) & is.finite(ab$err.b), ]
  for (fam in c("gaussian", "binomial")) for (tr in c("theory", "fit", "sparse")) {
    s <- ab[ab$family == fam & ab$truth == tr, ]
    if (!nrow(s)) next
    cls <- function(d, design) vapply(split(d, design), function(v) {
      se <- stats::sd(v) / sqrt(length(v))
      m <- mean(v)
      if (!is.finite(se) || se == 0) return(if (m < 0) "lower" else if (m > 0) "higher" else "same")
      if (m < -2 * se) "lower" else if (m > 2 * se) "higher" else "same"
    }, "")
    e <- cls(s$err.a - s$err.b, s$design)
    w <- cls(s$wrong.a - s$wrong.b, s$design)
    ptab[[length(ptab) + 1L]] <- data.frame(A = lbl[[pr[1]]], B = lbl[[pr[2]]],
      family = fam, truth = tr, designs = length(e),
      `error lower / same / higher` = sprintf("%d / %d / %d", sum(e == "lower"), sum(e == "same"),
        sum(e == "higher")),
      `wrong signs fewer / same / more` = sprintf("%d / %d / %d", sum(w == "lower"),
        sum(w == "same"), sum(w == "higher")), check.names = FALSE)
  }
}
ptab <- do.call(rbind, ptab)
write.csv(ptab, file.path(out_dir, "sim_paired.csv"), row.names = FALSE)
out <- c(out, "", "## Paired comparisons (A versus B on the same simulated data)", "",
  "Designs (dataset x signal level) where A's mean test error / number of wrong signs is",
  "lower than B's by more than 2 paired standard errors, within 2 SE, or higher.", "", md(ptab))
writeLines(out, file.path(out_dir, "sim_tables.md"))

## per dataset
pd <- c("# Semi-synthetic simulation: per design", "",
  "Mean test error relative to the lasso, then (mean wrong signs, mean signals at 0).")
show <- intersect(names(lbl), unique(byd$model))
for (fam in c("gaussian", "binomial")) {
  for (tr in c("theory", "fit", "sparse")) for (lv in c("real", "strong")) {
    sub <- byd[byd$family == fam & byd$truth == tr & byd$level == lv, ]
    if (!nrow(sub)) next
    ms <- intersect(show, sub$model)
    tab <- do.call(rbind, lapply(split(sub, sub$dataset), function(s) {
      v <- vapply(ms, function(m) {
        r <- s[s$model == m, ]
        if (!nrow(r)) return("-")
        sprintf("%s (%s, %s)", f3(r$rel_err), f2(r$wrong), f2(r$zero_sig))
      }, "")
      data.frame(dataset = s$dataset[1], signals = s$signals[1], r2 = f2(s$r2[1]), t(v),
        check.names = FALSE)
    }))
    names(tab)[-(1:3)] <- unname(lbl[ms])
    pd <- c(pd, "", sprintf("## %s, %s truth, %s signal", fam, tr, lv), "", md(tab))
  }
}
writeLines(pd, file.path(out_dir, "sim_tables_by_dataset.md"))
cat("written", file.path(out_dir, "sim_tables.md"), "\n")
