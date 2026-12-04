## Assemble the sign-prior real-data results.
##   Rscript inst/sign_prior_data/assemble_sign_data.R <rep_dir> <out_dir> [prepared_dir]
## Writes raw.csv (one row per dataset, split and model; the zeta_tau fits
## give two models, "<method>" at cv.min and "<method>@1se" at cv.1se),
## summary.csv and tables.md.
args <- commandArgs(trailingOnly = TRUE)
rep_dir <- args[1]
out_dir <- args[2]
prep_dir <- if (length(args) >= 3L) args[3] else "prepared_sign"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
index <- read.csv(file.path(prep_dir, "datasets.csv"), stringsAsFactors = FALSE)

files <- list.files(rep_dir, "\\.rds$", recursive = TRUE, full.names = TRUE)
rows <- vector("list", length(files))
for (i in seq_along(files)) {
  r <- readRDS(files[i])
  err <- if (r$family == "gaussian") r$crit[["mse"]] else r$crit[["misclass"]]
  dev <- if (r$family == "binomial") r$crit[["deviance"]] else NA_real_
  one <- data.frame(family = r$family, id = r$id, split = r$split, model = r$method,
    error = err, deviance = dev, support = r$crit[["support"]],
    signed_nonzero = r$signs[["signed_nonzero"]], violations = r$signs[["violations"]],
    failed = !is.na(r$error), seconds = r$seconds)
  if (!is.null(r$crit_1se)) {
    one <- rbind(one, data.frame(family = r$family, id = r$id, split = r$split,
      model = paste0(r$method, "@1se"),
      error = if (r$family == "gaussian") r$crit_1se[["mse"]] else r$crit_1se[["misclass"]],
      deviance = if (r$family == "binomial") r$crit_1se[["deviance"]] else NA_real_,
      support = r$crit_1se[["support"]], signed_nonzero = r$signs_1se[["signed_nonzero"]],
      violations = r$signs_1se[["violations"]], failed = !is.na(r$error), seconds = NA))
  }
  ## does the sign fit equal the plain zeta_tau fit (same coefficients)?
  rows[[i]] <- one
}
raw <- do.call(rbind, rows)
raw <- raw[order(raw$family, raw$id, raw$model, raw$split), ]
write.csv(raw, file.path(out_dir, "raw.csv"), row.names = FALSE)

## identical fits: suni2D_sign vs suni2D_zeta_tau (coefficients equal at cv.min)
same_fit <- function(fam, id, m1, m2) {
  f1 <- list.files(file.path(rep_dir, fam, id), sprintf("_%s\\.rds$", m1), full.names = TRUE)
  out <- c()
  for (f in f1) {
    g <- sub(sprintf("_%s\\.rds$", m1), sprintf("_%s.rds", m2), f)
    if (!file.exists(g)) next
    a <- readRDS(f)
    b <- readRDS(g)
    if (is.null(a$coef) || is.null(b$coef)) next
    out <- c(out, isTRUE(all.equal(a$coef, b$coef, tolerance = 1e-10)))
  }
  if (length(out)) mean(out) else NA_real_
}

key <- paste(raw$family, raw$id, raw$model)
summ <- do.call(rbind, lapply(split(raw, key), function(d) {
  ok <- !d$failed & is.finite(d$error)
  data.frame(family = d$family[1], id = d$id[1], model = d$model[1], n_ok = sum(ok),
    error = mean(d$error[ok]), error_se = stats::sd(d$error[ok]) / sqrt(sum(ok)),
    deviance = mean(d$deviance[ok]), support = mean(d$support[ok]),
    signed_nonzero = mean(d$signed_nonzero[ok]), violations = mean(d$violations[ok]),
    share_any_violation = mean(d$violations[ok] > 0))
}))
lasso <- summ[summ$model == "lasso", c("family", "id", "error", "deviance")]
names(lasso)[3:4] <- c("lasso_error", "lasso_deviance")
summ <- merge(summ, lasso, by = c("family", "id"))
summ$rel_error <- summ$error / summ$lasso_error
summ$rel_deviance <- summ$deviance / summ$lasso_deviance
summ <- summ[order(summ$family, summ$id, summ$model), ]
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------- tables
f2 <- function(v) ifelse(is.na(v), "-", formatC(v, format = "f", digits = 2))
f3 <- function(v) ifelse(is.na(v), "-", formatC(v, format = "f", digits = 3))
pct <- function(v) ifelse(is.na(v), "-", paste0(formatC(100 * v, format = "f", digits = 0), "%"))
pct1 <- function(v) ifelse(is.na(v), "-", paste0(formatC(100 * v, format = "f", digits = 1), "%"))
md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
get <- function(fam, id, model, col) {
  v <- summ[summ$family == fam & summ$id == id & summ$model == model, col]
  if (length(v)) v else NA_real_
}
paired <- function(fam, id, m1, m2, col = "error") {
  a <- raw[raw$family == fam & raw$id == id & raw$model == m1 & !raw$failed, c("split", col)]
  b <- raw[raw$family == fam & raw$id == id & raw$model == m2 & !raw$failed, c("split", col)]
  z <- merge(a, b, by = "split")
  if (!nrow(z)) return(c(NA, NA))
  d <- z[[2]] / z[[3]] - 1
  c(mean(d), stats::sd(d) / sqrt(length(d)))
}
out <- c("# Sign-prior datasets: results", "",
  "Mean test error relative to the lasso (MSE for regression, misclassification for",
  "classification; deviance in the last table) over 100 random 50-50 splits, and the mean",
  "number of nonzero coefficients whose sign contradicts the prior (\"viol.\").")
cols <- c(lasso = "lasso", adalasso_uni = "adalasso_uni", adalasso_uni_1se = "adalasso_uni 1-SE",
  uniLasso = "uniLasso", suni2D_zeta_tau = "suni2D", `suni2D_zeta_tau@1se` = "suni2D 1-SE",
  suni2D_sign = "suni2D sign", `suni2D_sign@1se` = "suni2D sign 1-SE",
  suni2D_sign_max = "suni2D sign-max", `suni2D_sign_max@1se` = "suni2D sign-max 1-SE",
  suni2D_zeta_tau_std = "suni2D std")
for (fam in c("gaussian", "binomial")) {
  ids <- index$id[index$family == fam]
  ids <- ids[ids %in% summ$id[summ$family == fam]]
  if (!length(ids)) next
  ms <- names(cols)[names(cols) %in% summ$model[summ$family == fam]]
  E <- do.call(rbind, lapply(ids, function(id) {
    v <- vapply(ms, function(m) {
      sprintf("%s (%s)", f3(get(fam, id, m, "rel_error")), f2(get(fam, id, m, "violations")))
    }, "")
    data.frame(dataset = id, p = index$p[index$id == id & index$family == fam],
      signed = index$n_signed[index$id == id & index$family == fam],
      t(v), check.names = FALSE)
  }))
  names(E)[-(1:3)] <- cols[ms]
  out <- c(out, "", sprintf("## %s: relative error (viol.)", fam), "", md(E))
  P <- do.call(rbind, lapply(ids, function(id) {
    s1 <- paired(fam, id, "suni2D_sign", "suni2D_zeta_tau")
    s2 <- paired(fam, id, "suni2D_sign_max", "suni2D_zeta_tau")
    s3 <- paired(fam, id, "suni2D_sign@1se", "suni2D_zeta_tau@1se")
    data.frame(dataset = id,
      `suni2D sign = suni2D (identical fits)` = pct(same_fit(fam, id, "suni2D_sign", "suni2D_zeta_tau")),
      `sign vs suni2D, error change` = sprintf("%s (%s)", pct1(s1[1]), pct1(s1[2])),
      `sign-max vs suni2D, error change` = sprintf("%s (%s)", pct1(s2[1]), pct1(s2[2])),
      `sign 1-SE vs suni2D 1-SE, error change` = sprintf("%s (%s)", pct1(s3[1]), pct1(s3[2])),
      `viol.: suni2D / sign / sign-max` = paste(f2(get(fam, id, "suni2D_zeta_tau", "violations")),
        f2(get(fam, id, "suni2D_sign", "violations")), f2(get(fam, id, "suni2D_sign_max", "violations")),
        sep = " / "),
      check.names = FALSE)
  }))
  out <- c(out, "", sprintf("## %s: paired comparison with plain suni2D (mean relative change per split, SE)", fam),
    "", md(P))
  if (fam == "binomial") {
    Dv <- do.call(rbind, lapply(ids, function(id) {
      v <- vapply(ms, function(m) f3(get(fam, id, m, "rel_deviance")), "")
      data.frame(dataset = id, t(v), check.names = FALSE)
    }))
    names(Dv)[-1] <- cols[ms]
    out <- c(out, "", "## binomial: relative deviance", "", md(Dv))
  }
}
fails <- summ[summ$n_ok < max(summ$n_ok), c("family", "id", "model", "n_ok")]
if (nrow(fails)) {
  fails$n_ok <- paste0(fails$n_ok, "/", max(summ$n_ok))
  out <- c(out, "", "## Failed fits (NA, left out of the means)", "", md(fails))
}
writeLines(out, file.path(out_dir, "tables.md"))
cat("written", file.path(out_dir, "tables.md"), "\n")
