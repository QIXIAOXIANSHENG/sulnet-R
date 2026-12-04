## Weights of the lasso-type priors under prior.anchor = "none", Study 1 and
## the Study 3 designs. A predictor the first stage keeps gets the weight
## |b_j| sd(x_j) / sd(y) (its shrunken standardized coefficient); a dropped
## one falls back to its univariate slope, weight |cor(x_j, y)|, with the sign
## of cor(x_j, y). For every replicate of the formal run this compares the two
## groups and sorts the dropped predictors into nulls, signals whose marginal
## sign is the true one ("ok") and signals whose marginal sign is wrong. It
## uses the full-data first-stage coefficients of results/<study>_formal_priors.rds
## and the data regenerated from the studies' seeds (no refitting).
##   Rscript inst/simulation/data_prior_weights/prior_scale_check.R   (package root)
## Writes results/prior_scale_check.csv, summarized by sign_baseline_panel/report_tables.R.
##
## Scaled fallback (prior.control$zero = "scaled", results/<study>_scaled_priors.rds):
## the same first stage, so the kept coefficients are unchanged, but a dropped
## predictor gets kappa times its univariate slope, i.e. weight kappa |cor(x_j, y)|.
## For the lasso and relaxed priors this counts, per replicate, the dropped
## predictors above the kept median under both fallbacks. Study 3 adds the designs
## m1 (SNR 51) and m6_snr10, whose unscaled priors come from the scaled run.
## Writes results/prior_scale_check_scaled.csv, summarized by scaled_compare.R.
HERE <- "inst/simulation/data_prior_weights"
LASSOS <- c("suni2D_lasso", "suni2D_relaxed", "suni2D_enet")

check_scaled <- function(study, id, rep, x, y, beta, raw, scaled) {
  sx <- apply(x, 2, sd)
  r <- cor(x, y)[, 1]
  ar <- abs(r)
  sig <- beta != 0
  cl <- ifelse(!sig, "null", ifelse(sign(r) == sign(beta), "ok", "wrong"))
  vs <- intersect(c("suni2D_lasso", "suni2D_relaxed"), names(raw))
  vs <- vs[paste0(vs, "_scaled") %in% names(scaled)]
  do.call(rbind, lapply(vs, function(v) {
    b <- raw[[v]]
    sel <- b != 0
    w <- abs(b) * sx / sd(y)
    ws <- abs(scaled[[paste0(v, "_scaled")]]) * sx / sd(y)
    ms <- if (any(sel)) median(w[sel]) else NA_real_
    drop <- !sel
    au <- drop & !is.na(ms) & ar > ms
    as <- drop & !is.na(ms) & ws > ms
    data.frame(study = study, id = id, rep = rep, method = v, p = length(b),
      selected = sum(sel),
      kept_same = !any(sel) || max(abs(ws[sel] - w[sel])) <= 1e-8 * max(w[sel]),
      dropped = sum(drop), dropped_null = sum(drop & cl == "null"),
      dropped_ok = sum(drop & cl == "ok"), dropped_wrong = sum(drop & cl == "wrong"),
      above_null = sum(au & cl == "null"), above_ok = sum(au & cl == "ok"),
      above_wrong = sum(au & cl == "wrong"),
      scaled_above_null = sum(as & cl == "null"), scaled_above_ok = sum(as & cl == "ok"),
      scaled_above_wrong = sum(as & cl == "wrong"))
  }))
}

check_one <- function(study, id, rep, x, y, beta, priors) {
  sx <- apply(x, 2, sd)
  r <- cor(x, y)[, 1]
  ar <- abs(r)
  sig <- beta != 0
  cl <- ifelse(!sig, "null", ifelse(sign(r) == sign(beta), "ok", "wrong"))
  do.call(rbind, lapply(intersect(LASSOS, names(priors)), function(v) {
    b <- priors[[v]]
    sel <- b != 0
    w <- abs(b) * sx / sd(y)
    ms <- if (any(sel)) median(w[sel]) else NA_real_
    drop <- !sel
    above <- drop & !is.na(ms) & ar > ms
    data.frame(study = study, id = id, rep = rep, method = v, p = length(b),
      selected = sum(sel), signals_selected = sum(sel & sig), median_selected = ms,
      median_dropped = if (any(drop)) median(ar[drop]) else NA_real_,
      dropped = sum(drop), dropped_above = sum(above),
      dropped_null = sum(drop & cl == "null"), dropped_ok = sum(drop & cl == "ok"),
      dropped_wrong = sum(drop & cl == "wrong"),
      above_null = sum(above & cl == "null"), above_ok = sum(above & cl == "ok"),
      above_wrong = sum(above & cl == "wrong"))
  }))
}

## Study 1: the designed settings (inst/simulation/linear_sign_rashomon)
e1 <- new.env()
sys.source("inst/simulation/linear_sign_rashomon/sign_rashomon_lib.R", envir = e1)
sys.source("inst/simulation/linear_sign_rashomon/sign_rashomon_settings.R", envir = e1)
pr1 <- readRDS(file.path(HERE, "results", "designed_formal_priors.rds"))
out1 <- do.call(rbind, lapply(pr1, function(z) {
  des <- e1$designs[[z$id]]
  d <- e1$design_data(des, z$rep, des$seed)
  stopifnot(isTRUE(all.equal(d$beta, z$beta)))
  check_one("Study 1", z$id, z$rep, d$x, d$y, d$beta, z$priors)
}))

## Study 3: the robustness designs (inst/simulation/sign_prior_robustness)
e3 <- new.env()
local({
  wd <- setwd("inst/simulation/sign_prior_robustness")
  on.exit(setwd(wd))
  sys.source("robust_lib.R", envir = e3)
  sys.source("robust_settings.R", envir = e3)
  e3$REAL <- e3$load_real(".")
})
pr3 <- readRDS(file.path(HERE, "results", "robust_formal_priors.rds"))
out3 <- do.call(rbind, lapply(pr3, function(z) {
  d <- e3$setting_data(e3$SETTINGS[[z$id]], z$rep, e3$REAL)
  stopifnot(isTRUE(all.equal(d$beta, z$beta)))
  check_one("Study 3", z$id, z$rep, d$x, d$y, d$beta, z$priors)
}))

out <- rbind(out1, out3)
write.csv(out, file.path(HERE, "results", "prior_scale_check.csv"), row.names = FALSE)
cat("wrote", nrow(out), "rows\n")

## Scaled fallback
key <- function(pr) setNames(pr, vapply(pr, function(z) paste(z$id, z$rep), ""))
sc1 <- key(readRDS(file.path(HERE, "results", "designed_scaled_priors.rds")))
sc3 <- key(readRDS(file.path(HERE, "results", "robust_scaled_priors.rds")))
raw1 <- key(pr1)
raw3 <- key(pr3)
for (k in names(sc3)) if (is.null(raw3[[k]])) raw3[[k]] <- sc3[[k]]   # m1, m6_snr10
sout1 <- do.call(rbind, lapply(names(sc1), function(k) {
  z <- sc1[[k]]
  des <- e1$designs[[z$id]]
  d <- e1$design_data(des, z$rep, des$seed)
  stopifnot(isTRUE(all.equal(d$beta, z$beta)))
  check_scaled("Study 1", z$id, z$rep, d$x, d$y, d$beta, raw1[[k]]$priors, z$priors)
}))
sout3 <- do.call(rbind, lapply(names(sc3), function(k) {
  z <- sc3[[k]]
  d <- e3$setting_data(e3$SETTINGS[[z$id]], z$rep, e3$REAL)
  stopifnot(isTRUE(all.equal(d$beta, z$beta)))
  check_scaled("Study 3", z$id, z$rep, d$x, d$y, d$beta, raw3[[k]]$priors, z$priors)
}))
sout <- rbind(sout1, sout3)
write.csv(sout, file.path(HERE, "results", "prior_scale_check_scaled.csv"), row.names = FALSE)
cat("wrote", nrow(sout), "scaled rows;", sum(!sout$kept_same), "with changed kept coefficients\n")
