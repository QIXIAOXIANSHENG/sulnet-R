## Sizes of the full-data first-stage priors on the standardized scale
## (|coef| * sd(x_j) / sd(y), the scale on which suni2D weighs them), for
## the observed-outcome study (real predictors, round 1 and 2) and Study 1.
##   Rscript prior_sizes.R        (in ~/sulnet/data_prior on Argon)
## Writes results/prior_sizes.csv: one row per fit and variant with the
## smallest, median and largest nonzero standardized prior, and the largest
## absolute univariate correlation (the scale of the fallback weights).
ROOT <- Sys.getenv("SULNET_ROOT", path.expand("~/sulnet"))
SD <- file.path(ROOT, "sign_data")
source(file.path(SD, "inst/true_data_argon/real_data_lib.R"))
DATA_DIR <- file.path(SD, "prepared_sign")
rows <- list()
add <- function(study, id, rep, v, p, x, y, family) {
  sx <- apply(x, 2, sd)
  if (family == "binomial") sx <- sx * sqrt((nrow(x) - 1) / nrow(x))
  s <- abs(p) * sx / if (family == "gaussian") sd(y) else 1
  nz <- s[p != 0]
  r <- suppressWarnings(abs(cor(x, y)))
  data.frame(study = study, id = id, rep = rep, variant = v, nnz = length(nz),
    smin = if (length(nz)) min(nz) else NA, smed = if (length(nz)) median(nz) else NA,
    smax = if (length(nz)) max(nz) else NA, maxcor = max(r, na.rm = TRUE),
    mincor = min(r, na.rm = TRUE))
}
for (st in c("observed", "observed2")) {
  f <- file.path("results", paste0(st, "_priors.rds"))
  if (!file.exists(f)) next
  pr <- readRDS(f)
  for (z in pr) {
    fam <- if (z$id %in% c("HMDA", "SwissLabor", "mroz", "CreditCard", "Pima")) "binomial" else "gaussian"
    dat <- load_prepared(DATA_DIR, fam, z$id)
    sp <- dat$splits[[z$rep]]
    x <- dat$x[sp$train, z$keep, drop = FALSE]
    y <- dat$y[sp$train]
    for (v in names(z$priors)) rows[[length(rows) + 1L]] <- add(st, z$id, z$rep, v, z$priors[[v]], x, y, fam)
  }
}
## Study 1: unit-variance designs; regenerate x to get exact SDs
RASH <- file.path(ROOT, "sign_rashomon")
source(file.path(RASH, "sign_rashomon_lib.R"))
source(file.path(RASH, "sign_rashomon_settings.R"))
for (st in c("designed", "designed2")) {
  f <- file.path("results", paste0(st, "_priors.rds"))
  if (!file.exists(f)) next
  pr <- readRDS(f)
  for (z in pr) {
    d <- design_data(designs[[z$id]], z$rep, designs[[z$id]]$seed)
    for (v in names(z$priors)) rows[[length(rows) + 1L]] <- add(st, z$id, z$rep, v, z$priors[[v]], d$x, d$y, "gaussian")
  }
}
out <- do.call(rbind, rows)
write.csv(out, "results/prior_sizes.csv", row.names = FALSE)
out$type <- sub("_.*", "", out$variant)
out$type[grepl("^theory", out$variant)] <- "theory"
out$real <- grepl("observed", out$study)
cat("fits:", nrow(out), "\n")
smry <- do.call(rbind, lapply(split(out, list(out$real, out$type), drop = TRUE), function(z) {
  data.frame(real = z$real[1], type = z$type[1], fits = nrow(z),
    q_smin = signif(quantile(z$smin, 0.01, na.rm = TRUE), 3), min_smin = signif(min(z$smin, na.rm = TRUE), 3),
    min_smed = signif(min(z$smed, na.rm = TRUE), 3), share_min_lt_1e3 = mean(z$smin < 1e-3, na.rm = TRUE),
    share_min_lt_1e5 = mean(z$smin < 1e-5, na.rm = TRUE), share_med_lt_1e5 = mean(z$smed < 1e-5, na.rm = TRUE),
    share_range_gt_1e5 = mean(z$smax / z$smin > 1e5, na.rm = TRUE), min_mincor = signif(min(z$mincor), 3))
}))
print(smry, row.names = FALSE)
cat("\nfits with a standardized prior below 1e-5:\n")
low <- out[!is.na(out$smin) & out$smin < 1e-5, ]
print(aggregate(cbind(n = 1) ~ id + variant, low, sum))
