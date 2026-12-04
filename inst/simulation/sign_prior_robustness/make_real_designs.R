## Builds real_designs.rds for the semi-synthetic settings (boston, cps):
## the real predictor rows of each dataset and its "sparse" truth from the
## sign-prior simulation (inst/sign_prior_data/simulation/make_sim_designs.R).
##   Rscript make_real_designs.R <prepared_sign/gaussian dir> <sim_designs.rds> <out dir>
args <- commandArgs(trailingOnly = TRUE)
prep <- args[1]
designs <- readRDS(args[2])
out_dir <- args[3]
out <- list()
for (nm in c("BostonHousing2", "CPS1985")) {
  dat <- readRDS(file.path(prep, paste0(nm, ".rds")))
  des <- designs[[paste0(nm, "_sparse_real")]]
  stopifnot(identical(des$dataset, nm), des$family == "gaussian")
  out[[nm]] <- list(name = nm, x = dat$x, beta = des$beta, a = des$a, sigma = des$sigma,
    theory_prior = dat$prior, source = paste0(des$id, " (", des$how, ")"))
}
saveRDS(out, file.path(out_dir, "real_designs.rds"))
for (nm in names(out)) {
  o <- out[[nm]]
  mu <- o$a + drop(o$x %*% o$beta)
  cat(sprintf("%s: n = %d, p = %d, signals = %d, SNR = %.2f\n", nm, nrow(o$x), ncol(o$x),
    sum(o$beta != 0), var(mu) / o$sigma^2))
}
