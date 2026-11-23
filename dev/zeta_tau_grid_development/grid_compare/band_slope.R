## Shape of the 1-SE set: regress log(tau) and log(zeta + tau) on log(zeta)
## over the interior (tau > 0, some negative coefficient) points of neg21 that
## lie within 1 SE of the better baseline.  A slope of 0 means a constant
## value along the band.
##
## Usage: Rscript band_slope.R out_dir

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results"
files <- list.files(file.path(out_dir, "reps"), "rds$", full.names = TRUE)
res <- t(vapply(files, function(f) {
  r <- readRDS(f)
  pr <- r$pairs$neg21
  z <- r$zeta[pr$k]
  inR <- pr$cvm <= r$baseline[["thr_1se"]] & pr$tau > 0 &
    is.finite(pr$tau) & pr$neg > 0
  if (sum(inR) <= 5) return(c(slope_tau = NA_real_, slope_neg_threshold = NA_real_))
  c(slope_tau = unname(coef(lm(log(pr$tau[inR]) ~ log(z[inR])))[2]),
    slope_neg_threshold = unname(coef(lm(log(z[inR] + pr$tau[inR]) ~
      log(z[inR])))[2]))
}, c(slope_tau = 0, slope_neg_threshold = 0)))
grp <- sub("_b[0-9]+[.]rds$", "", basename(files))
print(aggregate(res, list(setting = grp),
  function(x) round(median(x, na.rm = TRUE), 3)))
