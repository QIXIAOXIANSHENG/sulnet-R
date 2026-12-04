## Neighboring-state price coefficient (log_real_pimin) of the three suni2D fits
## of the observed-outcome benchmark on Cigar, at CV min and 1-SE, every split.
## Run on Argon from ~/sulnet/sign_data.
out <- do.call(rbind, lapply(c("suni2D_zeta_tau", "suni2D_sign", "suni2D_sign_max"), function(m) {
  f <- list.files("results/reps/gaussian/Cigar", pattern = paste0("_", m, "[.]rds$"), full.names = TRUE)
  do.call(rbind, lapply(f, function(ff) {
    r <- readRDS(ff)
    j <- match("log_real_pimin", names(r$kept))
    data.frame(split = r$split, method = m, rule = c("min", "1se"),
      coef = c(r$coef[j], if (is.null(r$coef_1se)) NA else r$coef_1se[j]))
  }))
}))
print(table(out$method, out$rule))
print(aggregate(coef ~ method + rule, out, function(v) c(pos = sum(v > 0), zero = sum(v == 0), neg = sum(v < 0))))
write.csv(out, "~/sulnet/sign_panel/results/cigar_suni_pimin.csv", row.names = FALSE)
