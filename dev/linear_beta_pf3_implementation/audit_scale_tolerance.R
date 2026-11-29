source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
rows <- list()
for (seed in c(180003L, 180004L, 180005L)) {
  d <- draw_data(seed, -.3, 500L, 20L, .25)
  for (stage in c("pilot", "pilot_scale_boundary")) {
    r <- readRDS(file.path(SCALE_OUT, stage, paste0("rep_", seed, ".rds")))
    p <- if (stage == "pilot") r$policy else r
    for (mode in c("current", "proposed")) {
      f <- p$fits[[p$selections[[paste0(mode, "_tune_both")]]]]
      tight <- scaled_path(d$x, d$y, SUPPLIED_SIGNS, f$scale, f$relative_confidence,
                           mode, f$selected$zeta, f$selected$tau, eps = 1e-14)
      rows[[length(rows)+1L]] <- data.frame(seed = seed, stage = stage, mode = mode,
        scale = f$scale, relative_confidence = f$relative_confidence,
        coefficient_max_change = max(abs(tight$coef[, 1L]-f$coef)),
        fitted_value_max_change = max(abs(cbind(1, d$x) %*% (tight$coef[, 1L]-f$coef))))
    }
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(SCALE_OUT, "large_scale_tolerance.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
stopifnot(max(tab$coefficient_max_change) < 1e-5)
