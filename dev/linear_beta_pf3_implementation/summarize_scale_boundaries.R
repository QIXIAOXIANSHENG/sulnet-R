## Evaluate endpoint sensitivity only after the CV selections have been saved.
source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
config <- readRDS(file.path(SCALE_OUT, "frozen_design.rds"))
folder <- file.path(SCALE_OUT, "confirmation_scale_boundary")
results <- do.call(rbind, lapply(config$confirmation_seeds, function(seed) {
  original <- readRDS(file.path(SCALE_OUT, "confirmation", paste0("rep_", seed, ".rds")))
  p <- original$policy
  ids <- unlist(p$selections[grepl("tune_beta|tune_both", names(p$selections))])
  needed <- any(vapply(p$fits[ids], `[[`, 0.0, "scale") == max(config$scales))
  file <- file.path(folder, paste0("rep_", seed, ".rds"))
  if (needed && !file.exists(file)) stop("Incomplete endpoint audit: ", seed)
  extended <- if (needed) readRDS(file) else p
  d <- draw_data(seed, -.3, config$n, config$p, .25)
  do.call(rbind, lapply(names(p$selections)[grepl("tune_beta|tune_both", names(p$selections))], function(m) {
    f <- extended$fits[[extended$selections[[m]]]]; g <- p$fits[[p$selections[[m]]]]
    met <- metrics(f$coef[-1L], d$truth); old_met <- metrics(g$coef[-1L], d$truth)
    data.frame(seed = seed, method = m, audited = needed, CV = f$CV,
      population_MSE = population_mse(f$coef, d),
      population_MSE_change = population_mse(f$coef, d)-population_mse(g$coef, d),
      FP = met$FP, FP_change = met$FP-old_met$FP, exact = met$exact,
      exact_change = as.integer(met$exact)-as.integer(old_met$exact),
      scale = f$scale, relative_confidence = f$relative_confidence,
      CV_change = f$CV-g$CV, coefficient_max_change = max(abs(f$coef-g$coef)))
  }))
}))
write.csv(results, file.path(folder, "evaluated_sensitivity.csv"), row.names = FALSE)
means <- aggregate(cbind(CV, population_MSE, population_MSE_change, FP, FP_change, exact, exact_change) ~ method,
                   results, mean)
write.csv(means, file.path(folder, "mean_metrics.csv"), row.names = FALSE)
paired <- do.call(rbind, lapply(c("tune_beta", "tune_both"), function(label) {
  a <- results[results$method == paste0("proposed_", label), ]
  b <- results[results$method == paste0("current_", label), ]
  stopifnot(identical(a$seed, b$seed))
  x <- a$population_MSE-b$population_MSE; se <- sd(x)/sqrt(length(x))
  data.frame(comparison = paste0("proposed_minus_current_", label),
    mean_difference = mean(x), MC_SE = se,
    lower95 = mean(x)-qt(.975, length(x)-1L)*se, upper95 = mean(x)+qt(.975, length(x)-1L)*se)
}))
primary <- read.csv(file.path(SCALE_OUT, "summary", "replicate_metrics.csv"))
adaptive <- primary[primary$method == "adalasso_uni", ]
for (mode in c("current", "proposed")) {
  a <- results[results$method == paste0(mode, "_tune_both"), ]
  stopifnot(identical(a$seed, adaptive$seed))
  x <- a$population_MSE-adaptive$population_MSE; se <- sd(x)/sqrt(length(x))
  paired <- rbind(paired, data.frame(comparison = paste0(mode, "_both_minus_adalasso"),
    mean_difference = mean(x), MC_SE = se,
    lower95 = mean(x)-qt(.975, length(x)-1L)*se, upper95 = mean(x)+qt(.975, length(x)-1L)*se))
}
write.csv(paired, file.path(folder, "paired_summary.csv"), row.names = FALSE)
print(means, row.names = FALSE); print(paired, row.names = FALSE)
cat("Audited datasets:", length(unique(results$seed[results$audited])), "\n")
cat("Max test MSE change:", max(abs(results$population_MSE_change)), "\n")
