## Numerical and semantic checks of the experimental copy only.
source("dev/linear_beta_pf3_implementation/compare_pf3.R")
r <- readRDS(file.path(OUT, "pilot", "rep_160001.rds"))
d <- draw_data(r$seed, -.3, 500L, 20L, .25)
f <- r$fits$proposed
checks <- c(installed_SD_correction = 1)
checks["candidate_factor_error"] <- max(abs(f$factors[, 1L] - f$magnitude))
checks["tau0_coefficient_difference"] <- r$tau0_agreement["coef"]
checks["tau0_CV_difference"] <- r$tau0_agreement["CV"]
residual <- d$y - cbind(1, d$x) %*% f$coef
gradient <- sweep(crossprod(d$x, residual) / d$n, 1L, f$weights, "*")
theta <- sweep(f$coef[-1L, ], 1L, f$weights, "/")
positive <- rep(f$table$zeta, each = d$p)
extra <- rep(f$table$tau, each = d$p) * rep(f$factors[, 1L], nrow(f$table))
violation <- ifelse(theta > 0, abs(gradient - positive),
  ifelse(theta < 0, abs(gradient + positive + extra),
         pmax(gradient - positive, -gradient - positive - extra, 0)))
checks["KKT_max_violation"] <- max(violation)
checks["intercept_max_gradient"] <- max(abs(colMeans(residual)))
strong <- lapply(r$fits, function(a) a$coef[, which(a$table$tau == max(a$table$tau)), drop = FALSE])
checks["saturated_coefficient_difference"] <- max(abs(strong$corrected - strong$proposed))

## Check an interior point where coefficients with negative theta are present.
pick <- which(f$table$tau > 0 & f$table$tau < f$grid$tmax * 1e-3 & f$table$FP >= 6)
i <- pick[ceiling(length(pick) / 2)]
grid <- as.list(f$table[i, c("zeta", "tau")])
reference <- path_fit(d$x, d$y, sign(d$truth), grid, "proposed")
double_c <- path_fit(d$x, d$y, sign(d$truth), list(zeta = grid$zeta, tau = grid$tau/2),
                     "proposed", confidence = rep(2, d$p))
checks["confidence_times2_tau_div2_error"] <- max(abs(reference$coef - double_c$coef))
xx <- d$x; xx[, 2L] <- 10 * xx[, 2L]
changed_x <- path_fit(xx, d$y, sign(d$truth), grid, "proposed")
back <- changed_x$coef; back[3L, ] <- 10 * back[3L, ]
checks["predictor_units_error"] <- max(abs(back - reference$coef))
changed_y <- path_fit(d$x, 10 * d$y, sign(d$truth),
                      list(zeta = grid$zeta*100, tau = grid$tau*100), "proposed")
checks["response_units_error"] <- max(abs(changed_y$coef/10 - reference$coef))
tight <- path_fit(d$x, d$y, sign(d$truth), grid, "proposed", eps = 1e-14)
checks["tighter_tolerance_error"] <- max(abs(tight$coef - reference$coef))
## A mixed-confidence vector and non-unit beta magnitudes must retain c_j.
confidence <- c(1, .8, rep(.25, 18))
prior <- c(1, -.3, rep(0, 18))
mixed <- path_fit(d$x, d$y, prior, grid, "proposed", confidence)
checks["confidence_after_magnitude_rescaling_error"] <- max(abs(mixed$factors/mixed$magnitude - confidence))
confidence[3L] <- 0
zero_one <- path_fit(d$x, d$y, prior, grid, "proposed", confidence)
checks["one_zero_confidence_factor"] <- zero_one$factors[3L]
write.csv(data.frame(check = names(checks), value = checks), file.path(OUT, "numerical_audit.csv"), row.names = FALSE)
print(checks)
stopifnot(checks["candidate_factor_error"] < 1e-12,
          checks["KKT_max_violation"] < 1e-6,
          checks["confidence_after_magnitude_rescaling_error"] < 1e-12,
          max(checks[c("predictor_units_error", "response_units_error",
                       "confidence_times2_tau_div2_error", "tighter_tolerance_error")]) < 1e-5)
write.csv(data.frame(variable = colnames(d$x), corrected_weight = f$weights,
                     magnitude = f$magnitude, confidence = 1,
                     effective_factor = f$factors[, 1L]),
           file.path(OUT, "representative_weights.csv"), row.names = FALSE)
