## Numerical audits and illustrative ablations; does not change the frozen rule.
source("inst/simulation/linear_rashomon_setting/rashomon.R")
r <- readRDS(file.path(OUT, "confirmation", "rep_001.rds"))
d <- draw_data(r$seed, r$b2, r$n, r$p, r$sigma)
su <- r$suni
checks <- numeric()
expected <- slopes(d$x, d$y)
expected[1:2] <- c(1, -1) * median(abs(cor(d$x, d$y)))
checks["first_stage_max_abs_error"] <- max(abs(expected - su$beta))
residual <- d$y - cbind(1, d$x) %*% su$coef
g <- sweep(crossprod(d$x, residual) / d$n, 1L, su$beta, "*")
theta <- sweep(su$coef[-1L, ], 1L, su$beta, "/")
z <- rep(su$table$zeta, each = d$p)
t <- rep(su$table$tau, each = d$p)
violation <- ifelse(theta > 0, abs(g - z),
                    ifelse(theta < 0, abs(g + z + t), pmax(g - z, -g - z - t, 0)))
checks["KKT_max_absolute_violation"] <- max(violation)
checks["intercept_gradient_max"] <- max(abs(colMeans(residual)))
zero <- which(su$table$tau == 0)
f <- glmnet::glmnet(sweep(d$x, 2L, su$beta, "*"), d$y,
                    lambda = su$grid$zeta, standardize = FALSE, thresh = EPS, maxit = MAXIT)
c0 <- rbind(f$a0, sweep(as.matrix(f$beta), 1L, su$beta, "*"))
checks["tau0_glmnet_coefficient_max_abs_error"] <- max(abs(c0 - su$coef[, zero]))
one <- which(abs(su$table$tau / r$scale["tmax"] - 1) < 1e-10)
ten <- which(abs(su$table$tau / r$scale["tmax"] - 10) < 1e-10)
checks["saturation_coefficient_max_abs_error"] <- max(abs(su$coef[, one] - su$coef[, ten]))
cmp <- r$comparisons$unilasso
pair <- as.list(cmp$chosen[1L, c("zeta", "tau")])
tight <- suni_cv(d, pair, eps = 1e-14)
checks["tight_coefficient_max_abs_error"] <- max(abs(tight$coef[, 1L] - cmp$coef))
checks["tight_CV_abs_error"] <- abs(tight$table$CV - cmp$chosen$CV)
official <- sulnet::cv.suni2D(d$x, d$y, beta = sign(d$truth), foldid = d$foldid,
                              zeta = pair$zeta, tau = pair$tau, standardize = FALSE,
                              eps = EPS, maxit = MAXIT)
checks["official_CV_mean_abs_error"] <- abs(as.numeric(official$cvm) - cmp$chosen$CV)
checks["official_observation_SE"] <- as.numeric(official$cvsd)
checks["study_fold_SE"] <- cmp$chosen$SE
stopifnot(checks[1L] < 1e-12,
          checks["KKT_max_absolute_violation"] < 1e-6,
          checks["tau0_glmnet_coefficient_max_abs_error"] < 1e-4,
          checks["tight_CV_abs_error"] < 1e-7,
          checks["official_CV_mean_abs_error"] < 1e-6)
write.csv(data.frame(check = names(checks), value = checks), file.path(OUT, "numerical_audit.csv"), row.names = FALSE)
print(checks)

## All-zero/NA priors mean 'use marginal slopes', not 'exclude'.
list_na <- tryCatch({
  suni_fit(d$x, d$y, list(c(1L, 2L), c(1, NA_real_)), pair$zeta, pair$tau)
  "accepted"
}, error = function(e) conditionMessage(e))
writeLines(list_na, file.path(OUT, "list_NA_prior_check.txt"))

## These are single-dataset illustrations, not new confirmation regimes.
priors <- list(no_prior = NULL, only_X2_prior = c(0, -1, rep(0, d$p - 2L)))
ablation <- list()
for (nm in names(priors)) {
  prior <- priors[[nm]]
  scale <- grid_scale(d, prior)
  f <- suni_cv(d, make_grid(scale, r$rule), prior)
  compare <- compare_one(r$baselines$unilasso, f, d$truth)
  best <- which.min(f$table$CV)
  ablation[[nm]] <- list(table = f$table, comparison = compare,
                         cv_min = f$table[best, ], cv_min_coef = f$coef[, best])
}
ablation$oracle_tau0 <- list(comparison = compare_one(r$baselines$unilasso,
  list(table = su$table[zero, ], coef = su$coef[, zero], loss = su$loss[, zero]), d$truth))
saveRDS(ablation, file.path(OUT, "representative_ablations.rds"))
print(lapply(ablation, function(a) a$comparison$chosen))

## Concrete unit-sensitivity diagnostics of the first-stage weighting.
unit_weights <- function(x, y) {
  f <- suni_fit(x, y, sign(d$truth), pair$zeta, pair$tau)
  f$beta
}
xx <- d$x; xx[, 2L] <- 10 * xx[, 2L]
weights <- data.frame(variable = colnames(d$x), original = su$beta,
                       y_times_10 = unit_weights(d$x, 10 * d$y),
                       X2_times_10 = unit_weights(xx, d$y))
write.csv(weights, file.path(OUT, "first_stage_unit_sensitivity.csv"), row.names = FALSE)
