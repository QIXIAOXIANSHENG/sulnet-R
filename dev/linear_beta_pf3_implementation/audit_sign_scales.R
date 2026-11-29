source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
d <- draw_data(180099L, -.3, 500L, 20L, .25)
signs <- SUPPLIED_SIGNS
zeta <- c(.02, .001, .00005); tau <- c(.1, .001, 0)
get_coef <- function(f) rbind(as.vector(f$gamma0), do.call(cbind, lapply(f$gamma, as.matrix)))
fit_call <- function(fun, x = d$x, y = d$y, beta = signs, pf3 = rep(1, 20), z = zeta, t = tau) {
  fun(x, y, beta = beta, pf3 = pf3, zeta = z, tau = t,
      standardize = FALSE, method = "zeta_tau", eps = EPS, maxit = MAXIT)
}
checks <- c()
for (mode in c("current", "proposed")) {
  fun <- make_scaled_fitter(1, mode)
  baseline <- fit_call(if (mode == "current") FIT$corrected else FIT$proposed)
  unit <- fit_call(fun)
  checks[paste0(mode, "_scale1_matches_previous")] <- max(abs(get_coef(unit)-get_coef(baseline)))
  multiplied <- fit_call(fun, beta = signs*17)
  checks[paste0(mode, "_global_input_beta_cancels")] <- max(abs(get_coef(multiplied)-get_coef(unit)))
  confidence <- ifelse(signs != 0, 1, .1)
  f <- fit_call(make_scaled_fitter(4, mode), pf3 = confidence)
  checks[paste0(mode, "_effective_scale_ratio_error")] <- max(abs(f$beta[1:2]/unit$beta[1:2]-4))
  pf1_equivalent <- ifelse(signs != 0, 1/4, 1)
  pf3_equivalent <- if (mode == "current") confidence*pf1_equivalent else confidence
  equivalent <- make_scaled_fitter(1, mode)(d$x, d$y, beta = signs,
    pf1 = pf1_equivalent, pf3 = pf3_equivalent, zeta = zeta, tau = tau,
    standardize = FALSE, method = "zeta_tau", eps = EPS, maxit = MAXIT)
  checks[paste0(mode, "_penalty_factor_equivalence")] <- max(abs(get_coef(f)-get_coef(equivalent)))
  doubled <- fit_call(make_scaled_fitter(4, mode), pf3 = confidence*11, t = tau/11)
  checks[paste0(mode, "_global_pf3_tau_redundancy")] <- max(abs(get_coef(f)-get_coef(doubled)))
  xx <- d$x; xx[, 2L] <- xx[, 2L]*10
  changed <- fit_call(make_scaled_fitter(4, mode), x = xx, y = d$y*3,
                      pf3 = confidence, z = zeta*9, t = tau*9)
  b <- get_coef(changed)/3; b[3L, ] <- b[3L, ]*10
  checks[paste0(mode, "_units_error")] <- max(abs(b-get_coef(f)))
  residual <- d$y-cbind(1, d$x) %*% get_coef(f)
  gradient <- sweep(crossprod(d$x, residual)/nrow(d$x), 1L, f$beta, "*")
  theta <- sweep(get_coef(f)[-1L, ], 1L, f$beta, "/")
  grid <- expand.grid(zeta = f$zeta, tau = f$tau)
  positive <- rep(grid$zeta, each = ncol(d$x))
  extra <- rep(grid$tau, each = ncol(d$x))*rep(f$pf3.effective, nrow(grid))
  violation <- ifelse(theta > 0, abs(gradient-positive),
    ifelse(theta < 0, abs(gradient+positive+extra), pmax(gradient-positive, -gradient-positive-extra, 0)))
  checks[paste0(mode, "_KKT_violation")] <- max(violation)
  checks[paste0(mode, "_intercept_gradient")] <- max(abs(colMeans(residual)))
  if (mode == "proposed") checks["confidence_independent_of_magnitude"] <-
    max(abs(f$pf3.effective/f$standardized.magnitude-confidence))
}
write.csv(data.frame(check = names(checks), value = checks),
          file.path(SCALE_OUT, "numerical_audit.csv"), row.names = FALSE)
print(checks)
stopifnot(max(checks) < 1e-6)
