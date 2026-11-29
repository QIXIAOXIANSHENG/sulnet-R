arguments <- commandArgs(TRUE)
if (length(arguments)) .libPaths(c(arguments[[1L]], .libPaths()))
suppressPackageStartupMessages(library(sulnet))

namespace <- asNamespace("sulnet")
updated <- new.env(parent = namespace)
sys.source("R/suniZTpath.r", envir = updated)
sys.source("R/suni2D.r", envir = updated)
sys.source("R/cv.suni2D.r", envir = updated)

set.seed(48391)
n <- 120L
p <- 6L
x <- matrix(rnorm(n * p), n, p)
x[, 2L] <- x[, 1L] + x[, 2L]
y <- drop(x %*% c(1, -.3, rep(0, p - 2L))) + rnorm(n, sd = .25)
signs <- c(1, -1, rep(0, p - 2L))
confidence <- c(1, .7, .2, .4, .8, 1)
zeta <- c(.1, .02, .004)
tau <- c(.2, .04, 0)

coef_grid <- function(fit) {
  rbind(as.vector(fit$gamma0), do.call(cbind, lapply(fit$gamma, as.matrix)))
}
max_core_difference <- function(a, b) {
  max(abs(c(
    coef_grid(a) - coef_grid(b),
    a$beta - b$beta,
    a$beta0 - b$beta0,
    a$zeta - b$zeta,
    a$tau - b$tau
  )))
}
expect_error <- function(expression, pattern) {
  message <- tryCatch({
    force(expression)
    NA_character_
  }, error = conditionMessage)
  stopifnot(!is.na(message), grepl(pattern, message, fixed = TRUE))
}

common <- list(
  x = x, y = y, beta = signs, pf3 = confidence,
  zeta = zeta, tau = tau, method = "zeta_tau",
  standardize = FALSE, eps = 1e-12, maxit = 1e7
)
installed_default <- do.call(sulnet::suni2D, common)
updated_default <- do.call(updated$suni2D, common)
default_error <- max_core_difference(installed_default, updated_default)
standardized_default <- common
standardized_default$standardize <- TRUE
standardized_error <- max_core_difference(
  do.call(sulnet::suni2D, standardized_default),
  do.call(updated$suni2D, standardized_default)
)

magnitude <- abs(updated_default$beta) * apply(x, 2L, sd) / sd(y)
explicit_adjustment <- common
explicit_adjustment$pf3 <- confidence * magnitude
explicit_adjustment <- do.call(updated$suni2D, explicit_adjustment)
switched <- common
switched$pf3.adjust <- TRUE
switched <- do.call(updated$suni2D, switched)
switch_error <- max_core_difference(explicit_adjustment, switched)
public_switch_error <- NA_real_
if ("pf3.adjust" %in% names(formals(sulnet::suni2D))) {
  public_switched <- common
  public_switched$pf3.adjust <- TRUE
  public_switched <- do.call(sulnet::suni2D, public_switched)
  public_switch_error <- max_core_difference(switched, public_switched)
}

other_errors <- c()
for (method in c("lambda_alpha", "sum_rate")) {
  arguments <- list(
    x = x, y = y, beta = signs, standardize = FALSE,
    method = method, eps = 1e-12, maxit = 1e7
  )
  if (method == "lambda_alpha") {
    arguments$lambda <- c(.1, .02)
    arguments$alpha <- c(.5, .75)
  } else {
    arguments$sum <- c(.2, .04)
    arguments$rate <- c(1, 2)
  }
  old <- do.call(sulnet::suni2D, arguments)
  new <- do.call(updated$suni2D, arguments)
  other_errors[method] <- max_core_difference(old, new)
}

foldid <- rep(1:5, length.out = n)
cvfit <- updated$cv.suni2D(
  x, y, foldid = foldid, beta = signs, pf3 = confidence,
  pf3.adjust = TRUE, zeta = zeta, tau = tau,
  method = "zeta_tau", standardize = FALSE,
  eps = 1e-12, maxit = 1e7
)
stopifnot(all(is.finite(cvfit$cvm)))
if ("pf3.adjust" %in% names(formals(sulnet::suni2D))) {
  public_cvfit <- sulnet::cv.suni2D(
    x, y, foldid = foldid, beta = signs, pf3 = confidence,
    pf3.adjust = TRUE, zeta = zeta, tau = tau,
    method = "zeta_tau", standardize = FALSE,
    eps = 1e-12, maxit = 1e7
  )
  stopifnot(max(abs(public_cvfit$cvm - cvfit$cvm)) < 1e-12)
}

automatic <- updated$suni2D(
  x, y, beta = signs, pf3 = confidence, pf3.adjust = TRUE,
  method = "zeta_tau", standardize = FALSE, nzeta = 5, ntau = 4
)
stopifnot(automatic$jerr == 0L, length(automatic$zeta) == 5L,
          length(automatic$tau) == 4L)
automatic_rescaled <- updated$suni2D(
  x, y, beta = signs, pf3 = 3 * confidence, pf3.adjust = TRUE,
  method = "zeta_tau", standardize = FALSE, nzeta = 5, ntau = 4
)
automatic_scale_error <- max(abs(c(
  coef_grid(automatic) - coef_grid(automatic_rescaled),
  automatic$tau - 3 * automatic_rescaled$tau
)))

expect_error(updated$suni2D(
  x, y, beta = signs, pf3.adjust = TRUE, method = "zeta_tau"
), "requires standardize = FALSE")
expect_error(updated$suni2D(
  x, y, beta = signs, pf3.adjust = TRUE, standardize = FALSE,
  method = "lambda_alpha", lambda = c(.1, .02), alpha = c(.5, .75)
), "only for Gaussian zeta_tau fits")
expect_error(updated$suni2D(
  x, y, beta = signs, pf3.adjust = TRUE, standardize = FALSE,
  method = "sum_rate", sum = c(.2, .04), rate = c(1, 2)
), "only for Gaussian zeta_tau fits")
expect_error(updated$suni2D(
  x, y > median(y), beta = signs, pf3.adjust = TRUE,
  standardize = FALSE, method = "zeta_tau", family = "binomial"
), "only for Gaussian zeta_tau fits")

checks <- c(
  default_matches_installed = default_error,
  standardized_default_matches_installed = standardized_error,
  adjusted_matches_explicit_factors = switch_error,
  public_switch_matches_source = public_switch_error,
  lambda_alpha_unchanged = other_errors[["lambda_alpha"]],
  sum_rate_unchanged = other_errors[["sum_rate"]],
  automatic_confidence_scale_invariance = automatic_scale_error,
  cv_switch_completed = as.numeric(all(is.finite(cvfit$cvm))),
  automatic_grid_completed = as.numeric(automatic$jerr == 0L)
)
print(checks)
stopifnot(max(checks[c(
  "default_matches_installed", "standardized_default_matches_installed",
  "adjusted_matches_explicit_factors", "lambda_alpha_unchanged",
  "sum_rate_unchanged", "automatic_confidence_scale_invariance"
)], na.rm = TRUE) < 1e-12,
is.na(checks[["public_switch_matches_source"]]) ||
  checks[["public_switch_matches_source"]] < 1e-12,
all(checks[c("cv_switch_completed", "automatic_grid_completed")] == 1))
