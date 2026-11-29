## Run from the repository root. No package namespace or original file changes.
## Rscript dev/linear_beta_pf3_implementation/compare_pf3.R pilot
## Rscript dev/linear_beta_pf3_implementation/compare_pf3.R freeze
## Rscript dev/linear_beta_pf3_implementation/compare_pf3.R confirm 1 500
suppressPackageStartupMessages({library(sulnet); library(glmnet); library(uniLasso)})
ROOT <- file.path("dev", "linear_beta_pf3_implementation")
ARCHIVE <- file.path(ROOT, "linear_rashomon_setting")
OUT <- file.path(ROOT, "results")
dir.create(OUT, showWarnings = FALSE)
EPS <- 1e-12
MAXIT <- 10000000L
METHODS <- c("adalasso_uni", "unilasso", "unilasso_no_loo")
glmnet::glmnet.control(fdev = 0, devmax = 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

## Import only unchanged helper definitions. Do not run the relocated archive's
## bootstrap, main function, directory creation, or obsolete absolute paths.
helpers <- c("draw_data", "slopes", "logseq", "cvstats", "metrics",
             "baseline_path", "baseline_cv", "compare_one", "wilson")
for (expr in parse(file.path(ARCHIVE, "rashomon.R"))) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% helpers) eval(expr)
}
stopifnot(all(vapply(helpers, exists, FALSE, mode = "function")))

## A private function environment dispatches only Gaussian zeta_tau to the
## candidate copy. The installed namespace and DLL are never patched.
candidate_env <- new.env(parent = asNamespace("sulnet"))
sys.source(file.path(ROOT, "suniZTpath.r"), envir = candidate_env)
candidate_env$suni2D <- get("suni2D", asNamespace("sulnet"))
environment(candidate_env$suni2D) <- candidate_env
FIT <- list(corrected = sulnet::suni2D, proposed = candidate_env$suni2D)

rule <- readRDS(file.path(ARCHIVE, "results", "frozen_design.rds"))$rule
dense_rule <- readRDS(file.path(ARCHIVE, "results", "refinement", "local121.rds"))$rule

path_fit <- function(x, y, prior, grid, method, confidence = rep(1, ncol(x)), eps = EPS) {
  f <- FIT[[method]](x, y, beta = prior, zeta = grid$zeta, tau = grid$tau,
    pf3 = confidence, standardize = FALSE, method = "zeta_tau", eps = eps, maxit = MAXIT)
  if (f$jerr != 0L || anyNA(f$gamma0)) stop("Incomplete grid")
  b <- rbind(as.vector(f$gamma0), do.call(cbind, lapply(f$gamma, as.matrix)))
  list(coef = b, weights = f$beta, magnitude = abs(f$beta) * apply(x, 2L, sd) / sd(y),
       factors = if (method == "proposed") f$pf3.effective else confidence,
       zeta = f$zeta, tau = f$tau, npass = f$npass)
}
penalty_grid <- function(d, prior, method, grid_rule = rule, confidence = rep(1, d$p)) {
  f <- path_fit(d$x, d$y, prior, list(zeta = c(1, .1, .01), tau = 0), method, confidence)
  xc <- scale(d$x, scale = FALSE)
  ff <- sweep(xc, 2L, f$weights, "*")
  yc <- d$y - mean(d$y)
  zmax <- max(abs(drop(crossprod(ff, yc))) / d$n) * (1 + 1e-9)
  bound <- sqrt(colMeans(ff^2)) * sqrt(mean(yc^2))
  use <- f$factors > 0
  tmax <- max(bound[use] / f$factors[use]) * (1 + 1e-6)
  list(zeta = zmax * grid_rule$zrel, tau = tmax * grid_rule$trel,
       zmax = zmax, tmax = tmax)
}
population_mse <- function(coef, d) {
  if (is.null(dim(coef))) coef <- matrix(coef, ncol = 1L)
  delta <- coef[-1L, , drop = FALSE] - d$truth
  d$sigma^2 + coef[1L, ]^2 + (delta[1L, ] + delta[2L, ])^2 +
    delta[2L, ]^2 + colSums(delta[-c(1L, 2L), , drop = FALSE]^2)
}
fit_cv <- function(d, method, grid_rule = rule, confidence = rep(1, d$p), prior = sign(d$truth)) {
  grid <- penalty_grid(d, prior, method, grid_rule, confidence)
  full <- path_fit(d$x, d$y, prior, grid, method, confidence)
  loss <- matrix(NA_real_, 10L, ncol(full$coef))
  factors <- matrix(NA_real_, d$p, 11L)
  factors[, 1L] <- full$factors
  for (k in 1:10) {
    tr <- d$foldid != k
    f <- path_fit(d$x[tr, ], d$y[tr], prior, grid, method, confidence)
    prediction <- cbind(1, d$x[!tr, ]) %*% f$coef
    loss[k, ] <- colMeans((d$y[!tr] - prediction)^2)
    factors[, k + 1L] <- f$factors
  }
  cv <- cvstats(loss)
  tab <- cbind(expand.grid(zeta = full$zeta, tau = full$tau), CV = cv$mean,
               SE = cv$se, metrics(full$coef[-1L, ], d$truth),
               population_MSE = population_mse(full$coef, d))
  selected <- which.min(tab$CV)
  zero <- which(tab$tau == 0)
  zero_min <- zero[which.min(tab$CV[zero])]
  list(table = tab, coef = full$coef, loss = loss, grid = grid, factors = factors,
       weights = full$weights, magnitude = full$magnitude, selected = selected,
       selected_coef = full$coef[, selected], selected_loss = loss[, selected],
       selected_table = tab[selected, ], zero_min = zero_min,
       zero_table = tab[zero_min, ], zero_coef = full$coef[, zero_min],
       zero_loss = loss[, zero_min])
}
verify_installation <- function() {
  d <- draw_data(160001L, -.3, 500L, 20L, .25)
  f <- path_fit(d$x, d$y, sign(d$truth), list(zeta = c(1, .1, .01), tau = 0), "corrected")
  expected <- slopes(d$x, d$y)
  expected[1:2] <- c(1, -1) * median(abs(cor(d$x, d$y))) * sd(d$y) / apply(d$x[, 1:2], 2L, sd)
  stopifnot(max(abs(expected - f$weights)) < 1e-12)
  invisible(TRUE)
}
verify_installation()

run_rep <- function(seed, stage, grid_rule = rule, confidence = rep(1, 20L), keep_full = FALSE) {
  file <- file.path(OUT, stage, paste0("rep_", seed, ".rds"))
  if (file.exists(file)) return(invisible(readRDS(file)))
  start <- proc.time()[3L]; warnings <- character()
  result <- withCallingHandlers({
    d <- draw_data(seed, -.3, 500L, 20L, .25)
    baselines <- setNames(lapply(METHODS, function(m) baseline_cv(d, m)), METHODS)
    for (m in METHODS) baselines[[m]]$table$population_MSE <- population_mse(baselines[[m]]$coef, d)
    fits <- lapply(names(FIT), function(m) fit_cv(d, m, grid_rule, confidence))
    names(fits) <- names(FIT)
    comparisons <- lapply(fits, function(f) lapply(baselines, compare_one, su = f, truth = d$truth))
    zero <- lapply(fits, function(f) which(f$table$tau == 0))
    agreement <- c(coef = max(abs(fits$corrected$coef[, zero$corrected] - fits$proposed$coef[, zero$proposed])),
                   CV = max(abs(fits$corrected$table$CV[zero$corrected] - fits$proposed$table$CV[zero$proposed])))
    delta <- fits$proposed$selected_loss - fits$corrected$selected_loss
    paired <- c(difference = mean(delta), difference_SE = sd(delta) / sqrt(10))
    if (!keep_full) fits <- lapply(fits, function(f) {f$coef <- NULL; f$loss <- NULL; f})
    list(seed = seed, fold_seed = d$fold_seed, foldid = d$foldid,
         confidence = confidence, baselines = baselines, fits = fits,
         comparisons = comparisons, tau0_agreement = agreement, paired_CV = paired)
  }, warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
  result$warnings <- warnings; result$seconds <- proc.time()[3L] - start
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file)
  cat(stage, seed, "seconds", round(result$seconds, 2), "CV",
       paste(vapply(result$fits, function(f) round(f$selected_table$CV, 6), 0.0), collapse = "/"), "\n")
  flush.console()
  invisible(result)
}

freeze <- function() {
  files <- c("DESCRIPTION", "R/suniZTpath.r", "R/suni2D.r", "src/betaFIT.f90", "src/suniZTNET.f90",
             file.path(ROOT, "suniZTpath.r"), file.path(ROOT, "compare_pf3.R"))
  dll <- getLoadedDLLs()[["sulnet"]][["path"]]
  config <- list(n = 500L, p = 20L, b2 = -.3, sigma = .25,
                 seeds = 920001:920500, confidence = rep(1, 20), rule = rule,
                 package = as.character(packageVersion("sulnet")),
                 files = tools::md5sum(c(files, dll)),
                 timestamp = format(Sys.time(), tz = "UTC"))
  target <- file.path(OUT, "frozen_comparison.rds")
  if (file.exists(target)) {
    old <- readRDS(target)
    stopifnot(identical(old$rule, config$rule), identical(old$files, config$files))
  } else saveRDS(config, target)
  write.csv(data.frame(path = names(config$files), md5 = as.character(config$files)),
            file.path(OUT, "source_hashes.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
}
main <- function() {
  args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "pilot"
  if (mode == "pilot") {
    lo <- if (length(args) >= 2) as.integer(args[2]) else 1L
    hi <- if (length(args) >= 3) as.integer(args[3]) else 50L
    for (i in lo:hi) run_rep(160000L + i, "pilot", keep_full = i == 1L)
  } else if (mode == "refine") {
    for (i in c(1L, 2L, 3L)) run_rep(160000L + i, "refinement", dense_rule, keep_full = TRUE)
  } else if (mode == "freeze") {
    freeze()
  } else if (mode == "confirm") {
    config <- readRDS(file.path(OUT, "frozen_comparison.rds"))
    stopifnot(identical(tools::md5sum(names(config$files)), config$files))
    lo <- if (length(args) >= 2) as.integer(args[2]) else 1L
    hi <- if (length(args) >= 3) as.integer(args[3]) else 500L
    for (i in lo:hi) run_rep(config$seeds[i], "confirmation", config$rule,
                             config$confidence, keep_full = i == 1L)
  } else stop("Unknown mode")
}
if (sys.nframe() == 0L) main()
