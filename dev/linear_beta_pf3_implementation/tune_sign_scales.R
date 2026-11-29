## Sign-only tuning experiment. Run from the repository root in fresh Rscript.
## Fitting/selection functions accept x, y, folds, and supplied signs only.
source("dev/linear_beta_pf3_implementation/compare_pf3.R")
source(file.path(ROOT, "suniZTpath_scaled.r"))
SCALE_OUT <- file.path(ROOT, "scale_results")
dir.create(SCALE_OUT, showWarnings = FALSE)
SUPPLIED_SIGNS <- c(1, -1, rep(0, 18)) # fixed external inputs; 0 means unknown

scale_config <- function(dense = FALSE) {
  list(scales = c(1, .25, 4, 16, 64, 256, 1024),
       relative_confidence = c(1, 0, .1, 10),
       zrel = c(logseq(1, 1e-6, if (dense) 121L else 61L), 0),
       trel = c(logseq(10, 1e-6, if (dense) 53L else 27L), 0),
       signs = SUPPLIED_SIGNS, n = 500L, p = 20L,
       pilot_seeds = 180001:180050, confirmation_seeds = 930001:930200,
       eps = EPS, maxit = MAXIT)
}

scaled_path <- function(x, y, signs, scale, relative_confidence, mode, zeta, tau, eps = EPS) {
  confidence <- ifelse(signs != 0, 1, relative_confidence)
  fun <- make_scaled_fitter(scale, mode)
  f <- fun(x, y, beta = signs, pf3 = confidence, zeta = zeta, tau = tau,
           method = "zeta_tau", standardize = FALSE, eps = eps, maxit = MAXIT)
  if (f$jerr != 0L || anyNA(f$gamma0)) stop("Incomplete scale grid")
  list(coef = rbind(as.vector(f$gamma0), do.call(cbind, lapply(f$gamma, as.matrix))),
       weights = f$beta, magnitude = f$standardized.magnitude,
       factors = f$pf3.effective, zeta = f$zeta, tau = f$tau)
}

scaled_grid <- function(x, y, signs, scale, relative_confidence, mode, config) {
  probe <- scaled_path(x, y, signs, scale, relative_confidence, mode,
                       c(1, .1, .01), 0)
  fc <- sweep(scale(x, scale = FALSE), 2L, probe$weights, "*")
  yc <- y - mean(y)
  zmax <- max(abs(drop(crossprod(fc, yc))) / nrow(x)) * (1+1e-9)
  use <- probe$factors > 0
  tmax <- max(sqrt(colMeans(fc^2))[use] * sqrt(mean(yc^2)) /
                probe$factors[use]) * (1+1e-6)
  list(zeta = zmax * config$zrel, tau = tmax * config$trel,
       zmax = zmax, tmax = tmax)
}

cv_configuration <- function(x, y, foldid, signs, scale, relative_confidence, mode, config) {
  grid <- scaled_grid(x, y, signs, scale, relative_confidence, mode, config)
  full <- scaled_path(x, y, signs, scale, relative_confidence, mode, grid$zeta, grid$tau)
  loss <- matrix(NA_real_, max(foldid), ncol(full$coef))
  fold_weights <- fold_factors <- matrix(NA_real_, ncol(x), max(foldid))
  for (k in seq_len(max(foldid))) {
    tr <- foldid != k
    f <- scaled_path(x[tr, ], y[tr], signs, scale, relative_confidence, mode,
                     grid$zeta, grid$tau)
    prediction <- cbind(1, x[!tr, ]) %*% f$coef
    loss[k, ] <- colMeans((y[!tr] - prediction)^2)
    fold_weights[, k] <- f$weights; fold_factors[, k] <- f$factors
  }
  cv <- cvstats(loss)
  index <- which.min(cv$mean)
  coordinates <- expand.grid(zeta = full$zeta, tau = full$tau)
  list(scale = scale, relative_confidence = relative_confidence, mode = mode,
       CV = cv$mean[index], SE = cv$se[index], coef = full$coef[, index],
       loss = loss[, index], index = index, selected = coordinates[index, ],
       grid = grid, cv = cv, weights = full$weights, factors = full$factors,
       fold_weights = fold_weights, fold_factors = fold_factors)
}

cv_adaptive <- function(x, y, foldid) {
  full <- baseline_path(x, y, "adalasso_uni")
  loss <- matrix(NA_real_, max(foldid), length(full$lambda))
  for (k in seq_len(max(foldid))) {
    tr <- foldid != k
    f <- baseline_path(x[tr, ], y[tr], "adalasso_uni", full$lambda)
    loss[k, ] <- colMeans((y[!tr] - cbind(1, x[!tr, ]) %*% f$coef)^2)
  }
  cv <- cvstats(loss); i <- which.min(cv$mean)
  list(CV = cv$mean[i], SE = cv$se[i], coef = full$coef[, i],
       loss = loss[, i], lambda = full$lambda[i], cv = cv,
       grid = full$lambda, index = i)
}

# No true coefficient vector, support labels, or population risks enter here.
fit_sign_policy <- function(x, y, foldid, signs, config) {
  cases <- expand.grid(scale = config$scales,
                       relative_confidence = config$relative_confidence,
                       mode = c("current", "proposed"), stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(cases)), function(i) {
    q <- cases[i, ]
    cv_configuration(x, y, foldid, signs, q$scale, q$relative_confidence, q$mode, config)
  })
  cases$CV <- vapply(fits, `[[`, 0.0, "CV")
  selections <- list()
  for (mode in c("current", "proposed")) {
    subsets <- list(default = cases$scale == 1 & cases$relative_confidence == 1,
                    tune_confidence = cases$scale == 1,
                    tune_beta = cases$relative_confidence == 1,
                    tune_both = rep(TRUE, nrow(cases)))
    for (label in names(subsets)) {
      ids <- which(cases$mode == mode & subsets[[label]])
      selections[[paste(mode, label, sep = "_")]] <- ids[which.min(cases$CV[ids])]
    }
  }
  list(configurations = cases, fits = fits, selections = selections,
       adaptive = cv_adaptive(x, y, foldid))
}

scale_files <- function() c("DESCRIPTION", "R/suni2D.r", "R/suniZTpath.r", "src/betaFIT.f90",
  "src/suniZTNET.f90", file.path(ROOT, c("suniZTpath.r", "suniZTpath_scaled.r",
  "compare_pf3.R", "tune_sign_scales.R", "audit_scale_boundaries.R")),
  getLoadedDLLs()[["sulnet"]][["path"]])

freeze_scales <- function() {
  config <- scale_config()
  config$files <- tools::md5sum(scale_files())
  config$timestamp <- format(Sys.time(), tz = "UTC")
  target <- file.path(SCALE_OUT, "frozen_design.rds")
  if (file.exists(target)) {
    saved <- readRDS(target)
    stopifnot(identical(saved$files, config$files))
  } else saveRDS(config, target)
  write.csv(data.frame(file = names(config$files), md5 = as.character(config$files)),
            file.path(SCALE_OUT, "source_hashes.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SCALE_OUT, "sessionInfo.txt"))
}

run_scale_rep <- function(seed, stage, config) {
  target <- file.path(SCALE_OUT, stage, paste0("rep_", seed, ".rds"))
  if (file.exists(target)) return(invisible(NULL))
  d <- draw_data(seed, -.3, config$n, config$p, .25)
  start <- proc.time()[3L]; warnings <- character()
  policy <- withCallingHandlers(
    fit_sign_policy(d$x, d$y, d$foldid, config$signs, config),
    warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
  # Truth is deliberately absent from the saved fit/selection objects.
  result <- list(seed = seed, fold_seed = d$fold_seed, foldid = d$foldid,
                 config = config, policy = policy, warnings = warnings,
                 seconds = proc.time()[3L] - start)
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, target)
  chosen <- policy$fits[unlist(policy$selections[c("current_tune_both", "proposed_tune_both")])]
  cat(stage, seed, "seconds", round(result$seconds, 1), "CV",
      paste(vapply(chosen, `[[`, 0.0, "CV"), collapse = "/"), "scale",
      paste(vapply(chosen, `[[`, 0.0, "scale"), collapse = "/"), "confidence",
      paste(vapply(chosen, `[[`, 0.0, "relative_confidence"), collapse = "/"), "\n")
  flush.console()
}

scale_main <- function() {
  args <- commandArgs(TRUE); mode <- if (length(args)) args[1L] else "pilot"
  if (mode == "freeze") return(freeze_scales())
  config <- if (mode == "confirm") readRDS(file.path(SCALE_OUT, "frozen_design.rds")) else scale_config(mode == "refine")
  if (mode == "confirm") stopifnot(identical(tools::md5sum(names(config$files)), config$files))
  lo <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
  hi <- if (length(args) >= 3L) as.integer(args[3L]) else if (mode == "pilot") 50L else if (mode == "refine") 3L else 200L
  seeds <- if (mode == "confirm") config$confirmation_seeds else config$pilot_seeds
  stage <- if (mode == "confirm") "confirmation" else if (mode == "refine") "refinement" else "pilot"
  for (i in lo:hi) run_scale_rep(seeds[i], stage, config)
}
if (sys.nframe() == 0L) scale_main()
