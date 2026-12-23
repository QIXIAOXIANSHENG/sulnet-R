## Study 5 (the Rashomon region): task definitions for
## common/linear/run_linear.R. See README.md in this folder.
##
## Designs
##   mixD_snr5   the designed mixD example (n = 500, p = 60, s = 38, SNR 5),
##               replicates 101-300 (the archived formal replicates; data seed
##               63e6 + rep), to complete the comparison with the full panel
##   p16_Computers_dense_norm1_n250_snr1, p12_equity_premium_macro_prior_unif1_n100_snr5
##               the two selected real-correlation designs of the pilot
##               (pilot_designs.rds), confirmed on fresh replicates 1001-1200
##               (screen replicates 1-20 and pilot replicates 101-120 avoided;
##               data seed = the design's seed + rep)
## Per replicate
##   main     run_rep() of linear_sign_rashomon unchanged: adalasso_uni,
##            uniLasso (with and without LOO), the plain suni2D fit and the
##            true-direction prior fit (prior s_j |cor_j|, median anchor,
##            per-fold) on the negative-threshold grid (100 zeta down to 1e-4
##            zeta_max, 20 tau positions), analyze_suni(): the empirical
##            region (smaller CV minimum of the plain grid's tau = 0 and
##            tau = Inf columns + 1 SE), the anchored, package and oracle
##            rules, the sign-fate quantities and the endpoint checks
##   long     the same plain and prior fits on the zeta grid extended with
##            the same log spacing down to 1e-6 zeta_max (about 150 values;
##            followup_lib.R), with their own region and rules
##   core     the common panel (CORE_METHODS, rectangular-grid suni2D with
##            the data-derived guides, CV min and 1-SE) scored by population
##            RPE and sign counts

## The original code, loaded in order into this study's environment (this file
## is itself sys.source()d into it, so environment() here is that environment)
STUDY5_DIR_ORIG <- file.path(STUDY_DIR, "rashomon_orig")
for (f in c("sign_rashomon_lib.R", "sign_rashomon_settings.R", "semisynth_lib.R",
  "followup_lib.R")) {
  sys.source(file.path(STUDY5_DIR_ORIG, f), envir = environment())
}
rm(f)

PILOT_DESIGNS <- readRDS(file.path(DESIGN_DATA_DIR, "rashomon_pilot_designs.rds"))
STUDY5_DESIGNS <- c("mixD_snr5", "p16_Computers_dense_norm1_n250_snr1",
  "p12_equity_premium_macro_prior_unif1_n100_snr5")

design_of <- function(name) {
  if (name %in% names(designs)) designs[[name]] else PILOT_DESIGNS[[name]]
}

study_settings <- function() {
  data.frame(setting = STUDY5_DESIGNS,
    kind = c("designed", "pilot", "pilot"),
    n = c(500L, 250L, 100L), p = c(60L, 9L, 12L),
    cost = c(300, 60, 40), stringsAsFactors = FALSE)
}

study_reps <- function(row) if (row$kind == "designed") FORMAL_REPS else 1001:1200

thin_grid <- function(g) {
  if (is.null(g)) return(NULL)
  lite_grid(list(grid = g))
}

run_task <- function(row, rep) {
  des <- design_of(row$setting)
  seed_base <- des$seed
  long_warnings <- character()
  quiet <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      long_warnings <<- c(long_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }
  tm <- c()
  ## ---- the original analysis (negative-threshold grid, lambda.factor 1e-4)
  t0 <- proc.time()[[3]]
  main <- run_rep(des, rep, seed_base, tau.grid = "negative_threshold", prior = TRUE,
    keep_grid = TRUE)
  main$grid <- thin_grid(main$grid)
  main$prior$grid <- thin_grid(main$prior$grid)
  tm["main"] <- proc.time()[[3]] - t0

  ## ---- extended zeta grid (followup Q1), plain and true-direction prior
  t0 <- proc.time()[[3]]
  d <- design_data(des, rep, seed_base)
  d$uni_slope <- first_uni(d$x, d$y)
  lf0 <- if (is.null(des$lambda.factor)) SULNET_LMR else des$lambda.factor
  common <- list(method = "zeta_tau", standardize = FALSE, lambda.factor = lf0,
    tau.grid = "negative_threshold", ntau = 20L)
  ctrl <- glmnet::glmnet.control()
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  on.exit(glmnet::glmnet.control(fdev = ctrl$fdev, devmax = ctrl$devmax), add = TRUE)
  ada <- ada_uni_cv(d$x, d$y, d$foldid)
  uni <- unilasso_cv(d$x, d$y, d$foldid, loo = FALSE)
  fit0 <- quiet(do.call(sulnet::suni2D, c(list(x = d$x, y = d$y), common)))
  zlong <- extend_zeta(fit0$zeta, LF_LONG)
  cvL <- quiet(do.call(sulnet::cv.suni2D, c(list(x = d$x, y = d$y, foldid = d$foldid,
    zeta = zlong), common)))
  anL <- analyze_suni(cvL, d)
  s_true <- sign(d$beta)
  pri_mag <- function(xx, yy) {
    r <- drop(cor(xx, yy))
    ifelse(s_true != 0, s_true, sign(r)) * abs(r)
  }
  cvpL <- quiet(cv_suni_prior2(d$x, d$y, d$foldid, pri_mag, "median",
    "negative_threshold", 20L, lf0, extend_to = LF_LONG))
  anpL <- analyze_suni(cvpL, d, base_ref = list(cvm = anL$Rset[["ref_cvm"]],
    se = anL$Rset[["ref_se"]], ref_is_ada = anL$Rset[["ref_is_ada"]]))
  long <- list(
    nz_main = length(fit0$zeta), nzeta = length(zlong), warnings = unique(long_warnings),
    plain = list(rules = anL$rules, Rset = anL$Rset, W = anL$W,
      rule_coef = anL$rule_coef, grid = lite_grid(anL),
      check_ada = endpoint_check(anL$coef_ada0, anL$tau0_path, ada, d),
      check_uni = endpoint_check(anL$coef_uniInf, anL$inf_path, uni, d)),
    prior = list(rules = anpL$rules, Rset = anpL$Rset, W = anpL$W,
      rule_coef = anpL$rule_coef,
      check_ada = endpoint_check(anpL$coef_ada0, anpL$tau0_path, ada, d))
  )
  tm["long"] <- proc.time()[[3]] - t0

  ## ---- the common panel
  t0 <- proc.time()[[3]]
  blk <- d$blk
  truth <- list(beta = d$beta, a0 = 0, sigma = d$sigma,
    quad = function(D) quad_form(D, blk), test = NULL, conflict = d$conflict,
    marginal = d$marginal, kind = "population")
  panel <- fit_panel(d$x, d$y, d$foldid)
  core <- panel_result(panel, truth)
  tm["core"] <- proc.time()[[3]] - t0
  list(main = main, long = long, core = core, truth = truth_summary(truth),
    seed_base = seed_base, seconds = tm)
}
