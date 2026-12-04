## Scaled-fallback run, Study 3 (inst/simulation/sign_prior_robustness),
## replicates 1-200:
##   m1_snr1, m6, boston, cps   SCALED_VARIANTS only; they pair with the formal
##                              run (results/robust_formal_rows.csv.gz)
##   m1 (SNR 51), m6_snr10      the two designs of the robustness study the
##                              formal run left out: uni, suni2D_lasso,
##                              suni2D_relaxed and SCALED_VARIANTS
## Data, folds and grid as in task_robust_formal.R.
source(file.path(HERE, "task_robust_formal.R"))
NEW_SETTINGS <- c("m1", "m6_snr10")
ROB_SETTINGS <- c("m1_snr1", "m6", "boston", "cps", NEW_SETTINGS)

study_tasks <- function() {
  tk <- expand.grid(rep = REPS, id = ROB_SETTINGS, stringsAsFactors = FALSE)
  tk$name <- sprintf("%s_r%03d", tk$id, tk$rep)
  tk$cost <- c(m1_snr1 = 2e4, m1 = 4e4, m6 = 1e5, m6_snr10 = 2e5, boston = 3e3, cps = 4e3)[tk$id]
  tk
}

study_run_formal <- study_run
study_run <- function(tk) {
  ROBUST_VARIANTS <<- if (tk$id %in% NEW_SETTINGS) {
    c("uni", "suni2D_lasso", "suni2D_relaxed", SCALED_VARIANTS)
  } else SCALED_VARIANTS
  study_run_formal(tk)
}
