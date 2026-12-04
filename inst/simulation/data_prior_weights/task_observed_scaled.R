## Scaled-fallback run, Study 4: suni2D_lasso_scaled and suni2D_relaxed_scaled
## (SCALED_VARIANTS of prior_lib.R) on the 100 splits of the 22 datasets of
## the formal run (task_observed_formal.R), so they pair with its rows
## (results/observed_formal_rows.csv.gz) and the baseline panel.
source(file.path(HERE, "task_observed_formal.R"))
SEMI_VARIANTS <- SCALED_VARIANTS
