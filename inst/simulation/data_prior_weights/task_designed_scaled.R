## Scaled-fallback run, Study 1: suni2D_lasso_scaled and suni2D_relaxed_scaled
## (SCALED_VARIANTS of prior_lib.R) on the replicates, data, folds and grid of
## the formal run (task_designed_formal.R), so they pair with its rows
## (results/designed_formal_rows.csv.gz) and the baseline panel.
source(file.path(HERE, "task_designed_formal.R"))
DESIGNED_VARIANTS <- SCALED_VARIANTS
