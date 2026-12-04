## Scaled-fallback run, Study 2: suni2D_lasso_scaled and suni2D_relaxed_scaled
## (SCALED_VARIANTS of prior_lib.R) on the 132 designs x replicates 1-100 of
## the formal run (task_semisynth_formal.R), so they pair with its rows
## (results/semisynth_formal_rows.csv.gz) and the baseline panel.
source(file.path(HERE, "task_semisynth_formal.R"))
SEMI_VARIANTS <- SCALED_VARIANTS
