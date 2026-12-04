## Formal run, Study 4: the package-default data priors and the theory signs
## with lasso magnitudes (FORMAL_THEORY_VARIANTS of prior_lib.R) on all 100
## splits of the 22 datasets, prepared as in task_observed.R, so they pair
## with the baseline panel (sign_baseline_panel/results/observed_rows.csv.gz)
## and the archived suni2D fits (inst/sign_prior_data/results/raw.csv).
source(file.path(HERE, "task_observed.R"))
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "1:100")))
SEMI_VARIANTS <- FORMAL_THEORY_VARIANTS
