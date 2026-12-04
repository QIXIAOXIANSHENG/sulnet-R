## Formal run, Study 1: the package-default data priors (FORMAL_VARIANTS of
## prior_lib.R) on all 200 replicates (101-300) of the 17 designed settings,
## with the data, folds and grid of task_designed.R, so they pair with the
## baseline panel (sign_baseline_panel/results/rashomon_rows.csv.gz).
source(file.path(HERE, "task_designed.R"))
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "101:300")))
DESIGNED_VARIANTS <- FORMAL_VARIANTS
