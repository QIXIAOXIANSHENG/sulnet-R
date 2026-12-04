## Formal run, Study 2: the package-default data priors and the theory signs
## with lasso magnitudes (FORMAL_THEORY_VARIANTS of prior_lib.R) on all 132
## designs (realistic and strong noise) x replicates 1-100, with the data,
## folds and grids of task_semisynth.R, so they pair with the baseline panel
## (sign_baseline_panel/results/semisynth22_rows.csv.gz).
source(file.path(HERE, "task_semisynth.R"))
REAL_IDS <- names(DESIGNS)
REPS <- eval(parse(text = Sys.getenv("PRIOR_REPS", "1:100")))
SEMI_VARIANTS <- FORMAL_THEORY_VARIANTS
