# Shared code of the linear simulations

The [numerical follow-up](../../NUMERICAL_CHECKS.md) gives the reproduction order for `refine_linear.R`, `m4_deep.R`, the accuracy checks and the two PDF generation scripts. The summary reader uses `results/refined/` when a replacement matches the MD5 of its original file under `results/reps/`.

| File | Purpose |
|---|---|
| `run_linear.R` | Runner. It builds the task list from each study's `linear/tasks.R`, claims replicates through lock directories, runs them in parallel and saves one `.rds` per replicate. The header lists the arguments. |
| `paper_lib.R` | Core method panel (`fit_panel`), suni2D selection rules (`sel_suni`), the fold-refitted prior helper (`cv_suni_foldprior`), metrics (`eval_coef`) and version records. |
| `designs.R` | Data generators: the matched designs (Studies 2–4), B1, B2, linear_tuned Models 1–10 and the real-row semi-synthetic designs (CPS1985, BostonHousing2). |
| `summarize_linear.R` | Summarizer driver. It sources each study's `linear/summarize.R`. |
| `summary_lib.R` | Summary helpers: selection rows, Monte Carlo means and SEs, paired differences, τ categories, failures, Markdown tables. |
| `install_local.R` | Installs sulnet 0.5.2, glmnet ≥ 5.2 and uniLasso into a private library. |
| `archive_copy.R` | Copied the archived results into the studies' `archived/` folders and wrote `../../MANIFEST.csv`. It was run once, locally. |
| `data/` | Design data; see below. These `.rds` files are covered by the repository's `inst/simulation/**/*.rds` ignore rule, so keep them in place. |

## Design data (`data/`)

The md5 sums were checked against the sources.

| File | Source | Used for |
|---|---|---|
| `linear_tuned_m1.rds` … `linear_tuned_m5.rds` | Data cache of the archived linear_tuned run: fixed designs, 200 replicates of y and folds, and test rows. It was made on Windows; `MASS::mvrnorm` can differ between platforms, so the cache rather than a regeneration is used. | Study 1, M1–M5 (M5 = B3) |
| `real_designs.rds` | `sign_prior_robustness/results/real_designs.rds`. BostonHousing2 (506 × 12, sparse truth with 8 signals, σ = 0.194, domain signs) and CPS1985 (534 × 15, 9 signals, SNR about 0.52). | Studies 3 and 4 |
| `rashomon_pilot_designs.rds` | `linear_sign_rashomon/semisynth/results/pilot_designs.rds`: the 16 pilot designs with correlation matrices and coefficient draws. | Study 5 |

## Seeds

Every random draw of a replicate comes from a fixed seed. No fit draws random numbers. As a safeguard, `run_linear.R` also seeds the generator from (study, setting, replicate) before each replicate.

| Design | Seeds |
|---|---|
| Matched (Studies 2–4) | x: 11e6 + b (clean), 12e6 + b (correlated); noise: 13e6 + b; folds: 14e6 + 1000 b + n |
| B1, B2 | 21e6 + b, 22e6 + b (x, coefficients, noise, then folds) |
| linear_tuned M6–M10 | `set.seed(b)`, as archived |
| CPS1985, BostonHousing2 | 92e6 + b, 91e6 + b (training half, noise, folds) |
| Study 3 priors | 31e6 + b (matched); 92e6 + 5e5 + b (CPS, as archived) |
| Study 4A orderings | 41e6 + b; Boston 91e6 + 7e5 + b |
| Study 4B favored sets | 42e6 + b |
| Study 5 | the design's own seed + replicate (`run_rep` of the original study) |
