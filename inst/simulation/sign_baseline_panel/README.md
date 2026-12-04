# Baseline panel for the sign-prior report

The [sign-prior report](../paper_notes/linear_sign_rashomon.md) compares suni2D with four baselines: the lasso, adalasso_uni, adalasso_lasso and uniLasso. Each method is shown at its CV minimum and at its 1-SE choice. The original study runs did not save all of these fits. The lasso and adalasso_lasso were missing from Study 1, adalasso_lasso from Study 3, and the 1-SE fits of at least two of the four baselines from every study ([coverage note](../paper_notes/sign_prior_comparison_coverage.md)).

This panel refits the four baselines on exactly the data and the ten CV folds of every archived replicate or split. Each baseline is returned at both rules, together with its CV loss. Every selection is then scored, including the archived suni2D selections, and tested against each baseline's CV cutoff (minimum CV loss plus its SE).

## Studies

| Panel study | Report section | Original study, and its archive under `~/sulnet/` on Argon | Tasks | suni2D selections in the panel rows |
|---|---|---|---:|---|
| `rashomon` | Study 1 and the pilot in Appendix A | [linear_sign_rashomon](../linear_sign_rashomon/): `sign_rashomon/results/reps`, `sign_rashomon/semisynth/results/pilot` | 4,320: 20 settings × replicates 101–300, and 16 pilot designs × replicates 101–120 | Read from the archive: the plain and true-sign grids |
| `robust` | Study 3 | [sign_prior_robustness](../sign_prior_robustness/): `sign_robustness/results/reps` | 800: m1_snr1, m6, boston and cps × replicates 1–200 | Read from the archive: every prior fit. Their full-data grids are refitted to get the coefficient SSE. |
| `semisynth22` | Study 2 | [sign_prior_data/simulation](../../sign_prior_data/simulation/): `sign_data/results/sim_reps` | 13,200: 132 designs × replicates 1–100 | All six suni2D fits, refitted the way the original run built them |
| `observed` | Study 4 | [sign_prior_data](../../sign_prior_data/): `sign_data/prepared_sign`, `sign_data/results/raw.csv` | 2,200: 22 datasets × 100 splits | None. The report takes the suni2D results from `raw.csv`. |

The 20 Study 1 settings are the 17 of the report plus three grid variants on the same data: `mixS_snr5_rect`, `mixD_snr10_lf6` and `mixD_snr20_lf6`.

## Baseline settings

[panel_lib.R](panel_lib.R) has the details. In brief:

| Method | Gaussian | Binary |
|---|---|---|
| lasso | `cv.glmnet`, `lambda.min.ratio = 1e-4` | `cv.glmnet` with its default path (deviance) |
| adalasso_uni | Weights $1/\lvert b_j\rvert$ from the univariate slopes. 200 $\lambda$ values down to $10^{-6}\lambda_{\max}$, `standardize = FALSE`. The weights are recomputed in every training fold. | Same, with univariate logistic slopes and the deviance as CV loss |
| adalasso_lasso | Weights $1/\lvert\hat\gamma_j\rvert$ from `cv.glmnet` at `lambda.min`. The lasso's inner CV is rerun in every training fold. Same path as adalasso_uni. | Same |
| uniLasso | `cv.uniLasso(loo = FALSE)`, `lambda.min.ratio = 1e-4`. Its first stage is not refitted in the folds, so its CV loss is optimistic. | `cv.uniLasso(loo = FALSE)` with glmnet's default path |

- Every Gaussian fit runs with `glmnet.control(fdev = 0, devmax = 1)`, so no path stops early.
- The `rashomon` study also refits `uniLasso_loo` (`loo = TRUE`) at its CV minimum, as the original study did. Its CV loss is not stored.
- The baselines use the fold-level SE: the SD of the ten fold means, weighted by fold size, divided by $\sqrt{10}$. `cv.suni2D` uses the SE of the per-observation losses. [se_compare.R](se_compare.R) compares the two.

## Running it

The panel ran on Argon with R 4.2.2, glmnet 5.2, uniLasso 2.11 and sulnet 0.4.2 at commit `3afdd73`. That is the private library `/old_Users/zchen190/sulnet/sign_rashomon/Rlib`, which the original studies also used. Every job logs these versions to its stderr file.

1. Copy the R files of this folder and `argon/` to `/old_Users/zchen190/sulnet/sign_panel`. The archives of the original studies must sit next to it, under `~/sulnet/` (override with `SULNET_ROOT`). Create the wrapper `r.sh` there:

   ```sh
   #!/bin/bash -l
   module load stack/2022.2 >/dev/null 2>&1
   module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
   export R_LIBS=/old_Users/zchen190/sulnet/sign_rashomon/Rlib
   export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
   Rscript "$@"
   ```

2. Submit the four studies. Run `export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8` first.

   ```sh
   qsub -N pan_rash argon/runjob_panel.txt rashomon
   qsub -N pan_rob  argon/runjob_panel.txt robust
   qsub -N pan_ss   -q all.q -ckpt user -r y argon/runjob_panel.txt semisynth22
   qsub -N pan_obs  argon/runjob_panel.txt observed
   ```

   Each task (one replicate or split) is claimed through a lock directory and written atomically to `results/<study>/<task>.rds`. Any number of jobs can share a study. An evicted job loses only its running tasks, and resubmitting picks up the rest. [run_panel.R](run_panel.R) also takes a task filter and a task limit for test runs.

3. Collect the task files and write the summaries and checks:

   ```sh
   ./r.sh summarize_panel.R rashomon 8    # likewise robust, semisynth22, observed
   ./r.sh se_compare.R                    # after rashomon
   ```

   From `~/sulnet/sign_data`, run [cigar_suni_pimin.R](cigar_suni_pimin.R) through the same library. It writes the Cigar neighboring-price coefficients.

4. Copy `results/*.csv*` and `results/observed_coef.rds` into [results/](results/). The task files themselves stay on Argon.

5. From the package root on any machine, regenerate every table of the report (about 20 seconds):

   ```sh
   Rscript inst/simulation/sign_baseline_panel/report_tables.R
   ```

   This writes [results/report_tables.md](results/report_tables.md). The figures come from the `plot_*.R` scripts in [paper_notes](../paper_notes/).

## Result files

### Columns shared by all row files

| Column | Meaning |
|---|---|
| `cvm` | CV loss of the selected model, on the scale on which it was fitted |
| `in_lasso`, `in_adalasso_uni`, `in_adalasso_lasso`, `in_uniLasso` | 1 if `cvm` is at most that baseline's CV minimum plus its SE, in the same replicate |
| `in_best` | The same test against the cutoff of whichever of lasso, adalasso_uni and adalasso_lasso had the lowest CV minimum. This is the report's best band. |
| `in_best_all` | As `in_best`, with uniLasso also allowed as the reference |
| `df` | Number of nonzero slopes |

### Row files of the four studies

| File | One row per | Study-specific columns |
|---|---|---|
| `rashomon_rows.csv.gz` (108,000 rows) | task × method × rule | `kind` (main or pilot). `method`: the four baselines, `uniLasso_loo`, `suni2D_plain` (no prior) and `suni2D_prior` (true signs). `rule`: `min` and `1se` for the baselines. For suni2D, `cvmin` and `cv1se` are `cv.suni2D`'s own selections, which the report uses; `anch1`, `ada0`, `ada1`, `uniInf`, `orc_rev` and `orc_tw` belong to the superseded report. `rpe`: population RPE. `sse`. `pos_ok` / `pos_0` / `pos_rev` and `neg_*`: positive and negative true effects kept with the right sign, omitted or reversed. `conf_*`: the same for the conflict effects. `null_pos` / `null_neg`: nulls estimated positive or negative. `in_matched`: within the original study's matched cutoff. |
| `robust_rows.csv.gz` (93,416 rows) | task × fit × rule | `fit`: the four baselines, `none`, and `<prior>:<interface>`. The interface is `sign` (marginal weights), `max` (max weights) or `max_sp` (max weights with `sign.penalty = "prior"`, skipped when every predictor is labeled). The priors are `true`, `half`, `flip25`, `flip50`, `flipall`, `true_noise`, `noise`, `random`, `flipall_noise` and `mix`, as defined in [robust_lib.R](../sign_prior_robustness/robust_lib.R). `rule`: `min` and `1se`; `agree` and `truth` belong to the superseded report. `true` / `zero` / `wrong`: signals correct, omitted or reversed. `fp`. `viol`: nonzero estimates against a supplied sign. `bad_true` / `bad_follow`: deliberately mislabeled signals that keep their true sign or follow the wrong label. `n_elig`. `best_ref`: the baseline that defines the best band in that replicate. |
| `semisynth22_rows.csv.gz` (264,000 rows) | task × method × rule | `method`: the four baselines; `suni2D_zeta_tau` (no prior); `suni2D_sign` and `suni2D_sign_max` (theory signs, marginal and max weights); `suni2D_sign_sp` (max weights, `sign.penalty = "prior"`); `suni2D_true` and `suni2D_true_max` (true signs, oracles). `own_min` and `own_se`: the method's own CV minimum and SE. `err`: excess test MSE over $\sigma^2$ on the held-out half for Gaussian outcomes, and excess deviance for binary ones. `err2`: excess misclassification for binary outcomes. `sse`, and `sse_std` (standardized). `correct` / `zero_sig` / `wrong` and `fp`. `wrong_w`: the $\lvert\gamma_j\rvert\operatorname{sd}(X_j)$-weighted share of reversed signals. `viol`. `mis_true` / `mis_follow`: signals whose theory label the truth contradicts, kept with the true sign or following the label. `seconds`. `error`: the failure message, NA when the fit succeeded. |
| `observed_rows.csv.gz` (17,600 rows) | split × baseline × rule | `mse`: Gaussian test MSE in the original units. `misclass`: binary misclassification, where a zero linear predictor counts one half. `deviance`: binary mean test deviance. `support`. `signed_nonzero`: signed predictors with a nonzero estimate. `violations`. `error`. |

### Other files

| File | Contents |
|---|---|
| `<study>_cuts.csv.gz` | Each baseline's CV minimum (`min`) and its SE (`se`), per task. The cutoff is `min + se`. |
| `rashomon_checks.csv`, `robust_checks.csv`, `semisynth22_vs_original.csv` | Reproduction checks (below). `summarize_panel.R` prints the `observed` check. |
| `rashomon_matched.csv` | The original study's matched cutoff (`cut`) and whether its τ = 0 endpoint was the reference (`ref_is_ada`). Used only by the superseded report. |
| `rashomon_se_compare.csv.gz` | From `se_compare.R`, for the 3,971 main-study replicates whose τ = 0 endpoint was the reference. It has suni2D's per-observation SE (`suni_se`) and adalasso_uni's fold-level SE (`ada_se`) at their minima, and `ratio = suni_se / ada_se`. |
| `cigar_suni_pimin.csv` | The `log_real_pimin` coefficient of the three suni2D fits of Study 4 on Cigar, per split and rule |
| `observed_coef.rds` | For each of the 2,200 dataset-splits: the kept columns (constant training columns are dropped) and each baseline's slopes at both rules. The slopes are on the original predictor scale; for Gaussian outcomes the response was standardized by the training mean and SD. |
| `report_tables.md` | Every table of the report, written by `report_tables.R` |

## Reproduction checks

The panel's CV-minimum baseline fits reproduce the fits saved by the original studies:

| Study | What is compared | Pairs | Largest absolute difference |
|---|---|---:|---:|
| `rashomon` | adalasso_uni and uniLasso coefficients; RPE of the plain grid's CV-minimum selection and of the true-sign grid's 1-SE selection | 4,320 replicates | $2.9\times10^{-14}$ |
| `robust` | RPE and CV loss of the refitted grid cells and baselines | 800 replicates | $1.6\times10^{-15}$ (RPE), $1.8\times10^{-15}$ (CV loss) |
| `semisynth22` | Test scores of every fit the original run saved | 234,600 | $1.2\times10^{-5}$. One score differs by more than $10^{-8}$; all sign counts are identical. |
| `observed` | Test loss of the four baselines' CV minima | 8,773 | $10^{-11}$; supports and violation counts identical |
| `observed` | adalasso_uni's 1-SE test MSE, the only baseline 1-SE fit the original benchmark saved (Gaussian datasets) | 1,700 | $1.0\times10^{-13}$ |

**Failed fits.** adalasso_uni failed on 27 of the 100 HMDA splits in `observed`. In `semisynth22` it failed on 4–58 replicates of each HMDA design, and adalasso_lasso on 2 replicates of one. Their rows carry the message in `error`, and the report leaves those replicates out of every comparison that involves the failed method.
