# Implementation of the linear simulations

**Current results.** The [numerical follow-up](NUMERICAL_CHECKS.md) supersedes the original endpoint, accuracy and sign-transition summaries below. See the [complete tables](output/pdf/SUNI_tables.pdf), [figures](output/pdf/SUNI_figures.pdf) and [page index](output/table_index.csv).

This folder implements the five Gaussian studies planned in [README.md](README.md). The README is the plan and is left unchanged. This file records how the plan was carried out and where the code, data and results are.

All new results come from **sulnet 0.5.2** (commit `4a46968`) with glmnet 5.2, uniLasso 2.11 and R 4.2.2. They were run on Argon from a private library. Archived results from earlier studies are copied, with their provenance, into each study's `linear/archived/` folder and listed in [MANIFEST.csv](MANIFEST.csv).

## Layout

| Path | Contents |
|---|---|
| `common/linear/` | Shared code and design data: generators, method panel, metrics, runner, summarizer. See its [README](common/linear/README.md). |
| `common/binomial/` | Reserved for the binomial versions. |
| `study1_benchmarks/` | Benchmarks B1–B7 and the original linear_tuned Models 1–10. |
| `study2_sensitivity/` | 102 one-at-a-time sweeps over SNR, n, p and s. |
| `study3_incorrect_priors/` | Incorrect and irrelevant direction priors on B4, B6, B6c and CPS1985. |
| `study4_informative_priors/` | 4A direction coverage; 4B the Theorem 4 two-level relevance prior. |
| `study5_rashomon/` | The mixD design and the two real-correlation pilot designs. |
| `argon/` | Install script and job scripts used on Argon. |

Each study folder has the same layout:

- `linear/tasks.R` defines the study: settings, replicate numbers and the fit of one replicate.
- `linear/summarize.R` writes its summaries.
- `linear/README.md` documents the study.
- `linear/archived/` holds copies of earlier results.
- `linear/results/` holds the replicate files (`reps/<setting>/<setting>_rNNNN.rds`) and the summaries.
- `binomial/` is reserved for the binomial runs.

## Running

**Requirements.** sulnet 0.5.2, glmnet ≥ 5.2, uniLasso 2.11 and Matrix. [`common/linear/install_local.R`](common/linear/install_local.R) installs them into a private library. On Argon, [`argon/install_sulnet.sh`](argon/install_sulnet.sh) did the same.

**Run replicates.** From this folder:

```sh
Rscript common/linear/run_linear.R studies=1,2,3,4,5 ncores=8
Rscript common/linear/run_linear.R studies=4 settings='^T_B6_clean_conflict$' reps=1:5 ncores=4
Rscript common/linear/run_linear.R studies=2 reps=201:500        # extend Study 2 to 500 replicates
```

- Every replicate is one file. Finished files are skipped, so a run resumes where it stopped.
- `results=<dir>` writes elsewhere, for example for a test run.
- `dry=TRUE` lists what is left.
- Every random draw comes from a seed fixed by the study, setting and replicate. Results do not depend on the machine, the number of workers or the task order.

**Summarize.**

```sh
Rscript common/linear/summarize_linear.R studies=1,2,3,4,5
```

This writes the tables, CSV summaries and figures into each study's `linear/results/`. It takes about 3 minutes locally.

**Argon.** Upload this folder to `~/sulnet/paper_sims/simulations_needed_for_paper`, install the package with `argon/install_sulnet.sh`, then run `bash simulations_needed_for_paper/argon/submit_linear.sh`. That script submits 5 UI jobs and N all.q jobs of 64 slots each.

All jobs share one task list. Each replicate is claimed through a lock directory, so jobs never repeat work. An evicted all.q job is rescheduled and releases its own earlier claims when it restarts.

### Local reproducibility

The runs were checked across platforms. The same replicates were run on Argon (Linux, R 4.2.2) and on Windows (R 4.5.0) with the same package versions.

- **Identical results.** CPS, CPS on the negative-threshold grid, Boston, the Rashomon designs and M5 agree within 6e-9, most to about 1e-14.
- **Near-ties in CV.** Two kinds of tie can flip between platforms:
  - In M5, asymLASSO picked a different (λ, t) pair that gives the same fit.
  - In B2 and the Study 2 baseline, the CV curve of one suni2D selection is flat in τ. The selected τ differed, but coefficients differed by less than 1e-4 and RPE by less than 1e-4.
- **Package versions matter.** With other versions of glmnet or sulnet the results change slightly. The archived sulnet 0.4.0 runs, for example, differ from 0.5.2 in the univariate suni2D fits.

## Common protocol

**Methods.** All studies use the same core panel; details are in [`common/linear/paper_lib.R`](common/linear/paper_lib.R).

| Method | Implementation |
|---|---|
| `lasso` | cv.glmnet with `lambda.min.ratio` 1e-4 |
| `adalasso_uni`, `adalasso_lasso` | Honest CV: the first stage is refitted in each training fold. 200 λ values down to 1e-6 λ_max. Fold-weighted MSE. |
| `uniLasso_loo`, `uniLasso` | `uniLasso::cv.uniLasso` with `loo = TRUE` and `loo = FALSE`, `lambda.min.ratio` 1e-4 |
| `asymLASSO` | Asymmetric lasso (Kawaguchi et al. 2021): lasso on [X, −X] with lower limits 0 and penalty factors (t, 1 − t), t = 0.05, …, 0.95 chosen by CV |
| `suni_uni`, `suni_lasso`, `suni_enet`, `suni_ridge`, `suni_relaxed` | `cv.suni2D(method = "zeta_tau", standardize = FALSE)` with `beta = NULL`, `"lasso"`, `"enet"`, `"ridge"` or `"relaxed"`. Every other argument is the 0.5.2 default: 100 ζ × 20 τ rectangular grid, `lambda.factor` 1e-4, prior anchor `"max"` (lasso, enet, ridge) or `"none"` (relaxed). |

All fits run with `glmnet.control(fdev = 0, devmax = 1)`, as in the earlier linear studies; the default would stop high-SNR paths early. No fit draws random numbers.

**Folds.** Every method in a replicate uses the same ten CV folds. Response-derived guides and weights are refitted in every training fold. For suni2D, each fold refits the full-data ζ and τ values.

**Selection rules.** Each fit is reported under several rules:

- `min` and `1se` for every method.
- For suni2D also:
  - `tau0`: the CV minimum within the τ = 0 column, i.e. the adaptive lasso with the same guide and ζ grid. This is the matching τ = 0 control.
  - `tau0_1se`: the 1-SE rule within the τ = 0 column.
  - `tauInf`: the CV minimum within the τ = ∞ column, the sign-constrained fit.

**SE conventions.** The 1-SE rules do not all use the same SE:

- glmnet-type methods use the fold-level SE of cv.glmnet.
- The adaptive lassos use a fold-level SE.
- suni2D uses the package's per-observation SE and its sign-guided 1-SE rule (`get1seZT`).

So the 1-SE rules of different families are not tuned to a shared tolerance. Study 5 keeps the original study's shared reference: the smaller CV minimum of the plain grid's τ = 0 and τ = ∞ columns, plus one SE at that reference.

**Monte Carlo uncertainty.** The summaries report the standard deviation over replicates divided by √n. Paired differences use the common successful replicates and report their n. This is separate from the within-replicate CV standard error.

**Metrics.** Definitions are in `eval_coef` in `paper_lib.R`.

- **RPE.** The README's population RPE, ((γ̂0 − a0)² + (γ̂ − γ)ᵀΣ(γ̂ − γ)) / σ², computed exactly from the known Σ. `rpe_test` is the finite-test version: held-out rows scored against their true mean.
  - For real-row designs (CPS1985, BostonHousing2) Σ is unknown, so only `rpe_test` (the held-out half) is reported.
  - The expected noisy-response error over σ² is RPE + 1.
- **Coefficient error.** `sse`, and `rel_sse` = ‖γ̂ − γ‖²/‖γ‖², both on the raw predictor scale.
- **Sign recovery.**
  - `correct`, `omitted` and `reversed` count the signals and sum to s.
  - `fp` and `support` count selected nulls and selected predictors.
  - `exact_signed` means every signal has the correct sign and every null is zero.
- **Supplied-prior metrics.**
  - `viol`: supplied signs that the fit violates.
  - `bad_true`, `bad_follow`, `bad_omitted`: the fate of mislabeled signals.
  - `fp_pr`, `fp_follow`: labeled nulls selected, and selected with the supplied sign.
- **Sign-penalty category.** Assigned at the selected ζ:
  - `compatible`: τ_sat = 0, so the τ = 0 fit already agrees with every guide sign.
  - `zero`, `interior`, `saturated`: τ = 0, 0 < τ < τ_sat, or τ ≥ τ_sat.
- **Diagnostics.** Grid-boundary flags, per-method timings, warnings and errors are kept for every replicate.

## Reuse record

Details are in each study's README and in [MANIFEST.csv](MANIFEST.csv). Each `results/reuse_check.csv` compares archived and new values of the same replicates.

| Study | Archived source | Decision |
|---|---|---|
| 1 | linear_tuned Models 1–10, 200 replicates (sulnet 0.5.1) | Regenerated exactly: same data, folds and test rows. Rerun with the full panel because the 0.5.2 lasso/enet anchor changed, and to add relaxed, 1-SE and population RPE. Baselines, suni_uni and suni_ridge reproduce the archived values. |
| 2 | Matched sensitivity, 78 overlapping settings, 500 replicates (sulnet 0.4.0) | Regenerated exactly. The five baselines reproduce the archive. suni2D was refitted with 0.5.2 and the guides, asymLASSO and the s sweep were added. The 0.4.0 rows are kept in `archived/`. |
| 3 | Sign-prior robustness, CPS1985 and Model 6 (sulnet 0.4.2) | CPS reproduces exactly with 0.5.2 (`cps_ntgrid`). It is rerun with the core panel on the default grid (`cps`) together with B4, B6 and B6c. Model 6 (linear_tuned) is kept as historical reference. |
| 4 | Robustness Boston rules; sign_prior_data semi-synthetic Boston panel | New. Coverage 0–100%, targeted and domain signs, and the two-level Theorem 4 priors. Archived Boston tables are kept for reference. |
| 5 | Sign-Rashomon formal replicates 101–300 (mixD); pilot replicates | mixD is rerun with the original analysis code (reproduces the archive) and adds the long grid and the core panel. The two pilot designs are confirmed on fresh replicates 1001–1200. |

## Deviations from the plan and decisions

- **B7 = linear_tuned Model 10.** The archived code calibrates σ from the *population* signal SD (`signal_sd / sqrt(3)` from `simulate_binomial`), not from the sample. The README describes it as sample-based. Model 10 is reproduced exactly as archived.
- **B1.** Magnitudes U(0.5, 1.5), random signs on predictors 1–12, γᵀγ = 1, σ² = 1/3. Predictors and coefficients are redrawn in every replicate (seed 21e6 + replicate).
- **B2.** Predictors 1–15 and 16–200 are independent AR(1) blocks with ρ = 0.5, redrawn in every replicate (seed 22e6 + replicate). The coefficients 5 × 2.5, 5 × 1.5 and 5 × 0.5 are scaled to unit signal variance; σ² = 1/3.
- **Study 2, s = 20 and 32.** These need 5 or 8 active blocks. The extra block factors are drawn after all the original draws, so k ≤ 3 reproduces the archived data exactly. Covariance, conflict indices and rescaling are computed for each k.
- **Studies 3 and 4 on matched designs.** B4, B5, B6 and B6c at the baseline use the Study 2 baseline replicates: the same data, noise and folds. Their no-prior and core-panel references are read from Study 2 rather than refitted.
- **BostonHousing2 (Study 4A).** Uses the robustness generator: seed 91e6 + replicate, half the rows for training. The archived 100-replicate table in the README came from a different replicate generator (sign_prior_data). It is kept in `archived/` for reference only.
- **Real-row designs.** No population Σ, so RPE is the held-out-half finite-test RPE.
- **Study 5.** The original analysis code (`analyze_suni`, `run_rep`, the follow-up long grid) was copied unchanged to `study5_rashomon/linear/rashomon_orig/` and is called as is.

## Status (21 December 2026)

**Linear studies.** All five are complete: 26,400 replicates with sulnet 0.5.2 (4a46968), glmnet 5.2, uniLasso 2.11 and R 4.2.2 on Argon.

| Study | Settings | Replicates | Failed replicates |
|---|---:|---:|---:|
| 1 Benchmarks | 12 (+ B4–B6 from Study 2) | 2,400 | 0 |
| 2 Sensitivity | 102 | 20,400 | 0 |
| 3 Incorrect priors | 5 | 1,000 | 0 |
| 4 Informative priors | 10 | 2,000 | 0 |
| 5 Rashomon region | 3 | 600 | 0 |

**The run.** 5 UI jobs and 56 all.q jobs of 64 slots each ran on 21 December 2026 from 02:34 to 03:34 Argon time. No job was evicted, and no lock or temporary file was left over. The summary job took 6 minutes on 32 slots. Fit-level warnings and errors are listed per setting in each `results/failures.csv`.

**Reuse checks** (`results/reuse_check.csv`):

- **Study 1.** For linear_tuned Models 1–10, 2,000 replicate pairs per method:
  - lasso, both adaptive lassos, both uniLassos, asymLASSO, suni_uni and suni_ridge reproduce the archived finite-test RPE and support within 1e-13.
  - suni_lasso and suni_enet differ, as expected, because the 0.5.2 prior anchor changed.
- **Study 2.** The five baselines reproduce the archived matched study in all 78 overlapping settings: 15,600 replicate pairs, within 1e-14. suni_uni was refitted with 0.5.2; the archived 0.4.0 fits are kept separately.
- **Study 3.** `cps_ntgrid` reproduces all 56 archived CPS robustness fits (sulnet 0.4.2) in all 200 replicates, within 1e-15.
- **Study 4.** In all 156 two-level fits, the realized ratio of standardized guide magnitudes on and off G equals L within 3e-15.
- **Study 5.** mixD replicates 101–300 reproduce all 18 archived rules within the archive's rounding (5e-7), including the tables and sign transitions quoted in the planning README.

**Local re-run of the summaries.** The replicate files were copied back into each study's `linear/results/reps/`. The summaries were then re-run on Windows (R 4.5.0, sulnet 0.5.2) in about 3 minutes. All 50 CSV outputs are identical to the ones written on Argon, including the 1.39 million replicate-level rows.

**Binomial studies.** Not started. Their folders are reserved (`studyN_*/binomial/`, `common/binomial/`).
