# Study 2: sensitivity to SNR, sample size, dimension and sparsity (linear)

**Question.** When does each guide become informative, and when does CV relax the directional penalty?

## Settings

102 settings with 200 paired replicates each (replicates 1–200). There are six scenarios: the three coefficient patterns of B4–B6 under two covariance designs. Each scenario has a baseline and one-at-a-time sweeps around it.

| Parameter | Levels | Baseline |
|---|---|---:|
| SNR | 0.75, 1.5, 3, 6, 12 | 3 |
| n | 100, 150, 200, 300, 500 | 200 |
| p | 100, 250, 500, 1000, 2000 | 500 |
| s | 4, 8, 12, 20, 32 (1, 2, 3, 5, 8 active blocks of four) | 12 |

Each scenario has 1 + 4 × 4 = 17 settings. The patterns are positive (1, 1, 1, 1), aligned (1, 1, −1, −1) and conflict (1, 1, 1, −1), repeated in every active block. The two covariance designs are:

- **clean:** active blocks of four with equicorrelation 0.5; all nulls independent.
- **correlated:** equicorrelated blocks of ten (ρ = 0.5); each active block holds four signals and six nulls, and further blocks hold only nulls.

Coefficients are rescaled so that γᵀΣγ = 1 and σ² = 1/SNR.

**Setting ids.** For example `clean_conflict_n200_p500_snr3`. SNR 0.75 is written `snr0p75`. The s sweep adds `_s4`, `_s8`, `_s20` or `_s32`. `settings.csv` lists every setting.

**Generator.** The archived `matched_sensitivity_lib.R`, with the original seeds and random-number order (see `common/linear/designs.R`):

- Seeds: x from 11e6 + b (clean) or 12e6 + b (correlated); noise from 13e6 + b; folds from 14e6 + 1000 b + n.
- Designs, errors and folds are paired across settings wherever the dimensions allow, because each draw comes from a maximal 800 × 2000 matrix.
- The s sweep needs more than three blocks of the clean design. The extra block factors are drawn after every original draw, so the s = 12 data are exactly the archived data. Covariance, conflict indices and rescaling are computed for each number of blocks.

The clean baselines are B4, B5 and B6 of Study 1. The baselines also serve as the data of Studies 3 and 4.

**Methods.** The whole core panel on every replicate: lasso, adalasso_uni, adalasso_lasso, uniLasso_loo, uniLasso, asymLASSO, and suni2D with univariate, lasso, enet, ridge and relaxed guides. Rules are `min` and `1se`; suni2D also has `tau0`, `tau0_1se` and `tauInf`.

## Reuse

78 of the 102 settings (every s = 12 setting) match the archived matched study: 500 replicates, sulnet 0.4.0, six methods. Its per-replicate rows, summaries, τ summary, run audit and README are in `archived/`.

- The new run regenerates replicates 1–200 of those settings exactly. `results/reuse_check.csv` compares the archived and new values of the same replicates.
- lasso, adalasso_uni, adalasso_lasso, uniLasso_loo and uniLasso reproduce the archived RPE, coefficient error and support in all 78 settings: 15,600 replicate pairs, within 1e-14.
- suni2D (univariate guide) was refitted with 0.5.2. Its default grid and CV changed slightly since 0.4.0, so the archived suni2D rows are not mixed with the new ones. Even so, its mean RPE stays within 0.5% of the archived value in every setting (0.08% on average); individual replicates can select a different fit.
- The 24 sparsity settings are new.

**Extending to 500 replicates.** `Rscript common/linear/run_linear.R studies=2 reps=201:500`. Replicates 201–500 of the archived settings would again reproduce the archived baselines.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `reps/<setting>/<setting>_rNNNN.rds` | One replicate (metrics, selections, sparse coefficients, suni2D diagnostics, timings, warnings). |
| `replicates.csv.gz`, `summary.csv`, `paired.csv`, `grid_edges.csv`, `failures.csv`, `replicates_per_setting.csv` | As in Study 1. `paired.csv` also compares each suni CV minimum with its τ = ∞ column. |
| `tau_categories.csv` | For every suni2D selection, the share of replicates whose selected sign penalty is: |
| | `compatible`: the τ = 0 fit already agrees with every guide sign at the selected ζ, so τ has no effect. |
| | `zero`, `interior`, `saturated`: τ = 0, 0 < τ < τ_sat, τ ≥ τ_sat. |
| | `zero_given_conflict`: the zero share among replicates that were not compatible. |
| | Also the share in the τ = ∞ and τ = 0 columns and at the smallest ζ. |
| `reuse_check.csv` | Archived (0.4.0) vs new values per overlapping setting and method. |
| `settings.csv` | The 102 settings. |
| `tables.md` | Baseline tables (CV min and 1-SE RPE, false positives, reversed signals) and the τ categories of the CV-minimum suni2D selections. |
| `figures/sensitivity_rpe.pdf` | One page per scenario; panels for SNR, n, p and s; mean RPE (CV min) of the 11 methods. |
| `figures/tau_categories.pdf` | τ-category shares of `suni_uni.min` across each sweep. |

**About the τ categories.** The archived τ summary reported the weakest sign penalty of a 0.4.0 grid. Here the categories are computed from the selected τ and the fit's own τ_sat at the selected ζ, so `zero` means τ = 0 exactly.
