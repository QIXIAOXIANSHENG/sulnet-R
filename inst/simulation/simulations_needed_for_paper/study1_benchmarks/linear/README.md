# Study 1: benchmark simulations (linear)

**Question.** How competitive is SUNI across conventional regression problems, including settings that favor other methods?

## Settings

200 replicates each (replicates 1–200). Every replicate fits the core panel ([IMPLEMENTATION.md](../../IMPLEMENTATION.md)) on the same ten folds.

| ID | Setting id | n | p | s | SNR | Design |
|---|---|---:|---:|---:|---:|---|
| B1 | `B1_indep_n200_p500_s12_snr3` | 200 | 500 | 12 | 3 | Independent N(0, 1) predictors; magnitudes U(0.5, 1.5), random signs, γᵀγ = 1. Redrawn every replicate (seed 21e6 + b). |
| B2 | `B2_ar1blocks_n100_p200_s15_snr3` | 100 | 200 | 15 | 3 | Modified Model 1: predictors 1–15 and 16–200 are independent AR(1) blocks (ρ = 0.5). Coefficients 5 × 2.5, 5 × 1.5, 5 × 0.5 scaled to unit signal variance. x redrawn every replicate (seed 22e6 + b). |
| B3 | `M5` | 100 | 30 | 6 | ≈1 | linear_tuned Model 5 (uniLasso home court), two-stage response, archived data cache. |
| B4 | Study 2 `clean_positive_n200_p500_snr3` | 200 | 500 | 12 | 3 | Matched positive blocks (1, 1, 1, 1). |
| B5 | Study 2 `clean_aligned_n200_p500_snr3` | 200 | 500 | 12 | 3 | Matched aligned mixed signs (1, 1, −1, −1). |
| B6 | Study 2 `clean_conflict_n200_p500_snr3` | 200 | 500 | 12 | 3 | Matched sign conflict (1, 1, 1, −1). |
| B7 | `M10` | 400 | 1000 | 12 | 3 | linear_tuned Model 10: global AR(1) with ρ = 0.8, (1, 1, 1, −1.5) at 1–4, 101–104, 201–204. |
| — | `M1` … `M10` | | | | | The original linear_tuned Models 1–10 with their data, folds and test rows, for the supplement. |

**Notes.**

- B4–B6 are fitted in Study 2 (identical replicates). The summarizer reads them from Study 2's results.
- **Model 10 noise.** The archived code sets σ = population signal SD / √3, from `simulate_binomial`, not from the sample. The planning README calls the calibration sample-based. B7 reproduces the archived Model 10 exactly.
- **Models 1–5** read the archived Windows-made data cache (`common/linear/data/linear_tuned_m*.rds`). Models 1–4 reuse fixed training and test designs; Models 6–10 redraw them in every replicate.
- **RPE.**
  - `rpe` is exact population RPE from the generating covariance; for linear_tuned models this is the population Σ of each model.
  - `rpe_test` is the archived metric: finite-test RPE on the 100 held-out rows (30 for Models 1–3) against the true mean.

## Reuse

The archived linear_tuned results (sulnet 0.5.1, 200 replicates) are in `archived/`:

- `linear_tuned_reps.csv.gz`: main run, every replicate.
- `linear_tuned_prior_variants.csv.gz`: the 16 prior configurations.
- `res_model*.rds`, `linear_tuned_tables.pdf`, `linear_tuned_README.md`.

The new run regenerates the same data, folds and test rows. `results/reuse_check.csv` compares archived and new finite-test RPE and support replicate by replicate:

- lasso, both adaptive lassos, both uniLassos, asymLASSO, suni_uni and suni_ridge reproduce the archived finite-test RPE and support in all ten models: 2,000 replicate pairs per method, within 1e-13.
- suni_lasso and suni_enet differ by design. sulnet 0.5.2 changed their default prior anchor from "none" to "max". The new values equal the archived 0.5.2 prior variants `lasso_uni_min` and `enet0.01_uni_min`; the main-run rows used the old anchor.

The README warns that the displayed lasso and elastic-net guide rows of `linear_tuned_tables.R` were chosen per model over 4 and 12 configurations. That selection is exploratory and is **not** used here. suni_lasso and suni_enet are the prespecified 0.5.2 defaults.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `reps/<setting>/<setting>_rNNNN.rds` | One replicate, from `run_task()` in `tasks.R`. |
| `replicates.csv.gz` | One row per replicate × selection: metrics, selected penalties and grid positions, τ category, boundary flags. |
| `summary.csv` | Mean, Monte Carlo SE and n per setting × selection × metric. |
| `paired.csv` | Paired differences on common replicates: every selection vs `suni_uni.min`; suni selections vs `adalasso_uni.min`; each suni CV choice vs its τ = 0 control (`.min` vs `.tau0`, `.1se` vs `.tau0_1se`). |
| `tau_categories.csv` | suni2D selections: shares compatible / zero / interior / saturated, and τ- and ζ-boundary shares. |
| `grid_edges.csv` | Every selection: share at the largest or smallest penalty. |
| `failures.csv` | Errors and warnings per setting × fit, with message and number of replicates. |
| `replicates_per_setting.csv` | Completed replicates, task errors, time per replicate. |
| `reuse_check.csv` | Archived vs new values (see above). |
| `tables.md` | Prediction table (CV min and 1-SE), suni2D τ = 0 and τ = ∞ columns, estimation and selection tables for B1–B7, and supplementary tables for M1–M10. |

**Re-run one replicate locally:** `Rscript common/linear/run_linear.R studies=1 settings='^M5$' reps=1 results=<tmp>`

**Summarize:** `Rscript common/linear/summarize_linear.R studies=1`. Run it after Study 2 so that B4–B6 are present.
