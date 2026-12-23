# Study 5: the Rashomon region (linear)

The [numerical follow-up](../../NUMERICAL_CHECKS.md) adds a third grid, all saved selection rules and checks against ordinary least squares. The package one-SE rule uses the two-dimensional minimum and its own SE. Anchored rules use the shared plain-endpoint reference. Every true-direction fit is oracle-assisted.

**Question.** Among models with comparable validation loss, can SUNI reduce sign reversals while retaining genuine effects? How do these choices affect out-of-sample prediction and false positives?

## Settings

| Setting | n | p | s | SNR | Replicates | Construction |
|---|---:|---:|---:|---:|---|---|
| `mixD_snr5` | 500 | 60 | 38 | 5 | 101–300 | The designed mixD example (5A). Two four-variable conflict blocks (equicorrelation 0.5, coefficients 2·(1, 1, 1, −1)); three five-variable blocks (equicorrelation 0.95, coefficients (1, 0.5, 0.5, 0.5, 0.5)); 15 independent weak signals of size 0.4; 22 independent nulls; unit signal variance. Data seed 63e6 + b. |
| `p16_Computers_dense_norm1_n250_snr1` | 250 | 9 | 9 | 1 | 1001–1200 | Gaussian predictors with the Computers correlation matrix and the pilot's fixed dense normal coefficient draw (5B). |
| `p12_equity_premium_macro_prior_unif1_n100_snr5` | 100 | 12 | 11 | 5 | 1001–1200 | Gaussian predictors with the equity-premium correlation matrix and theory-signed uniform magnitudes (5B). |

- **mixD replicates.** Replicates 101–300 are the archived formal replicates; replicates 1–24 were used to choose the design.
- **Pilot designs.** The correlation matrices and coefficient draws come from `pilot_designs.rds` of the screen and pilot, copied to `common/linear/data/rashomon_pilot_designs.rds`.
- **Disclosure.** The pilot designs were selected by screening 3,372 configurations; 16 went on to the pilot. Confirmation uses 200 fresh replicates, 1001–1200, which avoids screen replicates 1–20 and pilot replicates 101–120. The data seed is the design's seed + b.

The coefficient signs are true signs of a simulated outcome: the Computers and equity-premium designs use only the real correlation matrices.

## What each replicate runs

The original analysis code of `linear_sign_rashomon` is copied unchanged to [`rashomon_orig/`](rashomon_orig/) and called as is:

- `sign_rashomon_lib.R`
- `sign_rashomon_settings.R`
- `semisynth_lib.R`
- `followup_lib.R`

**`main`.** `run_rep()` on the negative-threshold grid: 100 ζ down to 1e-4 ζ_max, 20 τ positions. It fits:

- `adalasso_uni`, `uniLasso` and `uniLasso_loo`;
- the plain suni2D fit;
- the true-direction prior fit: prior s_j·|cor_j|, median anchor, recomputed in every fold.

`analyze_suni()` then computes:

- **The empirical region.** The smaller CV minimum of the plain grid's τ = 0 and τ = ∞ columns, plus one SE at that reference. The same cutoff is used for the constrained paths, the 2-D search and the prior fit.
- **The rules.**
  - Adaptive path (the τ = 0 column): CV min, 1/2-SE, 1-SE.
  - τ = ∞ column: CV min.
  - suni2D: CV min, the package's sign-guided 1-SE (`cv.1se`), the anchored 1/2-SE and 1-SE.
  - Oracle "best signs in the 1-SE set".
- **The sign-fate quantities** for the set W of coefficients that are wrong at the adaptive path's minimum.
- **Endpoint checks** against the separately fitted adalasso_uni and uniLasso.

**`long`.** The same plain and prior fits on the ζ grid extended with the same log spacing down to 1e-6 ζ_max, about 150 values (the follow-up's Q1 design), with their own region and rules.

**`core`.** The common core panel (rectangular grid, data-derived guides, CV min and 1-SE), scored by population RPE and sign counts.

**Method keys** follow the original study:

- Baselines: `adalasso_uni`, `uniLasso`, `uniLasso_loo`.
- Plain grid: `plain_ada0`, `plain_ada05`, `plain_ada1` (the adaptive path: CV min, 1/2-SE, 1-SE); `plain_uniInf`; `plain_cvmin`; `plain_cv1se`; `plain_anch05`; `plain_anch1`; `plain_orc_tw0` and `plain_orc_tw` (oracle).
- Prior fit: the same keys with `prior_` in place of `plain_`.

All `prior_` rules and the oracle selectors use simulated truth. The transition tables compare each rule with its own variant's adaptive minimum and count losses and gains by individual signal.

## Reuse

Archived results are in `archived/`:

- `rashomon_*`: formal mixD replicates, analysed with sulnet 0.4.2 (3afdd73).
- `followup_*`: extended grid, magnitude and anchor follow-ups.
- `semisynth_*`: screen and pilot.
- `baseline_panel_rashomon_rows_mixD_snr5.csv.gz`.

The main analysis of mixD replicates 101–300 is rerun with sulnet 0.5.2. `results/reuse_check.csv` compares it with the archived replicate metrics. All 18 archived rules agree in all 200 replicates within 5e-7, the rounding of the archived file. This includes the rule table and the sign transitions quoted in the planning README.

New in this run:

- the extended grid on the formal replicates;
- the core panel scored by population RPE;
- 200-replicate confirmations of the two pilot designs.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `reps/<setting>/<setting>_rNNNN.rds` | One replicate: `main`, `long`, `core`, truth summary, timings. The grids are thinned, without coefficient paths. |
| `replicate_metrics.csv.gz` | Replicate × grid (main / long) × method key × metric. Metrics: rpe, rev, bad_tw, conf_ok, zero, fp, df, new_wrong, Wsig_true, Wsig_zero, Wnull_zero, frac, correct. |
| `summary_long.csv` | Mean and MC SE per setting × grid × method × metric. Includes `rpe_minus_ada0`, the paired difference from the adaptive path's CV minimum. |
| `rashomon_set.csv` | The empirical region: reference, cutoff, size and share of the grid. |
| `sign_fate.csv` | For both variants and all three grids, totals for reversals recovered, omitted or still reversed, false positives removed, new errors, and correct effects lost or gained. |
| `endpoint_check.csv` | Grid endpoints vs the separately fitted adalasso_uni and uniLasso. |
| `paired_vs_adalasso_path.csv` | Each suni2D rule minus the adaptive-path rule with the same tolerance. |
| `grid_end.csv` | Boundary selections: τ = 0 or 2-D CV minimum at the smallest ζ of the main grid, in the extension of the long grid, or at its end. |
| `core_*` | The core panel in the standard format (`core_replicates.csv.gz`, `core_summary.csv`, `core_paired.csv`, `core_tau_categories.csv`, …). |
| `reuse_check.csv` | mixD main analysis vs the archived replicate metrics. |
| `tables.md` | Rule tables (main and long grid), sign fate, region size, endpoint and boundary checks, core panel. |
| `figures/region_<setting>.pdf` | For one replicate: CV error, population RPE, reversals, correct signals and false positives over the grid. The CV-eligible region is outlined, and the endpoints, minimum and practical 1-SE selections are marked. |
| `figures/replicates.pdf` | Replicate-level boxplots of RPE, correct signals, reversals and false positives for the main rules (red = mean). |
