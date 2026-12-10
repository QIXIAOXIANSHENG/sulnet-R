# Lambda-alpha grid designs: time and cv.min comparison

Run on Argon on 2026-12-07, 30 replicates of six earlier simulation models.
It compares the two lambda-alpha grid designs:

- **la_rect**: one lambda vector crossed with one alpha vector, from
  `../lambda_alpha_grid_design.md`;
- **la_ratio**: the same alpha vector with lambda depending on alpha,
  \(\lambda_{km}=\zeta_k(1+r_m)\), from `../lambda_alpha_grid.md`, Section 5,
  variant 2.

## Results

All 180 tasks finished without errors or warnings, and no cell went
uncomputed. Full tables are in `summary_tables.md`.

### Time

la_rect was slower than la_ratio in all 180 replicates. Times are medians of
one `cv.suni2D` call (full-data fit and 10 folds) on one core. The ratio is
taken within each replicate.

| model | la_rect (s) | la_ratio (s) | rect / ratio, median (IQR) | full-data passes, rect / ratio | default zeta-tau (s) |
| --- | --- | --- | --- | --- | --- |
| lin1 | 7.5 | 4.2 | 1.78 (1.70-1.96) | 2.5 | 5.6 |
| lin4 | 49.4 | 16.3 | 2.99 (2.89-3.15) | 7.9 | 46.2 |
| lin6 | 32.8 | 22.1 | 1.46 (1.38-1.54) | 1.5 | 37.1 |
| lin8 | 229.1 | 118.7 | 1.94 (1.87-2.03) | 1.8 | 176.9 |
| bin1 | 8.1 | 3.5 | 2.32 (2.18-2.45) | 7.8 | 0.6 |
| bin8 | 92.3 | 51.1 | 1.77 (1.73-1.84) | 2.3 | 81.9 |

Both designs have 2000 cells. la_rect needs 1.5 to 8 times the
coordinate passes. The run does not separate the two causes, the grid (its
cells below the zeta path) and the solver and traversal. The calibration fit
both designs need takes 0.07 to 0.9 s. On bin1 the default zeta-tau grid
has a single tau column in most replicates (every `tau.sat` is 0), hence
its 0.6 s.

### cv.min test error

Mean (se) over 30 replicates. The difference is paired, la_rect - la_ratio.
"rect lower" counts replicates where la_rect has the lower error.

| model | criterion | la_rect | la_ratio | rect - ratio | rect lower | default zeta-tau | old lambda-alpha |
| --- | --- | --- | --- | --- | --- | --- | --- |
| lin1 | rpe | 0.6373 (0.0433) | 0.6369 (0.0430) | 0.0004 (0.0008) | 18/30 | 0.6365 | 0.6367 |
| lin4 | rpe | 0.6763 (0.0319) | 0.6905 (0.0314) | -0.0142 (0.0028) | 26/30 | 0.6953 | 0.6855 |
| lin6 | rpe | 0.5197 (0.0357) | 0.5197 (0.0357) | 0.0000 (0.0000) | 12/30 | 0.5198 | 0.5197 |
| lin8 | rpe | 0.1335 (0.0073) | 0.1335 (0.0073) | -0.0000 (0.0000) | 13/30 (2 tied) | 0.1336 | 0.1335 |
| bin1 | rpe_kl | 2.7028 (0.3354) | 2.6347 (0.3088) | 0.0681 (0.0328) | 11/30 | 2.6341 | 2.8195 |
| bin8 | rpe_kl | 0.2476 (0.0111) | 0.2476 (0.0111) | -0.0000 (0.0000) | 13/30 (1 tied) | 0.2475 | 0.2476 |

- **lin1, lin6, lin8, bin8:** the designs are equivalent. On lin6, lin8 and
  bin8 the paired differences are below 1e-4, and the default zeta-tau grid
  gives the same errors. On every model, all six included, the four methods
  have the same mean sign agreement, TPR and FPR to within 0.003. Mean support
  differs by at most 2.4 variables (lin4).
- **bin1:** la_rect is worse, and the gap comes entirely from cells below the
  zeta path. On bin1 every `tau.sat` is 0 in 26 of 30 replicates, so
  \(r_{\max}=2\). In 7 replicates la_rect selected a cell at
  \(\alpha=2/3\) whose positive penalty \(\lambda/3\) is below
  \(\zeta_{\min}\) (`lambda.factor` 0.01). Its excess rpe_kl in those
  replicates is 0.28 on average and 0.88 at most. In the other 23 it is
  0.002. la_rect had the lower minimum CV loss in 26 of 30 replicates. So CV
  prefers these less penalized fits, but they mostly predict worse. The old
  lambda-alpha grid reaches the same region and does worse still (2.82). In
  those replicates la_ratio stops at \(\zeta_{\min}\), so the lower end of
  the zeta path is binding. The effect is real but noisy. In a local check on
  10 replicates (different data), la_rect went below the path in 3. Its rpe_kl
  there was higher by 0.06 and 0.09 in two and lower by 1.29 in the third,
  where both designs fit badly (9.4 and 10.6). Each replicate's difference was
  about the same at `eps = 1e-8` and `1e-14`, so on bin1 it is not a
  convergence effect.
- **lin4:** la_rect looks better, but this is a convergence effect of the
  default `eps = 1e-8`, not a grid effect. lin4 has p = 1000 and n = 300, and
  at 1e-8 the fits at small zeta have not converged. Fits of the same cell
  then depend on the warm-start path, so the CV curves of the two designs
  differ by 1e-4 to 4e-4, about as much as the columns differ from each other.
  The same grid fitted with the two solvers gives different selections. In a
  local check on 3 replicates, `checks/diag_eps.R`, the gap disappears once the
  fits converge:

  | replicate | eps 1e-8: rect / ratio | eps 1e-11 (`maxit = 1e6`): rect / ratio |
  | --- | --- | --- |
  | 1 | 0.842 / 0.865 | 0.918 / 0.918 |
  | 2 | 0.493 / 0.517 | 0.848 / 0.826 |
  | 3 | 0.701 / 0.750 | 0.752 / 0.752 |

  At 1e-11 replicates 1 and 3 select the same cell or one as good, and on
  replicate 2 la_ratio is better. Both converged errors are higher than at
  1e-8. On lin4 the unconverged fits predict better, and the effect is larger
  than any grid difference. This concerns every lin4 result fitted at the
  default tolerance, not only this comparison. At `eps = 1e-14` with the
  default `maxit`, la_rect used up its whole pass budget (2,000,001 passes,
  607 s) and left cells uncomputed.

### Time at a tight tolerance

From the local checks: on lin4 at `eps = 1e-11`, la_rect took 106 to 131 s
and la_ratio 13 to 15 s, a ratio of 7 to 9 (3 replicates; about 3.7 at 1e-8
on the same data). On bin1 the ratio was 4.2 at `eps = 1e-14` and 3.4 at 1e-8
(10 replicates). The gap in time grows as the tolerance tightens.

### Conclusion

la_ratio is 1.5 to 3 times faster at the default tolerance, and 4 to 9 times
faster at a tight one. Its cv.min error is the same as la_rect's on four of
the six models. On bin1, la_rect is mostly worse, through cells below the
zeta path. On lin4 the apparent la_rect advantage is a convergence effect.
Nothing here favors the rectangle's extra cells. If the rectangle is kept for
interface reasons, clipping its positive penalty at \(\zeta_{\min}\) would
remove the cells behind the bin1 result.

## Setup

**Shared calibration.** For each replicate, a sign-constrained zeta-tau fit
(`suni2D(method = "zeta_tau", tau = Inf)`) on the full data gives the zeta
grid \(\zeta_k\) (100 values) and \(T_k=\) `tau.sat`. Both designs use the
rows with a known \(T_k\) and the same 20 ratios \(r_m=\alpha_m/(1-\alpha_m)\),
geometric from 1 to \(r_{\max}=1+\max_k T_k/\zeta_k\). When every \(T_k\) is 0,
\(r_{\max}=2\), the fallback of the design note. So the two designs share the
alpha vector and differ only in the lambda axis. Both have 100 x 20 cells, and
every candidate has finite penalties.

| design | lambda | fitted by |
| --- | --- | --- |
| la_rect | one vector, geometric from \(\max_k(2\zeta_k+T_k)\) to \(2\min_k\zeta_k\); \(2\zeta_{\max}\) replaces the nearest interior value | `cv.suni2D(method = "lambda_alpha", lambda, alpha)`: the native lambda-alpha solver |
| la_ratio | \(\lambda_{km}=\zeta_k(1+r_m)\), one row per zeta | `cv.suni2D(method = "zeta_tau", zeta, tau)` with the matrix \(\tau_{km}=\zeta_k(r_m-1)\): the zeta-tau solver, which CV folds refit as it is |

With unit factors the two solvers apply the same thresholds to a cell. At
`eps = 1e-14`, three ratio columns of lin1, replicate 1, fitted both ways
agreed to about \(10^{-6}\) in the coefficients, with equal objective values.
At the default `eps = 1e-8` they do not agree when p > n. On lin4 (local
replicate 1, full data and one training fold), the unsaturated columns differ
by up to \(5\times10^{-3}\) in the coefficients and \(10^{-2}\) in rms test
prediction. In the lasso column (r = 1), the active set at the smallest
zeta has 355 variables at 1e-8 and 252 at 1e-14, with either solver. At 1e-14 the two solvers agree to about \(10^{-5}\). The
sign-constrained column agrees to \(10^{-14}\) at either tolerance.

**References.** `zt_rect` is the default zeta-tau grid
(`cv.suni2D(method = "zeta_tau")`, rectangular tau grid) and `la_old` the
current default lambda-alpha grid.

**Models and settings.** These are the generators, seeds and folds of the
earlier studies, read from their scripts. `mvrnorm` draws depend on the
platform, so the Argon replicates of models built with it need not equal the
earlier local runs bit for bit.

| model | source | n, p | settings |
| --- | --- | --- | --- |
| lin1 | `linear_tuned` model 1: AR(1) 0.5, no sign conflict | 100, 200 | Gaussian, `standardize = FALSE`, `lambda.factor = 1e-4` |
| lin4 | `linear_tuned` model 4: equicorrelated 0.5, sigma 0.1 | 300, 1000 | as lin1 |
| lin6 | `linear_tuned` model 6: sign conflict, blocks of 4 | 200, 500 | as lin1 |
| lin8 | `linear_tuned` model 8: sign conflict, blocks of 10 (rho 0.7) | 400, 1000 | as lin1 |
| bin1 | `binomial_tuned` model 1: AR(1) 0.8 with a class shift | 100, 300 | binomial, `standardize = FALSE`, `lambda.factor = 0.01` |
| bin8 | `binomial_sign_conflict` model 8: blocks of 10 (rho 0.7) | 400, 1000 | as bin1 |

All methods use the 10 folds of the replicate, the default CV loss (MSE or
deviance) and are scored at cv.min: rpe for Gaussian models, rpe_kl for
binomial ones, as in the earlier studies.

**Timing.** Each replicate runs on one worker, la_rect and la_ratio one after
the other, in alternating order by replicate. The time of a design is that of
its `cv.suni2D` call, which includes the full-data fit and 10 fold fits. The
calibration fit, which both designs need, is reported separately. Each 40-slot
node runs 20 workers, one per physical core. The two designs also differ in
solver and traversal (`gridIndexLA` against the zeta-tau warm-start order), and
the times include that difference, since each design would use its own solver.

## Files

| file | what it is |
| --- | --- |
| `la_lib.R` | data, calibration, both grids, fitting and scoring of one replicate |
| `run_compare.R` | claim-based driver (`Rscript run_compare.R <ncores> [stale_hours] [filter] [reps]`) |
| `summarize_compare.R` | writes `summary_tables.md` and `all_results.rds` from `results/` |
| `argon/` | install script and SGE job |
| `results/` | one file per model and replicate |
| `checks/` | local follow-up checks: `diag_lin4.R` (per-column CV of both designs and of the la_ratio grid on the lambda-alpha solver), `diag_fold.R` (same cells, two solvers, two tolerances), `diag_eps.R` (both designs at given tolerances), and their saved results |
