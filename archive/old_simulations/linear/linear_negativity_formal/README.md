# Formal Gaussian study of the suni2D negativity penalty

This study checks and then formalizes the last setting in
`inst/simulation/linear_negativity_search/README.md` ("Tight-solver search
with an exact tau-zero row"). The question is whether the extra suni2D
penalty on coefficients that oppose their univariate sign (tau) does real
work there, rather than reducing to its two endpoints: tau = 0 (the adaptive
lasso with univariate weights) and a very large tau (the sign-constrained
uniLasso fit).

It has two parts:

1. **Verification** (`results/verify`): the baseline design only, 50 fresh
   replicates. suni2D gets a much wider tau grid, the zeta grid is
   extended, adalasso_uni is also tuned over its weight exponent gamma, and
   the exact population RPE of every grid cell is stored. CV can then be
   compared with the best achievable tau and replayed on smaller grids.
2. **Formal sweeps** (`results/formal`): 100 replicates of all methods at
   27 settings, changing SNR, n, p and the support size s one at a time
   around the baseline.

Everything ran on Argon (all.q, restartable jobs); scripts, logs and results
are in `~/sulnet/linear_negativity_formal` there.

## Design

Baseline: n = 300, p = 1000, every pair of predictors has correlation
rho = 0.3, and the coefficients are

```r
beta_raw <- c(rep(1, s - 1), -2, rep(0, p - s))      # s = 100
signal_var <- 0.7 * sum(beta_raw^2) + 0.3 * sum(beta_raw)^2   # 2894.8
beta <- beta_raw / sqrt(signal_var)
sigma <- 1 / sqrt(snr)                                 # snr = 10,000
```

All population marginal slopes (Sigma beta) are positive: 0.554 for the
positive signals, 0.515 for the -2 coefficient, and 0.541 for every null.
The -2 coefficient is therefore a genuine marginal-sign conflict, and the
negativity penalty has many null directions in which to suppress spurious
sign reversals. Prediction error is computed exactly,
`RPE = (intercept^2 + delta' Sigma delta) / sigma^2` with
`delta = estimate - beta`.

The design is the same as `tight_dense_s100_c1_m2_n300_p1000_snr10000_r0p3`
in the search folder, but the random numbers are new. Within a replicate,
the shared factor, noise and 50-column design blocks are drawn at their
maximum size and taken as prefixes. Settings that differ only in SNR, s or
p therefore share data, and settings with the same n share folds
(`nf_draw_data` in `negativity_formal_lib.R`).

Each sweep changes one quantity and keeps the others at the baseline:

| sweep | values |
|---|---|
| SNR | 1, 10, 100, 1,000, 3,000, **10,000**, 30,000, 100,000 |
| n (p = 1000) | 120, 150, 200, **300**, 500, 1,000, 2,000 |
| p (n = 300) | 150, 200, 300, 500, **1,000**, 2,000, 5,000 |
| s (n = 300, p = 1000) | 10, 20, 50, **100**, 150, 200, 250, 300 |

Bold marks the baseline. The least extreme ends have low SNR, n > p
(n = 2,000) or p < n (p = 150, 200); the most extreme ends have s close to
n (n = 120, s = 300), SNR 100,000 and p = 5,000.

`design_check.R` writes `results/design_check.csv` and confirms that every
setting keeps the baseline structure: the -2 coefficient has a positive
marginal slope (smallest margin at s = 10: 0.143 against 0.430 for nulls),
every other active and every null predictor has a positive marginal slope,
and null predictors exist (p - s >= 50). This needs s > 1 + 2/rho, i.e.
s >= 8, so s = 10 is the smallest support used.

## Methods

All solvers are run to tight convergence (suni2D `eps = 1e-12`, glmnet
`thresh = 1e-12`, pass limit 1e8). RPE divides by sigma^2, so at SNR 10,000
unconverged fits are badly magnified: on a pilot replicate the oracle RPE
was 55.6 at suni2D's default eps 1e-8, 21.3 at 1e-10, 17.5 at 1e-12 and
17.4 at 1e-14. All CV uses the same 10 folds.

| method | definition |
|---|---|
| `suni2D` | `cv.suni2D(method = "zeta_tau", standardize = FALSE)` on the grid below; CV minimum over zeta and tau |
| `suni_tau0` | the same fits, CV minimum within the exact tau = 0 row (the adaptive-lasso objective, gamma = 1) |
| `suni_strict` | the same fits, CV minimum within the largest-tau row (sign-constrained; checked to have no coefficient opposing its univariate sign) |
| `uniLasso` | `uniLasso::cv.uniLasso(loo = FALSE, standardize = FALSE)` |
| `uniLasso_loo` | the same with `loo = TRUE` |
| `lasso` | `cv.glmnet` |
| `adalasso_uni` | adaptive lasso, weights 1/abs(univariate slope), honest CV (slopes recomputed in each training split) |
| `adalasso_uni_gamma` | the same, weights 1/abs(slope)^gamma, CV over lambda and gamma jointly |
| `adalasso_lasso` | adaptive lasso with CV-lasso weights; the first-stage CV is redone inside each outer training split |

`suni_tau0` and `suni_strict` are rows of the suni2D fit, not separate
estimators; they isolate what tuning tau adds. As packaged,
`cv.uniLasso` computes its univariate first stage once on all the data.

Grids:

- suni2D zeta: the automatic geometric grid from zeta_max down to
  1e-7 zeta_max, 141 values. (The search folder used 100 values down to
  1e-4, which truncated the optimum.)
- suni2D tau: exact 0 plus `zeta_max * 10^seq(3, -7, by = -0.25)`, 42 rows in
  total. The search folder's automatic grid had 10 values between
  1e-4 zeta_max and zeta_max, with nothing between its smallest value and 0.
- adaptive lasso: 161 lambdas to 1e-8 of each path's lambda_max. gamma in
  {0, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3} in the formal run;
  {0.25, ..., 3} in the verification.
- lasso and uniLasso: 161 lambdas to 1e-8 in the formal run; 141 to 1e-7
  in the verification.

A CV choice of tau is classed as **zero** (tau = 0), **strict** (tau > 0
but no fitted coefficient opposes its univariate sign, so by the KKT
conditions the fit equals the sign-constrained fit at that zeta) or
**interior** (tau > 0 and some coefficient keeps an opposing sign, so the
extra penalty is finite and binding).

## Verification of the baseline

Fifty fresh replicates (seeds 1001-1050). Means with Monte Carlo standard
errors in parentheses:

| method | RPE | relative SSE | false positives | conflicted coefficient recovered | selected nulls opposing their marginal sign |
|---|---:|---:|---:|---:|---:|
| suni2D | 17.15 (2.11) | 0.068 (0.008) | 199.9 (3.4) | 1.00 | 20.7 (1.1) |
| suni2D, tau = 0 row | 22.28 (2.91) | 0.088 (0.011) | 245.3 (12.2) | 1.00 | 48.1 (5.7) |
| suni2D, strict row | 83.42 (3.10) | 0.331 (0.012) | 160.2 (1.9) | 0.00 | 0.0 |
| uniLasso | 83.32 (2.99) | 0.332 (0.012) | 159.0 (1.8) | 0.00 | 0.0 |
| uniLasso, LOO | 87.88 (3.24) | 0.339 (0.012) | 159.4 (1.7) | 0.00 | 0.0 |
| lasso | 17.07 (2.23) | 0.068 (0.009) | 235.2 (9.1) | 1.00 | 38.7 (3.8) |
| adalasso_uni (gamma = 1) | 22.40 (2.92) | 0.088 (0.011) | 234.2 (8.7) | 1.00 | 41.1 (3.9) |
| adalasso_uni, tuned gamma | 18.05 (2.44) | 0.071 (0.010) | 234.0 (8.5) | 1.00 | 40.3 (3.7) |
| adalasso_lasso | 7.80 (2.03) | 0.031 (0.008) | 63.2 (10.0) | 1.00 | 4.8 (0.9) |

Paired RPE differences, suni2D minus each comparator:

| comparator | difference (SE) | 95% CI | suni2D better in |
|---|---:|---:|---:|
| its tau = 0 row | -5.12 (2.06) | [-9.26, -0.98] | 78% |
| its strict row | -66.26 (1.84) | [-69.97, -62.56] | 100% |
| uniLasso | -66.17 (1.85) | [-69.88, -62.45] | 100% |
| adalasso_uni (gamma = 1) | -5.25 (2.08) | [-9.43, -1.06] | 78% |
| adalasso_uni, tuned gamma | -0.90 (1.69) | [-4.30, 2.51] | 54% |
| lasso | +0.08 (1.23) | [-2.39, 2.55] | 50% |
| adalasso_lasso | +9.35 (1.28) | [6.78, 11.92] | 4% |

**The negativity penalty is genuinely active in this setting.**

- CV chose an interior tau in all 50 replicates, never tau = 0 and never a
  sign-constraining tau. The median selected tau/zeta was 11.9
  (interquartile range 3.4-67.2), so negative deviations from the
  univariate sign cost about 13 times as much as positive ones but are not
  forbidden.
- The best population RPE over the whole grid is also interior in all 50
  replicates: 13.92 on average, against 21.16 for the best tau = 0 cell and
  80.08 for the best strict cell (oracle gain over tau = 0: -7.24, SE 2.12).
- Relative to its own tau = 0 row, tuned suni2D keeps the conflicted
  coefficient in every replicate while selecting 45.4 (SE 10.9) fewer false
  positives and 27.3 (SE 5.8) fewer null coefficients that oppose their
  marginal sign.
- The large-tau row never contains a coefficient opposing its univariate sign
  and reproduces uniLasso (RPE 83.42 vs 83.32).

![Verification tau profile](results/verify/figures/verify_tau_profile.png)

The figure averages, for every tau row, the population RPE at the zeta
chosen by CV within that row and at the best zeta in that row. Both have
their minimum at tau of about 1e-4 zeta_max, and CV's selections (grey bars)
fall in that dip.

**But the gain over adalasso_uni in the search README mostly reflects
gamma = 1.** With the weight exponent tuned by CV, the adaptive lasso picks
the smallest gamma offered (0.25) in 76% of replicates. That moves toward
the plain lasso, and the RPE difference to suni2D shrinks to -0.90
(SE 1.69). Plain lasso ties suni2D in RPE (difference +0.08) while selecting
35 more false positives and 18 more opposing-sign nulls. The adaptive lasso
with lasso weights is clearly best in this design (RPE 7.80). The formal
run therefore adds gamma = 0 and 0.1 to the gamma grid.

**The search-folder result is not a grid artifact.** `analyze_verify.R`
replays CV on subsets of the stored grid (`results/verify/subgrid_summary.csv`):

| tau rows / zeta columns | suni2D RPE | minus tau = 0 row (SE) | interior choices | zeta at grid end |
|---|---:|---:|---:|---:|
| full 42 x 141 | 17.15 | -5.12 (2.06) | 100% | 8% |
| tau every half decade, 22 x 141 | 18.38 | -3.90 (1.65) | 98% | 2% |
| tau every decade, 12 x 141 | 18.13 | -4.13 (1.61) | 98% | 20% |
| tau like the old automatic grid, 11 x 141 | 17.80 | -4.49 (1.78) | 96% | 2% |
| old automatic-like tau and old zeta range (to 1e-4), 11 x 81 | 17.80 | -4.30 (1.50) | 94% | 78% |
| zeta only to 1e-4, 42 x 81 | 16.94 | -5.15 (2.08) | 98% | 78% |
| tau only up to zeta_max, 30 x 141 | 17.15 | -5.12 (2.06) | 100% | 8% |

The interior advantage holds on every grid. The old zeta range is
truncated (CV picks its last value 78% of the time), which is why the
formal run uses the 1e-7 range. Tau rows above zeta_max are never selected
but are kept so that the strict endpoint is always on the grid.

Audit: 50 files, no method errors, no incomplete grid cells, no solver error
codes. The only warnings are glmnet 5.2 deprecation notices for passing
`thresh`/`maxit` directly. Those values are still used: one replicate run
with glmnet 4.1 locally and 5.2 on Argon agreed to 1e-14 in every
coefficient. A replicate took a median of 60 minutes on one Argon slot
(maximum 111).

## Formal sweeps

One hundred fresh replicates (seeds 1-100) of every method at each of the
27 settings. Full tables are in `results/formal/tables.md`, generated by
`tables_negativity_formal.R` from `results/formal/summary.rds`; the CSV
summaries sit beside them.

**Status of this run.** Complete: all 2,700 replicate files (100 per
setting) are included below. n = 1,000 and n = 2,000 were the slowest
settings (median 6-7 hours per replicate on an all.q slot, at most 9.6,
against 0.1-2.4 hours elsewhere).

![RPE of all methods](results/formal/figures/rpe_methods.png)

![suni2D against its own endpoints](results/formal/figures/rpe_within_suni.png)

![Paired RPE ratios](results/formal/figures/paired_ratio.png)

![Where CV puts tau](results/formal/figures/tau_choice.png)

### Main findings

**1. Where the negativity penalty does real work.** CV chooses a finite,
binding tau (interior) in 95-100% of replicates whenever the signal is
strong relative to the noise and the design is not hopeless: SNR >= 1,000
at the baseline n, p and s; n = 300-2,000; p = 150-1,000; s = 50-100. In
those settings the oracle tau is interior too (86-100%). How much the
penalty helps, relative to suni2D's own tau = 0 row, grows with SNR and
with how hard the problem is:

- SNR 1,000 / 3,000 / 10,000 / 30,000 / 100,000: -0.49 / -1.73 / -3.92 /
  -8.22 / -18.7 RPE (6% / 12% / 20% / 29% / 36% of the tau = 0 RPE), each
  about 3 SE or more from zero. The selected negative-to-positive penalty ratio
  rises with SNR (median tau/zeta 5 at SNR 1,000, 17 at SNR 100,000).
- Harder baseline neighbours: n = 200 (-1.47, SE 0.34), p = 2,000
  (-4.44, SE 0.92) and s = 150 (-3.25, SE 0.47), where CV splits between
  interior and strict tau.
- Easier neighbours: p = 150-500, n = 500 and s = 50 still select an
  interior tau, and the gain is statistically clear, but small: 1-6% of
  the tau = 0 RPE (for example -0.164 of 2.65 at p = 500). At n = 1,000
  and 2,000 CV still picks an interior tau (98% and 95% of replicates),
  but the selected ratio tau/zeta shrinks (median 1.1 and 0.45) and so
  does the gain: -0.0019 (SE 0.0007, 0.5%) at n = 1,000 and -0.00014
  (SE 0.00015, not significant) at n = 2,000.

**2. Where it reduces to an endpoint** (allowed in the sweeps):

- Low SNR (1 and 10): CV takes the sign-constrained end in 79% and 72% of
  replicates. All methods are then within a few percent of each other;
  lasso is best.
- Small support (s = 10): CV takes tau = 0 in 90% of replicates.
- Saturated designs (n <= 150, s >= 200, p = 5,000): CV takes the strict end
  in 73-96% of replicates and the oracle agrees. Every method has RPE above
  100 there.

**3. Against the other methods the picture is less favourable.**

- **Lasso** matches suni2D almost everywhere. Apart from s = 10, the two
  mean RPEs differ by at most 4%, except at SNR 1, where lasso is 8% better.
  Lasso is slightly but significantly better at SNR <= 1,000 (e.g. +0.165,
  SE 0.063, at SNR 1,000); suni2D is slightly better at n >= 500 (by
  0.7-1.5%) and marginally better at s >= 200 (by under 0.3%). With equal
  RPE, suni2D is sparser than lasso (verification: 35 fewer false
  positives at the baseline).
- **Adaptive lasso with univariate weights and tuned gamma** is beaten by
  suni2D where the penalty works hardest: SNR 3,000 (-0.49, SE 0.21),
  10,000 (-1.94, SE 1.0), 30,000 (-6.42, SE 3.1), n = 200 (-4.29, SE 1.4),
  p = 2,000 (-3.78, SE 1.4), s = 150 (-4.68, SE 0.80). The tuned gamma does
  clearly better at s = 10, n = 120 and s >= 250; elsewhere the two differ
  by about 2% or less.
- **Adaptive lasso with lasso weights** is much better than every other
  method when the problem is well determined and the signal strong:
  baseline 7.26 against 16.0 for suni2D, 0.05-0.54 against 0.16-2.5 at
  n >= 500 or p <= 500, and 0.05-0.21 against 0.37-1.4 (medians) at
  s <= 50. It is worse than suni2D at low SNR (SNR <= 100, by 14-68%) and
  in the hardest settings (n <= 200, s >= 150, p = 5,000, by 3-6 RPE); the
  two tie at p = 2,000.
- **uniLasso** (with or without LOO) never estimates the negative
  coefficient, so it is far worse whenever that coefficient matters
  (SNR >= 1,000 with s <= 100). It ties the other methods only in the
  saturated settings, where uniLasso with LOO is the best method
  (n <= 200, s >= 200, p = 5,000).

**4. Heavy tails and the s = 10 failure.** At SNR >= 3,000 the mean RPE of
suni2D and lasso is pulled up by a few bad replicates (baseline mean 16.0,
median 10.1). At s = 10 the -2 coefficient's population marginal slope is
only 0.143, so its sample univariate slope is sometimes close to zero. Any
weight 1/|slope|^gamma with gamma >= 1 then effectively excludes that
predictor and the fit misses a large coefficient. This happens to suni2D,
its tau = 0 row and gamma = 1 adalasso_uni in the same handful of
replicates (8 of 100 with RPE between about 175 and 2,300). The medians (suni2D 0.37, lasso 0.25) are the
better summary there. The tuned-gamma adaptive lasso avoids it by choosing
gamma <= 0.25.

**5. Numerical checks.** Across the included files: no method errors, no
incomplete suni2D grids, no solver error codes, and the strict row never
contains a coefficient opposing its univariate sign. One heavy all.q job
lost a worker connection; its eight unfinished replicates were rerun from
scratch, so no result came from a partially finished fit. A few n = 1,000
and n = 2,000 replicates outlived the 6-hour claim limit and were started a
second time by idle workers; both copies fit the same data with the same
seeds. CV picks the last zeta of the grid often in the saturated settings
(n <= 200, s >= 150, p >= 2,000: 75-100% of replicates) and rarely
elsewhere (0-16%). There the
fits are near interpolation, the population RPE is flat in zeta, and every
method's penalty path ends at its boundary as well.

### Tables

In the RPE tables, square brackets give medians. Differences are suni2D minus the comparator, so negative values favour suni2D.

#### SNR sweep

Mean population RPE:

| SNR | reps | suni2D [median] | tau = 0 row | strict row | uniLasso | uniLasso LOO | lasso [median] | adaLasso uni g=1 | adaLasso uni tuned g | adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 100 | 0.107 [0.102] | 0.105 | 0.105 | 0.109 | 0.113 | 0.0992 [0.0945] | 0.106 | 0.107 | 0.180 |
| 10 | 100 | 0.452 [0.449] | 0.452 | 0.445 | 0.458 | 0.463 | 0.436 [0.431] | 0.452 | 0.455 | 0.573 |
| 100 | 100 | 2.06 [2.08] | 2.10 | 2.06 | 2.13 | 2.15 | 2.04 [2.04] | 2.10 | 2.09 | 2.35 |
| 1,000 | 100 | 8.37 [8.42] | 8.87 | 10.7 | 10.7 | 11.1 | 8.21 [8.00] | 8.87 | 8.36 | 8.39 |
| 3,000 | 100 | 12.3 [10.0] | 14.1 | 26.6 | 26.6 | 27.8 | 12.2 [9.74] | 14.1 | 12.8 | 9.20 |
| 10,000 | 100 | 16.0 [10.1] | 19.9 | 79.8 | 80.0 | 84.1 | 15.9 [10.2] | 20.0 | 17.9 | 7.26 |
| 30,000 | 100 | 20.1 [9.80] | 28.3 | 231 | 231 | 244 | 19.8 [10.1] | 28.4 | 26.5 | 7.05 |
| 100,000 | 100 | 33.1 [10.1] | 51.8 | 759 | 758 | 801 | 32.3 [10.1] | 52.1 | 50.6 | 7.38 |

CV tau choice and paired RPE differences, suni2D minus comparator (SE):

| SNR | P(tau=0) | P(interior) | P(strict) | median tau/zeta (interior) | oracle interior | vs tau = 0 row | vs strict row | vs adaLasso uni tuned g | vs lasso | vs adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.02 | 0.19 | 0.79 | 0.45 | 0.00 | +0.00160 (0.00086) | +0.00216 (0.00067) | -0.000489 (0.0017) | +0.00780 (0.0015) | -0.0727 (0.0047) |
| 10 | 0.03 | 0.25 | 0.72 | 1.4 | 0.15 | -0.000476 (0.0026) | +0.00686 (0.0020) | -0.00298 (0.0040) | +0.0162 (0.0032) | -0.122 (0.013) |
| 100 | 0.00 | 0.64 | 0.36 | 2.1 | 0.67 | -0.0361 (0.014) | +0.00482 (0.011) | -0.0220 (0.016) | +0.0268 (0.011) | -0.284 (0.023) |
| 1,000 | 0.01 | 0.96 | 0.03 | 5.0 | 0.99 | -0.494 (0.097) | -2.37 (0.13) | +0.0144 (0.081) | +0.165 (0.063) | -0.0193 (0.10) |
| 3,000 | 0.00 | 1.00 | 0.00 | 6.3 | 0.98 | -1.73 (0.26) | -14.3 (0.41) | -0.486 (0.21) | +0.144 (0.13) | +3.14 (0.34) |
| 10,000 | 0.00 | 1.00 | 0.00 | 8.9 | 1.00 | -3.92 (0.86) | -63.8 (1.4) | -1.94 (1.0) | +0.102 (0.35) | +8.69 (0.61) |
| 30,000 | 0.00 | 1.00 | 0.00 | 11 | 0.98 | -8.22 (2.4) | -211 (4.7) | -6.42 (3.1) | +0.216 (1.0) | +13.0 (1.8) |
| 100,000 | 0.00 | 1.00 | 0.00 | 17 | 0.99 | -18.7 (6.3) | -726 (17) | -17.5 (9.9) | +0.822 (4.2) | +25.7 (7.1) |

#### n sweep

Mean population RPE:

| n | reps | suni2D [median] | tau = 0 row | strict row | uniLasso | uniLasso LOO | lasso [median] | adaLasso uni g=1 | adaLasso uni tuned g | adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 100 | 528 [529] | 528 | 528 | 532 | 490 | 530 [531] | 528 | 509 | 534 |
| 150 | 100 | 393 [392] | 393 | 393 | 400 | 374 | 393 [392] | 393 | 391 | 397 |
| 200 | 100 | 239 [235] | 241 | 239 | 241 | 233 | 239 [236] | 241 | 244 | 243 |
| 300 | 100 | 16.0 [10.1] | 19.9 | 79.8 | 80.0 | 84.1 | 15.9 [10.2] | 20.0 | 17.9 | 7.26 |
| 500 | 100 | 1.22 [1.21] | 1.24 | 21.8 | 21.8 | 22.4 | 1.23 [1.21] | 1.24 | 1.23 | 0.263 |
| 1,000 | 100 | 0.380 [0.378] | 0.382 | 13.6 | 13.6 | 13.6 | 0.384 [0.382] | 0.382 | 0.383 | 0.117 |
| 2,000 | 100 | 0.160 [0.160] | 0.161 | 11.3 | 11.3 | 11.3 | 0.163 [0.163] | 0.161 | 0.158 | 0.0542 |

CV tau choice and paired RPE differences, suni2D minus comparator (SE):

| n | P(tau=0) | P(interior) | P(strict) | median tau/zeta (interior) | oracle interior | vs tau = 0 row | vs strict row | vs adaLasso uni tuned g | vs lasso | vs adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 0.01 | 0.06 | 0.93 | 2.5 | 0.00 | -0.00889 (0.0015) | +0.000857 (0.00046) | +18.7 (3.6) | -1.58 (0.88) | -6.31 (0.98) |
| 150 | 0.00 | 0.13 | 0.87 | 10 | 0.00 | -0.0529 (0.0046) | +0.00559 (0.0035) | +1.60 (2.6) | -0.144 (0.86) | -4.60 (0.90) |
| 200 | 0.03 | 0.24 | 0.73 | 56 | 0.11 | -1.47 (0.34) | +0.181 (0.45) | -4.29 (1.4) | +0.166 (0.55) | -3.31 (0.58) |
| 300 | 0.00 | 1.00 | 0.00 | 8.9 | 1.00 | -3.92 (0.86) | -63.8 (1.4) | -1.94 (1.0) | +0.102 (0.35) | +8.69 (0.61) |
| 500 | 0.03 | 0.97 | 0.00 | 2.2 | 0.91 | -0.0240 (0.0054) | -20.6 (0.17) | -0.0115 (0.0035) | -0.00797 (0.0030) | +0.957 (0.017) |
| 1,000 | 0.02 | 0.98 | 0.00 | 1.1 | 0.90 | -0.00192 (0.00068) | -13.2 (0.047) | -0.00333 (0.00064) | -0.00391 (0.00049) | +0.263 (0.0039) |
| 2,000 | 0.05 | 0.95 | 0.00 | 0.45 | 0.86 | -0.000144 (0.00015) | -11.2 (0.017) | +0.00216 (0.00028) | -0.00246 (0.00013) | +0.106 (0.0014) |

#### p sweep

Mean population RPE:

| p | reps | suni2D [median] | tau = 0 row | strict row | uniLasso | uniLasso LOO | lasso [median] | adaLasso uni g=1 | adaLasso uni tuned g | adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 150 | 100 | 0.739 [0.726] | 0.747 | 17.0 | 17.0 | 19.6 | 0.738 [0.721] | 0.747 | 0.743 | 0.529 |
| 200 | 100 | 0.943 [0.920] | 0.959 | 18.9 | 18.9 | 21.4 | 0.945 [0.917] | 0.959 | 0.948 | 0.532 |
| 300 | 100 | 1.38 [1.34] | 1.42 | 23.1 | 23.2 | 25.6 | 1.38 [1.32] | 1.42 | 1.39 | 0.540 |
| 500 | 100 | 2.49 [2.39] | 2.65 | 32.9 | 32.9 | 35.7 | 2.51 [2.41] | 2.65 | 2.54 | 0.544 |
| 1,000 | 100 | 16.0 [10.1] | 19.9 | 79.8 | 80.0 | 84.1 | 15.9 [10.2] | 20.0 | 17.9 | 7.26 |
| 2,000 | 100 | 160 [157] | 164 | 170 | 171 | 175 | 159 [158] | 164 | 164 | 161 |
| 5,000 | 100 | 292 [290] | 292 | 292 | 293 | 283 | 292 [290] | 292 | 291 | 295 |

CV tau choice and paired RPE differences, suni2D minus comparator (SE):

| p | P(tau=0) | P(interior) | P(strict) | median tau/zeta (interior) | oracle interior | vs tau = 0 row | vs strict row | vs adaLasso uni tuned g | vs lasso | vs adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 150 | 0.01 | 0.99 | 0.00 | 4.0 | 0.91 | -0.00732 (0.0027) | -16.3 (0.13) | -0.00354 (0.0022) | +0.00115 (0.0016) | +0.210 (0.0089) |
| 200 | 0.01 | 0.99 | 0.00 | 3.5 | 0.93 | -0.0160 (0.0035) | -18.0 (0.16) | -0.00515 (0.0033) | -0.00120 (0.0025) | +0.411 (0.014) |
| 300 | 0.01 | 0.99 | 0.00 | 3.2 | 0.97 | -0.0376 (0.0086) | -21.8 (0.25) | -0.0147 (0.0071) | +0.000479 (0.0055) | +0.839 (0.024) |
| 500 | 0.00 | 1.00 | 0.00 | 3.2 | 0.98 | -0.164 (0.022) | -30.4 (0.49) | -0.0528 (0.016) | -0.0158 (0.011) | +1.95 (0.064) |
| 1,000 | 0.00 | 1.00 | 0.00 | 8.9 | 1.00 | -3.92 (0.86) | -63.8 (1.4) | -1.94 (1.0) | +0.102 (0.35) | +8.69 (0.61) |
| 2,000 | 0.04 | 0.71 | 0.25 | 100 | 0.71 | -4.44 (0.92) | -10.4 (1.7) | -3.78 (1.4) | +1.09 (0.87) | -0.589 (0.92) |
| 5,000 | 0.00 | 0.27 | 0.73 | 18 | 0.01 | -0.121 (0.012) | +0.00239 (0.0066) | +0.966 (1.1) | -0.0472 (0.19) | -3.40 (0.22) |

#### s sweep

Mean population RPE:

| s | reps | suni2D [median] | tau = 0 row | strict row | uniLasso | uniLasso LOO | lasso [median] | adaLasso uni g=1 | adaLasso uni tuned g | adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 100 | 119 [0.368] | 127 | 1,420 | 1,410 | 1,410 | 0.256 [0.250] | 127 | 0.259 | 0.0471 |
| 20 | 100 | 0.476 [0.463] | 0.473 | 380 | 381 | 376 | 0.480 [0.478] | 0.473 | 0.473 | 0.0836 |
| 50 | 100 | 1.43 [1.39] | 1.46 | 92.1 | 92.3 | 92.6 | 1.42 [1.38] | 1.47 | 1.44 | 0.213 |
| 100 | 100 | 16.0 [10.1] | 19.9 | 79.8 | 80.0 | 84.1 | 15.9 [10.2] | 20.0 | 17.9 | 7.26 |
| 150 | 100 | 105 [104] | 108 | 106 | 107 | 108 | 105 [104] | 108 | 110 | 108 |
| 200 | 100 | 130 [129] | 130 | 130 | 130 | 123 | 130 [129] | 130 | 130 | 133 |
| 250 | 100 | 139 [139] | 139 | 139 | 139 | 130 | 139 [139] | 139 | 137 | 143 |
| 300 | 100 | 143 [144] | 143 | 143 | 144 | 133 | 144 [144] | 144 | 138 | 147 |

CV tau choice and paired RPE differences, suni2D minus comparator (SE):

| s | P(tau=0) | P(interior) | P(strict) | median tau/zeta (interior) | oracle interior | vs tau = 0 row | vs strict row | vs adaLasso uni tuned g | vs lasso | vs adaLasso lasso |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.90 | 0.09 | 0.01 | 0.00035 | 0.05 | -8.54 (14) | -1,300 (45) | +119 (44) | +119 (44) | +119 (44) |
| 20 | 0.27 | 0.73 | 0.00 | 0.10 | 0.56 | +0.00260 (0.0014) | -380 (1.9) | +0.00265 (0.0023) | -0.00417 (0.0033) | +0.392 (0.011) |
| 50 | 0.03 | 0.97 | 0.00 | 1.4 | 0.92 | -0.0399 (0.0091) | -90.7 (1.2) | -0.0181 (0.0091) | +0.00716 (0.0079) | +1.21 (0.030) |
| 100 | 0.00 | 1.00 | 0.00 | 8.9 | 1.00 | -3.92 (0.86) | -63.8 (1.4) | -1.94 (1.0) | +0.102 (0.35) | +8.69 (0.61) |
| 150 | 0.00 | 0.49 | 0.51 | 180 | 0.42 | -3.25 (0.47) | -1.20 (0.42) | -4.68 (0.80) | +0.141 (0.38) | -2.97 (0.43) |
| 200 | 0.00 | 0.07 | 0.93 | 32 | 0.00 | -0.148 (0.017) | +0.00398 (0.0028) | -0.792 (0.61) | -0.241 (0.12) | -3.64 (0.16) |
| 250 | 0.00 | 0.04 | 0.96 | 14 | 0.00 | -0.0522 (0.0021) | +0.000344 (0.00022) | +2.42 (0.63) | -0.195 (0.15) | -3.76 (0.20) |
| 300 | 0.00 | 0.04 | 0.96 | 5.6 | 0.00 | -0.0257 (0.0012) | +0.000222 (0.00010) | +5.19 (0.76) | -0.385 (0.13) | -3.78 (0.16) |

## Files

| file | purpose |
|---|---|
| `negativity_formal_lib.R` | design, data, methods, evaluation, resumable task runner |
| `negativity_formal_simulation.R` | driver: grid, settings, replicates, workers, output directory |
| `summarize_negativity_formal.R` | audit, method, paired, tau, tau-profile and gamma summaries |
| `analyze_verify.R` | replays CV on subgrids of the verification surfaces |
| `plot_verify.R`, `plot_negativity_formal.R` | figures |
| `tables_negativity_formal.R` | the markdown tables in `results/formal/tables.md` |
| `design_check.R` | population checks of every sweep setting |
| `argon/runjob_negativity.txt`, `argon/submit_formal.sh` | SGE job and submission script |

Reproduce, from this folder:

```sh
Rscript negativity_formal_simulation.R verify baseline 1001:1050 10 results/verify 6 TRUE
Rscript summarize_negativity_formal.R results/verify
Rscript analyze_verify.R results/verify
Rscript plot_verify.R results/verify

Rscript negativity_formal_simulation.R formal all 1:100 20 results/formal 6 TRUE
Rscript summarize_negativity_formal.R results/formal 100
Rscript tables_negativity_formal.R results/formal
Rscript plot_negativity_formal.R results/formal
```

On Argon: `sh argon/submit_formal.sh` from `~/sulnet/linear_negativity_formal`.
