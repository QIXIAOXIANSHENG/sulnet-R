# Search for useful interior negativity penalties

This is a local, resumable Gaussian pilot that looks for settings where
`suni2D(method = "zeta_tau", standardize = FALSE)` improves on both endpoints
of its negativity-penalty path:

- `adalasso_uni`, the adaptive lasso using univariate-slope weights and honest
  outer cross-validation;
- `uniLasso` without LOO, the strict marginal-sign endpoint.

The search does not modify `linear_matched_sensitivity` or use Argon. It uses
the same 10-fold assignments, CV-minimum choices, penalty-path lengths, and
adaptive-lasso implementation as that study. Prediction error is evaluated
from the known population covariance rather than a finite test set.

Two design families are included. `zou` is the exact four-variable covariance
and coefficient setting supplied by the user, with nearby sample-size and
signal variants. `hybrid` uses equicorrelated blocks containing aligned active
variables, correlated null variables, and one or more deliberately
marginal-sign-conflicted active coefficients. The hybrid is intended to make
an interior penalty meaningful: it can retain a sufficiently strong genuine
sign reversal while discouraging smaller, noisy reversals among correlated
nulls.

The later `dense` candidates are model-4-like equicorrelated designs. All
predictors, including the nulls, inherit a stable positive marginal slope from
29 positive active coefficients; one or two active coefficients are negative
but retain positive marginal slopes. These candidates concentrate the search
on the regime where the completed linear tables showed a non-negligible
negativity-penalty effect.

Run from the package root. For example:

```sh
Rscript inst/simulation/linear_negativity_search/negativity_penalty_search.R screen 1:6 8
Rscript inst/simulation/linear_negativity_search/negativity_penalty_search.R confirm 101:130 8 hybrid_a10_c1_m2_n150_p200_snr3
```

The fourth argument is optional and accepts comma-separated candidate ids.
Each candidate-replicate is saved separately under `results/<phase>/reps`, so
interrupted runs resume. The summaries report method means, paired suni2D
minus endpoint differences, selection win rates, and selected-tau diagnostics.

## Confirmed setting

The cleanest successful setting is a one-sign-flip version of linear model 4:

- `n = 300`, `p = 1000`, and equicorrelation `rho = 0.5` across all predictors;
- raw coefficients `(1, ..., 1, -1, 0, ..., 0)`, with 29 positive active
  coefficients, one negative active coefficient, and 970 nulls;
- divide the raw coefficient vector by `sqrt(407)`, its population signal
  standard deviation, and use `sigma = 0.01` (population SNR 10,000);
- draw a new design, response, and shared 10-fold assignment in every
  replicate; evaluate prediction error using the known covariance matrix.

The core data generator is:

```r
n <- 300
p <- 1000
rho <- 0.5
beta_raw <- c(rep(1, 29), -1, rep(0, p - 30))
signal_var <- (1 - rho) * sum(beta_raw^2) + rho * sum(beta_raw)^2
beta_true <- beta_raw / sqrt(signal_var)  # signal_var is 407 before scaling
shared <- tcrossprod(rnorm(n), rep(1, p))
x <- sqrt(rho) * shared + sqrt(1 - rho) * matrix(rnorm(n * p), n, p)
y <- drop(x %*% beta_true) + rnorm(n, sd = 0.01)
```

All population marginal slopes are positive. After scaling, they are about
0.719 for each positive signal, 0.669 for the negative signal, and 0.694 for
each null. Thus the one negative coefficient is a genuine marginal-sign
conflict, while the other 999 sign priors point positive. SNR 10,000 is close
to the effective SNR of linear model 4 (30 `U(0,1)` signals, equicorrelation
0.5, and `sigma = 0.1`).

Thirty fresh replicates (seeds 101--130) gave:

| method | population RPE | relative coefficient SSE | false positives | TPR | conflicted coefficient recovered |
|---|---:|---:|---:|---:|---:|
| suni2D | 0.7489 (0.0338) | 0.002006 (0.000092) | 107.0 (5.1) | 1.000 | 1.000 |
| adalasso_uni | 0.7946 (0.0374) | 0.002124 (0.000102) | 134.8 (7.2) | 1.000 | 1.000 |
| uniLasso, non-LOO | 20.7581 (0.3932) | 0.055916 (0.001079) | 67.1 (2.6) | 0.967 | 0.000 |

Entries are means with Monte Carlo standard errors in parentheses. The paired
suni2D-minus-adalasso_uni RPE difference was -0.04576 (SE 0.00770, 95% CI
[-0.06151, -0.03000]); suni2D won 29 of 30 paired replicates. It also selected
27.8 fewer false positives on average and reduced relative coefficient SSE by
0.0001176. Against non-LOO uniLasso, the paired RPE difference was -20.009;
suni2D recovered the conflicted coefficient in all 30 replicates, whereas
uniLasso recovered it in none.

The selected penalty was not collapsing to either endpoint. The mean selected
negative-to-positive threshold ratio was 2.18 (SE 0.31); the strongest tau was
never selected. suni2D retained the one true opposing-sign coefficient in all
replicates while reducing null coefficients that opposed their marginal signs
from 31.0 under adalasso_uni to 15.0.

The full audit is in `results/magnitude_confirm`: exactly 30 files per setting,
no duplicate seeds, method errors, fit warnings, or incomplete grid cells. To
reproduce the successful confirmation locally:

```sh
Rscript inst/simulation/linear_negativity_search/negativity_penalty_search.R \
  magnitude_confirm 101:130 8 \
  dense_a30_c1_m1_n300_p1000_snr10000
```

## Other checks

The same dense construction with a `-2` conflicted coefficient also confirmed
at two scales. At `n = 200`, `p = 500`, SNR 1,000, mean RPE was 1.2114 for
suni2D, 1.2402 for adalasso_uni, and 11.2791 for non-LOO uniLasso (paired
suni2D-minus-adalasso_uni difference -0.02886, SE 0.00949). At `n = 300`,
`p = 1000`, SNR 10,000, the corresponding values were 0.7623, 0.7918, and
85.8663 (paired difference -0.02944, SE 0.00679).

The user's exact four-variable Zou-style setting did not yield an interior
advantage: it usually selected the strict end of the path. Adding independent
nulls or using the first hybrid block candidates produced favorable
six-replicate screens that did not hold up against adalasso_uni on 30 fresh
replicates. The dense equicorrelation and model-4-level SNR are the important
ingredients in the confirmed example.

## Thirty-replicate one-factor sensitivity check

`negativity_sensitivity_30.R` changes one quantity at a time around
`n = 300`, `p = 1000`, SNR 10,000, and support `s = 30`. For every support
size, the raw coefficients are `s - 1` copies of `+1`, one `-1`, and zeros,
then rescaled to population signal variance one. The 30 fresh replicates
(seeds 301--330) are prefix-paired across sample size and dimension and share
noise and folds wherever their dimensions agree.

| sweep | value | suni2D RPE | adalasso_uni RPE | non-LOO uniLasso RPE | paired suni2D - ada (SE) |
|---|---:|---:|---:|---:|---:|
| SNR | 100 | 0.636 | **0.626** | 0.748 | +0.0099 (0.0030) |
| SNR | 1,000 | **0.636** | 0.641 | 2.460 | -0.0049 (0.0024) |
| SNR | 10,000 | **0.652** | 0.678 | 19.801 | -0.0261 (0.0042) |
| n | 150 | **14.260** | 25.007 | 64.088 | -10.747 (3.140) |
| n | 300 | **0.652** | 0.678 | 19.801 | -0.0261 (0.0042) |
| n | 600 | **0.240** | 0.242 | 15.148 | -0.0017 (0.0008) |
| p | 200 | **0.325** | 0.329 | 16.192 | -0.0032 (0.0019) |
| p | 500 | **0.491** | 0.501 | 17.986 | -0.0097 (0.0025) |
| p | 1,000 | **0.652** | 0.678 | 19.801 | -0.0261 (0.0042) |
| p | 2,000 | **0.945** | 1.030 | 22.517 | -0.0849 (0.0129) |
| s | 10 | 0.237 | **0.235** | 165.528 | +0.0019 (0.0013) |
| s | 30 | **0.652** | 0.678 | 19.801 | -0.0261 (0.0042) |
| s | 60 | **2.238** | 2.831 | 9.598 | -0.5934 (0.0583) |
| s | 100 | **26.550** | 31.845 | 32.012 | -5.2953 (0.6477) |

The negativity penalty is therefore not uniformly beneficial. At SNR 100 it
slightly but significantly hurts relative to adalasso_uni. Its advantage
appears by SNR 1,000 and grows at model-4-level SNR. It also grows with `p` and
with more severe undersampling; with `n = 600`, suni2D and adalasso_uni are
nearly tied. This is consistent with the extra penalty being most useful when
there are many noisy directions whose signs need regularization.

The support sweep gives a particularly useful extension. At `s = 10`, CV
mostly removes the extra penalty and suni2D matches adalasso_uni. At `s = 60`,
suni2D retains all 60 signals and the conflicted coefficient in every
replicate, while reducing mean false positives from 324.0 to 178.7 and mean
RPE from 2.831 to 2.238. At `s = 100`, suni2D still has the lowest RPE, but all
three methods become unstable: suni2D recovers the conflicted coefficient in
only 20 of 30 replicates and its selected penalty ratio is highly variable.
Thus `s = 60`, rather than `s = 100`, is the cleaner enlarged-support setting.

All 11 settings have exactly 30 results, with no duplicate seeds, method
errors, fit warnings, or incomplete suni2D grids. The compact results are in
`results/sensitivity_30/one_factor_rpe_summary.csv`; method, paired, and tau
views are saved beside it. The run was local only and did not touch Argon.

## Endpoint-augmented sensitivity check

`negativity_sensitivity_tau_endpoints_30.R` repeats the one-factor scan with
the endpoints placed directly on the suni2D tuning surface. It keeps the 100
automatic zeta values and 20 automatic tau values, then adds exact `tau = 0`
and `tau = 10000 * max(tau_auto)`. Thus every fit evaluates a 100 by 22 grid.
In addition to the globally selected suni2D fit, the script saves the
best-zeta fit within each added endpoint row. This makes it possible to ask
whether tuning tau improves over the same fitted path at `tau = 0`, without
confounding that comparison with different solvers or penalty grids.

Thirty fresh replicates (seeds 401--430) gave the following population-RPE
comparison. `P(tau=0)` and `P(interior)` are CV selection frequencies;
`suni - tau0` is paired, so a negative value favors the negativity penalty.

| changed quantity | value | suni2D RPE | exact-tau0 RPE | P(tau=0) | P(interior) | suni - tau0 (SE) |
|---|---:|---:|---:|---:|---:|---:|
| SNR | 100 | 0.6995 | 0.6944 | 0.300 | 0.700 | +0.0051 (0.0027) |
| SNR | 1,000 | 0.6998 | 0.6959 | 0.333 | 0.667 | +0.0039 (0.0022) |
| SNR | 10,000 | 0.7240 | 0.7218 | 0.367 | 0.633 | +0.0021 (0.0024) |
| n | 150 | 15.1479 | 13.0981 | 0.233 | 0.733 | +2.0497 (1.3327) |
| n | 300 | 0.7240 | 0.7218 | 0.367 | 0.633 | +0.0021 (0.0024) |
| n | 600 | 0.2687 | 0.2682 | 0.467 | 0.533 | +0.0005 (0.0006) |
| p | 200 | 0.3504 | 0.3500 | 0.333 | 0.667 | +0.0004 (0.0012) |
| p | 500 | 0.5369 | 0.5367 | 0.500 | 0.500 | +0.0002 (0.0011) |
| p | 1,000 | 0.7240 | 0.7218 | 0.367 | 0.633 | +0.0021 (0.0024) |
| p | 2,000 | 1.0163 | 1.0158 | 0.233 | 0.767 | +0.0005 (0.0023) |
| s | 10 | 0.2154 | 0.2151 | 0.867 | 0.133 | +0.0004 (0.0004) |
| s | 30 | 0.7240 | 0.7218 | 0.367 | 0.633 | +0.0021 (0.0024) |
| s | 60 | 2.2955 | 2.3017 | 0.333 | 0.667 | -0.0062 (0.0052) |
| s | 100 | **27.4388** | 27.9545 | 0.033 | 0.933 | **-0.5156 (0.1865)** |

The direct endpoint comparison changes the interpretation of the earlier
results. In most settings CV often selects an interior tau, but its population
RPE is indistinguishable from, or slightly worse than, the exact-zero row.
The clean evidence that the additional penalty itself helps is at `s = 100`:
the paired difference has an approximate 95% interval `[-0.881, -0.150]`.
Here suni2D also beats the separately fitted `adalasso_uni` by 4.354 (SE
0.470) and non-LOO `uniLasso` by 4.258 (SE 0.483). The `s = 60` result points
in the same direction but is not resolved by 30 replicates.

The large-tau row was selected only once at `n = 150` and once at `s = 100`.
Across all 330 replicates, every one of its fitted zeta-path coefficients
obeyed the marginal-sign constraint. This validates it as a finite strict-end
approximation. It is not numerically identical to the separate non-LOO
uniLasso fit, just as the exact-zero row is not identical to the separate
adaptive-lasso fit: those benchmark implementations use different tuning
grids and solvers. The within-suni comparisons are therefore the relevant
ones for isolating the effect of tau.

The endpoint run is fully local and resumable:

```sh
Rscript inst/simulation/linear_negativity_search/negativity_sensitivity_tau_endpoints_30.R \
  401:430 8
```

All 11 settings have 30 complete results and no method errors, warnings, or
incomplete grid cells. The main files are
`results/sensitivity_tau_endpoints_30/one_factor_rpe_summary.csv`,
`endpoint_linkage_summary.csv`, `endpoint_coefficient_linkage.csv`,
`one_factor_tau_summary.csv`, and `audit_summary.csv`.

## Three-tau same-seed endpoint audit

`negativity_sensitivity_tau3_seed301_30.R` uses the same seeds 301--330 as
the original one-factor sensitivity table. Its tau grid has only three rows:
exact zero, the log midpoint of the automatic tau range, and
`10000 * tau_auto_max`. The zeta grid remains the original 100-value suni2D
grid. It also fits adaptive lasso and non-LOO uniLasso both in their original
forms and after forcing them onto the suni zeta grid.

The same-seed comparison confirms that `tau = 0` should not be read as
numerically identical to the `adalasso_uni` row in the earlier table:

| setting | exact-tau0 RPE | adalasso_uni RPE | difference | large-tau RPE | non-LOO uniLasso RPE | difference |
|---|---:|---:|---:|---:|---:|---:|
| baseline (`n=300,p=1000,s=30`) | 0.6521 | 0.6780 | -0.0260 | 19.9763 | 19.8009 | +0.1754 |
| `n=150` | 12.9098 | 25.0072 | -12.0975 | 60.8215 | 64.0882 | -3.2667 |
| `s=60` | 2.2533 | 2.8313 | -0.5780 | 9.7757 | 9.5978 | +0.1779 |
| `s=100` | 26.8871 | 31.8451 | -4.9581 | 28.8335 | 32.0122 | -3.1787 |

For ordinary settings the two weak endpoints are close, but they are not
close in RPE for `n=150`, `s=60`, or `s=100`. Using the exact same penalty
grid does not remove the discrepancy; for example, at `n=150` the common-grid
adaptive-lasso RPE is 26.8811. The source is numerical path convergence in
the very correlated, high-dimensional problem, not a different population or
seed. RPE divides prediction error by `sigma^2 = 0.0001`, so small numerical
coefficient differences are magnified by a factor of 10,000.

At the level of the mathematical optimization problem the connection is
correct. A fixed-penalty audit for `n=150`, seed 301, refits both solvers with
convergence tolerance `1e-12`. At `tau = 0`, the maximum coefficient
difference is `9.93e-7`, with RPE 3.73305 for suni and 3.73285 for adaptive
lasso. At the large-tau endpoint it is `7.79e-7`, with RPE 37.2726 versus
37.2720 for nonnegative uniLasso. Thus:

- exact `tau = 0` is the adaptive-lasso *objective* on the univariate-scaled
  design;
- very large tau is the nonnegative/uniLasso *objective*;
- the default CV-path implementations are not interchangeable numerical
  estimators in these extreme settings.

The earlier label "exact-tau0 endpoint" referred to the first statement, not
to equality with the separately fitted `adalasso_uni` benchmark. Any claim
about the benefit of the negativity penalty should therefore use the
within-suni comparison against the tau-zero row, while claims comparing named
software methods should retain the standalone rows.

The results are under `results/sensitivity_tau3_seed301_30`. All 330 fits are
complete, with no method errors, fit warnings, or incomplete grid cells. The
endpoint comparisons are in `endpoint_linkage_summary.csv`; the tightened
fixed-penalty check is in `tight_fixed_lambda_audit.csv`.

## Tight-solver search with an exact tau-zero row

`negativity_tight_search.R` repeats the search with numerical endpoint
agreement built into the design. Both the native suni solver and every
`glmnet`/uniLasso path use convergence tolerance `1e-12` and a pass limit of
`1e8`. The suni grid has 100 zeta values, ten automatic positive tau values,
and exact `tau = 0`. Every replicate also fits a tight adaptive lasso on the
identical suni zeta grid. A candidate is ranked against three comparators:
its own exact-zero row, tight standalone `adalasso_uni`, and tight non-LOO
uniLasso.

The confirmed setting is:

- `n = 300`, `p = 1000`, and equicorrelation `rho = 0.3`;
- 100 active coefficients: 99 copies of `+1` and one `-2`, followed by 900
  zeros;
- rescale the coefficient vector to population signal variance one;
- use `sigma = 0.01`, giving population SNR 10,000.

Before scaling, the signal variance is
`0.7 * 103 + 0.3 * 97^2 = 2894.8`. All population marginal slopes remain
positive: the raw marginal effects are 29.8 for each positive signal, 27.7
for the negative signal, and 29.1 for each null. The negative coefficient is
therefore a genuine marginal-sign conflict, while the negativity penalty has
many null directions on which it can suppress spurious sign reversals.

Thirty fresh confirmation replicates (seeds 101--130) gave:

| method | population RPE | relative coefficient SSE | false positives | conflicted coefficient recovered |
|---|---:|---:|---:|---:|
| tuned suni2D | **17.360 (2.733)** | **0.0692 (0.0109)** | **180.0 (1.8)** | 1.000 |
| exact suni `tau=0` | 23.024 (3.941) | 0.0910 (0.0155) | 191.6 (2.3) | 1.000 |
| tight `adalasso_uni` | 23.076 (3.902) | 0.0912 (0.0154) | 242.8 (11.2) | 1.000 |
| tight same-grid adaptive lasso | 23.129 (3.939) | 0.0914 (0.0155) | 190.3 (2.4) | 1.000 |
| tight non-LOO uniLasso | 85.433 (3.358) | 0.3398 (0.0133) | 157.9 (2.2) | 0.000 |

Entries are means with Monte Carlo standard errors in parentheses. The paired
suni-minus-exact-zero RPE difference is -5.665 (SE 1.817), with 24/30 wins;
the approximate 95% interval is [-9.380, -1.950]. The corresponding
differences are -5.717 (SE 1.769) against tight standalone adaptive lasso
and -68.074 (SE 2.379) against tight non-LOO uniLasso. Relative to exact
tau zero, tuned suni reduces relative coefficient SSE by 0.0218, false
positives by 11.5, and opposing-sign null coefficients by 8.0 on average,
without losing the true conflicted signal.

CV selects exact tau zero in 2/30 replicates, an interior tau in 28/30, and
the strongest automatic tau in none. The selected negative-to-positive
penalty ratio averages 2.82 (SE 0.18), and the conflicted coefficient is
retained in all 30 replicates. Thus the gain is not produced by returning to
adaptive lasso or by imposing the strict uniLasso sign constraint.

The endpoint control also behaves as required. Exact-zero suni has RPE 23.024
versus 23.129 for tight same-grid adaptive lasso; their paired difference is
-0.105 (SE 0.082). The mean maximum coefficient discrepancy is `2.06e-4`,
and the selected-penalty ratio averages 0.971. This small numerical endpoint
difference is far below the 5.665-RPE gain from tuning the negativity penalty.

All 30 confirmation files are complete, with no method errors, fit warnings,
or incomplete grid cells. Results are in `results/tight_confirm`, especially
`tight_pairwise_summary.csv`, `tight_candidate_rank.csv`,
`method_summary.csv`, `tau_summary.csv`, and `audit_summary.csv`. The run was
local only and did not touch Argon.

## Verification with a wide tau grid and tuned adaptive lasso

The tight-solver setting above (n = 300, p = 1000, rho = 0.3, 99 copies of
+1 and one -2, SNR 10,000) was rechecked in
`inst/simulation/linear_negativity_formal`. That run used 50 fresh
replicates, tight solvers, zeta down to 1e-7 zeta_max (141 values), and
tau = 0 plus 41 values from 1e-7 to 1e3 zeta_max. The automatic grid used
above stops zeta at 1e-4 zeta_max, where CV often chose the last value, and
has no tau between 1e-4 zeta_max and 0.

- The negativity penalty is genuinely active. CV chose an interior,
  binding tau in all 50 replicates (median tau/zeta 11.9). The best
  population RPE on the grid was interior in all 50 as well. suni2D beat
  its own tau = 0 row by 5.12 RPE (SE 2.06; 17.15 against 22.28), and it
  beat the sign-constrained row and uniLasso by about 66.
- The gain over `adalasso_uni` comes mostly from its fixed exponent
  gamma = 1. With gamma chosen by CV, the adaptive lasso reaches 18.05
  (difference -0.90, SE 1.69). Plain lasso ties suni2D (17.07). The
  adaptive lasso with lasso weights is clearly best (7.80).

The same folder holds the formal 100-replicate sweeps of SNR, n, p and s
around this setting, with every method.
