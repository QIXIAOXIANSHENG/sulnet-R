# Sign-Rashomon study: does suni2D fix adalasso_uni's wrong signs within one SE?

## Question

suni2D links adalasso_uni (the tau = 0 row of its grid) and uniLasso (the
tau = Inf row). This study asks:

- Is there a setting in which adalasso_uni estimates wrong signs?
- In that setting, do suni2D models whose CV error is within one SE of the
  better baseline (adalasso_uni or uniLasso, whichever has the lower CV
  error) correct those signs, without much loss in prediction error? This is
  the Rashomon effect.

It also checks that the tau = 0 row reproduces adalasso_uni and that the
tau = Inf row reproduces uniLasso.

## Designs

The designs are Gaussian with block-equicorrelated predictors, so every
fitted model's population prediction error is exact:
RPE = (a^2 + (gamma - beta)' Sigma (gamma - beta)) / sigma^2.

Coefficients are scaled to signal variance one, so sigma^2 = 1 / SNR. Every
design has:

- **Two sign-conflict blocks.** Each has four predictors with rho = 0.5 and
  coefficients 2 * (1, 1, 1, -1). The negative coefficient has a positive
  marginal slope, so its univariate sign is wrong. uniLasso and the
  tau = Inf row cannot give it its true sign.
- **Three collinear blocks.** Each has five predictors with rho = 0.95. Every
  marginal slope in these blocks has the sign of the truth. The coefficients
  depend on the family:
  - **mixS:** (1, .5, .5, .5, .5), weak signals next to a strong one.
  - **mixN:** (1, .5, .5, 0, 0), with two nulls inside each block.
  - **mixD:** mixS plus a block of 15 independent weak signals (coefficient
    0.4 before scaling). Here extra shrinkage has a cost.
  - **mixD_E98:** rho = 0.98 and equal coefficients (1, 1, 1, 1, 1).
- **Independent nulls** for all remaining predictors.

The settings are listed in [sign_rashomon_settings.R](sign_rashomon_settings.R):

- SNR sweeps: mixS SNR 1-20, mixN SNR 2-10, mixD SNR 2-20.
- Dimension variants: mixS with p 100 and 200 and with n 100; mixD with
  n 200.
- A rectangular-grid copy of mixS SNR 5.

The SNR variants of a family share x, the noise draw and the folds, so
comparisons across SNR are paired. Each setting has 200 replicates
(101-300) and 10 folds.

### How the designs were chosen

Replicates 1-24 were used to find the designs. They are not part of the
reported results. The exploration found three things:

1. **adalasso_uni rarely reverses a true sign when the penalty is moderate**,
   for example when p > n. This held in the matched-sensitivity block
   designs, in collinear blocks at n = 100 and p = 200, and at p = 500. The
   lasso shrinks the strong variable of a block, so the residual stays
   correlated with its neighbours in the marginal direction. Reversals need
   the near-least-squares regime: n > p, rho of 0.95 or more, and unequal
   same-sign coefficients.
2. **Small sign-conflict effects let the 1-SE rules drop the conflict
   signals.** Dropping both costs less than one SE, which is why the
   conflict blocks have coefficients 2 * (1, 1, 1, -1).
3. **adalasso_uni's own 1-SE rule (a larger zeta) removes small wrong signs
   about as well as the sign penalty does** (mixS, mixN). This motivated
   mixD, where shrinking more also removes weak true signals.

## Methods

These methods use the same 10 folds:

| method | definition |
|---|---|
| adalasso_uni | glmnet on x_j * abs(b_j), where b_j is the univariate slope. 200 lambdas down to 1e-6. Honest CV: b is refitted in every training fold. CV minimum. |
| uniLasso, uniLasso (LOO) | `uniLasso::cv.uniLasso(loo = FALSE / TRUE)`, lambda.min.ratio 1e-4, lambda.min |
| suni2D | `sulnet::cv.suni2D(method = "zeta_tau", standardize = FALSE, lambda.factor = 1e-4, tau.grid = "negative_threshold", ntau = 20)`. The mixS_snr5_rect setting uses the rectangular grid instead. |
| suni2D + true-sign prior | the same grid, but with `beta` = s_j * abs(cor(x_j, y)) for every predictor and `prior.anchor = "median"`. s_j is the true sign of a signal and the sample marginal sign of a null. |

All glmnet fits use `glmnet.control(fdev = 0, devmax = 1)`. sulnet is the
GitHub commit 3afdd73 (version 0.4.2), installed with `remotes::install_github`
into a private library on Argon and into a scratch library on Windows.

### The true-sign prior

The prior uses the true signs but not the true magnitudes. A prior on every
predictor, with `prior.anchor = "median"`, makes sulnet's prior rescaling
factor kappa / median|p| exactly 1. The first-stage weights are then
s_j * abs(b_j):

- They have the univariate magnitudes, so tau = 0 is still adalasso_uni.
- They are anchored at the true signs, so tau pushes every signal towards
  its true sign.

`cv.suni2D` passes one `beta` to every fold. A short CV loop
(`cv_suni_prior`) therefore recomputes the prior in each training fold and
refits the full-data zeta and tau values there. It then uses sulnet's own
`cv.sunipath`, `getmin2D` and `get1seZT`.

Two checks were run:

- With data signs everywhere, this loop reproduces `cv.suni2D` to 5e-16.
- With true signs, the tau = 0 row agrees with the plain fit to solver
  tolerance.

Sign-only priors (+/-1) on the true signals were not used. They would also
tell suni2D which predictors are signals, and give them the strongest L1
weight, so tau = 0 would no longer be adalasso_uni.

### What is counted

For a fitted model gamma, the following are counted:

- **Reversed signs:** signals with sign(gamma_j) = -sign(beta_j).
- **Twists:** nonzero gamma_j whose sign is opposite to the univariate
  slope b_j, that is theta_j < 0. These are the only coefficients the tau
  penalty acts on.
  - A **good twist** has the true sign. It is typically a sign-conflict
    signal.
  - A **bad twist** has the wrong sign: a reversed signal or a nonzero null.
- **Conflict signals with the true sign**, out of 2.
- **True signals set to zero**, false positives, and **new wrong signs**:
  wrong nonzero signs that are not present in the tau = 0 model.
- **Fate of adalasso_uni's wrong signs.** Each reversed signal is followed
  to the true sign, to 0, or still reversed. Each false positive is followed
  to 0 or not.

### The 1-SE set and the rules

The reference is the better of the tau = 0 row's CV minimum (adalasso_uni)
and the tau = Inf row's CV minimum (uniLasso). Both are computed on the same
folds and with the same loss. The **1-SE set** holds every grid cell whose
CV error is at most the reference error plus its SE (sulnet's
per-observation SE).

For the prior fit, the reference comes from the plain fit's rows. Those are
the real baselines, so the set is defined by the same threshold.

Within the set, the following rules are compared:

| rule | definition |
|---|---|
| suni2D 1-SE rule | sulnet's zeta-tau 1-SE rule (`get1seZT`), anchored at the better baseline instead of the global minimum. Among cells with zeta, and negative threshold zeta + kappa * t, at least the baseline's, it takes the largest share of the way to sign saturation t / tau_sat, then the smallest zeta. With the plain fit it reproduces `get1seZT` exactly (checked in every replicate). |
| suni2D 1/2-SE rule | the same rule with half an SE |
| adalasso_uni 1-SE / 1/2-SE rule | stay on the tau = 0 row and take the largest zeta within the threshold (lambda.1se on the adalasso_uni path). This is the comparison that separates sign correction by tau from sign correction by more shrinkage. |
| best signs in the 1-SE set | the oracle member: fewest bad twists, then most good twists, then lowest RPE. "On the adalasso_uni path" restricts it to the tau = 0 row. It shows what the set contains, not what a data-driven rule can find. |
| CV min | the grid's CV minimum |

## Results

The run finished on Argon on 29 November 2026: 20 settings x 200 replicates, 4,000 in all.
There were no errors and no solver warnings. The full tables are in
[results/tables.md](results/tables.md), and per-setting summaries are in
[results/readme_tables.md](results/readme_tables.md). Every number below is
a mean over 200 replicates; parentheses give Monte Carlo SEs.

One SE of the CV error is large compared with the RPE differences that
matter here. sulnet's per-observation SE is 0.11-0.13 RPE units at n = 200
and about 0.07 at n = 500. In terms of the total prediction MSE
sigma^2 (1 + RPE), the 1-SE rules below cost 4-13% and the 1/2-SE rules
2-7%.

### 1. adalasso_uni gets signs wrong, and uniLasso cannot fit the conflicts

In every design, adalasso_uni produces wrong signs:

- It reverses true signals: 0.15-0.26 per replicate in mixN, 0.3-0.7 in
  mixS and 0.7-1.7 in mixD.
- The share of replicates with at least one reversal is 12-18% in mixN,
  23-39% in mixS and 49-82% in mixD.
- It has 0.7-8 bad twists per replicate.
- The reversed signals are the weak members of the rho = 0.95 blocks.
- These collinear blocks have marginal slopes with the true signs, so the
  univariate anchor is right there and the sign penalty pushes towards the
  truth.

uniLasso, which equals the tau = Inf row:

- never reverses a sign;
- keeps the true negative sign on only 0.00-0.17 of the 2 conflict signals;
- has an RPE 1.3-15 times that of adalasso_uni.

So adalasso_uni is the better baseline in 89-100% of replicates (100% at
SNR 5 and above), and the 1-SE set is defined relative to it.

The reversals disappear when the penalty is moderate:

- In mixS SNR 5 they fall from 0.66 per replicate at p = 50 to 0.22 at
  p = 100 and 0.06 at p = 200.
- None occurred in the exploratory designs with p > n.

### 2. The 1-SE set contains sign-corrected models with adalasso_uni's prediction error

Some member of the 1-SE set has no reversal in 79-100% of the replicates in
which adalasso_uni has one. The member with the best signs keeps both
conflict signs and removes nearly all bad twists. Its RPE depends on the
SNR:

- **SNR 5 or below:** within 0.005 of adalasso_uni's, or lower. In mixS
  SNR 5 it is 0.158 against 0.163. In mixD SNR 5 it is 0.134 against
  0.134, while removing 97% of the reversals.
- **SNR 10-20:** 0.005-0.03 higher.

This is the Rashomon effect: suni2D models exist that predict as well as
adalasso_uni, with the signs corrected.

The data-driven **suni2D 1-SE rule** is the package's `get1seZT`, anchored
at adalasso_uni. It moves to the most sign-constrained model in the set
while keeping zeta as close to adalasso_uni's as possible. It does the
following:

| setting | reversed | bad twists | conflict signs (of 2) | RPE |
|---|---|---|---|---|
| mixS SNR 5 | 0.66 -> 0.06 | 1.92 -> 0.12 | 1.85 | +0.112 (0.005) |
| mixN SNR 5 | 0.19 -> 0.03 | 1.78 -> 0.14 | 1.92 | +0.107 (0.005) |
| mixD SNR 5 | 1.74 -> 0.07 | 5.13 -> 0.09 | 1.99 | +0.065 (0.002) |
| mixD SNR 10 | 1.37 -> 0.10 | 7.31 -> 0.24 | 2.00 | +0.065 (0.003) |

The 1/2-SE rule costs half as much RPE and still removes 60-95% of the
reversals and bad twists.

**The rules fix a wrong sign by zeroing it, not by flipping it.** Of
adalasso_uni's 340 reversals in mixD SNR 5, the suni2D 1-SE rule:

- set 315 to 0;
- gave 12 their true sign;
- left 13 still reversed.

Searching every member of the 1-SE set, some member gives a reversed
signal its true sign in only 0-28% of the replicates that have a reversal. This
follows from the KKT conditions. A coefficient whose fit wants the wrong
sign stops at the boundary 0 once the negative side is penalized; it turns
positive only if the other coefficients move enough. A wrong-signed null is
different: setting it to 0 does give it its true sign.

**At low SNR the 1-SE rules also give up the conflict signals.** At SNR 1-2
they keep 0.13-0.84 of the 2 conflict signs, because keeping them is worth
less than one SE. The best-signs member keeps 1.7-1.9 of them, so this is a
weakness of the rule, not of the set.

### 3. Correcting signs by tau versus by more shrinkage

adalasso_uni's own 1-SE rule stays on the tau = 0 row and moves to a larger
zeta. In mixS and mixN this removes the wrong signs just as well, because
they sit on small coefficients that extra shrinkage removes first:

- Paired differences, suni2D 1-SE rule minus adalasso_uni-path 1-SE rule,
  in mixS SNR 5: RPE +0.009 (0.003), reversals +0.03, bad twists +0.04,
  zeros -0.39, false positives +3.5.
- suni2D keeps a few more weak signals and many more false positives.
- The best-signs member of the 2-D set beats the best one on the tau = 0
  row by at most 0.012 RPE.

The two routes separate once extra shrinkage has a cost. In mixD, the
15 independent weak signals are zeroed by a larger zeta but not by the sign
penalty:

| mixD, suni2D 1-SE minus adalasso_uni-path 1-SE | RPE | reversed | bad twists | signals at 0 | false pos. |
|---|---:|---:|---:|---:|---:|
| SNR 2 | +0.012 (0.002) | +0.05 | +0.02 | **-4.9** | +4.0 |
| SNR 5 | +0.003 (0.003) | -0.05 | -0.18 | **-4.0** | +5.9 |
| SNR 10 | -0.002 (0.003) | -0.14 | -0.85 | -0.7 | +5.2 |
| SNR 20 | +0.004 (0.005) | -0.09 | **-1.56** | +0.1 | +3.6 |
| E98, SNR 5 | +0.006 (0.002) | +0.03 | -0.09 | **-4.5** | +5.2 |

At the same prediction error, the sign-penalty route either keeps 4-5 more
true signals (SNR 2-5 and E98) or removes 0.85-1.6 more wrong signs
(SNR 10-20).

The 2-D set also contains better models than the tau = 0 row does. The
best sign-corrected member has these RPEs:

| setting | 2-D set | tau = 0 row |
|---|---:|---:|
| mixD SNR 5 | 0.134 | 0.155 |
| mixD SNR 10 | 0.156 | 0.181 |
| mixD E98 | 0.121 | 0.128 |

The paired differences are -0.021 (0.002), -0.025 (0.003) and
-0.007 (0.001). The 2-D models also have fewer bad twists and fewer zeroed
signals. Moving zeta alone gives no sign-corrected model with
adalasso_uni's prediction error; moving tau does.

### 4. With the true signs as `beta`, the 1-SE rule dominates adalasso_uni

Give suni2D the true signs with univariate magnitudes. Its 1-SE (and
1/2-SE) rule then picks the fully sign-constrained fit, t / tau_sat = 1, at
the true signs. In all 20 settings this fit has:

- **0 reversals and 0 bad twists**;
- both conflict signs whenever adalasso_uni has them;
- **lower RPE than adalasso_uni**, by 0.001-0.031 (for example 0.151
  against 0.163 in mixS SNR 5, and 0.123 against 0.134 in mixD SNR 5).
  The smallest gain, 0.001, is at p = 200.

The CV minimum of this fit also lands near the sign-constrained end
(t / tau_sat of about 0.85). Its tau = Inf row is a true-sign-constrained
lasso, not uniLasso: its path oracle is 0.04-1.9 RPE units better than
uniLasso's.

### 5. Endpoint check

| | result |
|---|---|
| **tau = 0 row vs adalasso_uni** | Same path, same honest CV, different solvers and grids. With the default grid, the CV-selected RPE agrees within 0.001 in every setting except mixD SNR 20 (0.144 vs 0.137). The mean population distance between the selected fits is 0.006-0.018 RPE units, with 0.2-0.8 sign disagreements per replicate. Path oracles agree within 0.001. Exception: mixD at SNR 10 and 20 (see below). |
| **tau = Inf row vs uniLasso (loo = FALSE)** | Path oracles agree to 0.001 in every setting. The CV-selected RPE agrees within 0.015, except at p = 200 (0.633 vs 0.688). The difference comes from the CV: `cv.uniLasso` reuses the full-data univariate fits in its folds, while suni2D refits them. uniLasso with LOO, which has a different first stage, differs from the tau = Inf row by up to 0.11. |
| **Grid** | The rectangular grid (mixS SNR 5 rect) reproduces the negative-threshold results. Its 1-SE rule gives RPE 0.272 against 0.274, 0.04 against 0.06 reversals, and 0.10 against 0.12 bad twists. |

**mixD at SNR 10-20: the zeta grid was too short.** With the default
`lambda.factor = 1e-4`, the suni2D zeta grid ends earlier than the glmnet
adalasso_uni path, which goes down to 1e-6. In mixD at SNR 10 and 20 the
tau = 0 row's CV minimum is the last zeta in 22% and 37% of replicates. Its
path oracle is 0.125 and 0.134, against adalasso_uni's 0.123 and 0.124.
Elsewhere this happens in at most 2% of replicates.

The settings mixD_snr10_lf6 and mixD_snr20_lf6 refit the same data with
`lambda.factor = 1e-6`. They close the gap:

| | SNR 10 | SNR 20 |
|---|---|---|
| CV-selected RPE (adalasso_uni / tau = 0 row) | 0.1369 / 0.1365 | 0.1375 / 0.1375 |
| population distance | 0.009 | 0.006 |
| path oracle (adalasso_uni / tau = 0 row) | 0.1234 / 0.1235 | 0.1241 / 0.1241 |

Every conclusion above holds on the longer grid. Paired suni2D 1-SE minus
adalasso_uni-path 1-SE:

| | SNR 10 | SNR 20 |
|---|---|---|
| RPE | +0.001 (0.003) | +0.004 (0.006) |
| bad twists | -0.99 | -1.65 |

Best sign-corrected 2-D model minus best tau = 0 model: RPE -0.023 (0.003)
at SNR 10 and -0.016 (0.004) at SNR 20. For high-SNR, n > p problems,
`lambda.factor = 1e-6` should be used.

## Conclusions

- **Where adalasso_uni gets signs wrong.** In n > p designs with highly
  collinear (rho >= 0.95) blocks of unequal same-sign effects, adalasso_uni
  reverses weak true signals and fits wrong-signed coefficients. Adding
  marginal-sign conflicts makes uniLasso pay for its sign constraint: it
  zeroes the conflict signals, and its RPE is 1.3-15 times larger.
- **What the 1-SE set contains.** Relative to adalasso_uni, the 1-SE set of
  the suni2D grid contains models that remove almost all of adalasso_uni's
  reversed and wrong-signed coefficients and keep the true conflict signs.
  At SNR 5 or below they do this at adalasso_uni's prediction error.
- **What the practical rules do.** The anchored 1-SE rule removes 70-98% of
  the reversals and bad twists (85-98% at SNR 5-10). It costs +0.04 to
  +0.18 RPE (+0.065 to +0.11 in the SNR 5 base settings), which is 4-13% of
  the total prediction MSE. The 1/2-SE rule costs about half as much.
- **"Corrected" means set to 0.** Reversed signals are almost never flipped
  to the true sign by the sign penalty; they go to 0. Wrong-signed nulls go
  to 0, which is their true sign.
- **Low SNR.** At SNR 2 and below, the 1-SE rules also give up the conflict
  signals.
- **The sign penalty versus more shrinkage.** The two routes are equivalent
  when the wrong signs sit on small coefficients (mixS, mixN). When extra
  shrinkage costs true signals (mixD), the 2-D set contains sign-corrected
  models with lower RPE than any on the adalasso_uni path. The suni2D 1-SE
  rule then keeps 4-5 more true signals, or removes 0.85-1.6 more wrong
  signs, at the same RPE. It also keeps 3-6 more false positives in every
  design.
- **With the true signs as `beta` (magnitudes still univariate).** The 1-SE
  rule picks the fully sign-constrained fit. It has no wrong signs at all and
  a lower RPE than adalasso_uni in every setting.

## Follow-up

[followup/README.md](followup/README.md) reruns the same replicates to answer
three questions:

- **A longer zeta grid (down to 1e-6 zeta_max).** It changes the results
  only where the default grid was too short (mixD at SNR 10-20). There it
  lowers the RPE slightly, by up to 0.007, but adds a few wrong signs.
- **Sign paths over the whole grid.** Some reversed coefficients do cross to
  their true sign: 0-43% along tau at adalasso_uni's zeta, and 2-59%
  anywhere on the grid. Where the CV error is good, the true-signed values
  are tiny. Inside the 1-SE set, only 0-8% reach a quarter of their true
  size.
- **`prior.anchor = "max"`.** With a prior on every predictor, it gives the
  same results as `"median"` on average. With `beta` = the true signs and 0
  on the nulls, `"max"` is far better than `"median"`, mostly because the
  zeros reveal the support.

[semisynth/README.md](semisynth/README.md) repeats the question with the
correlation matrices of 74 real datasets and random or data-derived
coefficients:

- **Screen of 3,372 designs.** Sparse truths almost never make adalasso_uni
  reverse a sign. Dense truths do, more often at large VIFs, but mostly for
  coefficients the data cannot sign.
- **Pilot of 16 designs.** It reproduces the main study.
- **Economics and finance correlation matrices.** On those (equity premium,
  Boston housing, PC prices), suni2D's 1-SE model has fewer wrong signs
  *and* a lower error than adalasso_uni's own 1-SE model. The block designs
  could not separate these two in mixS and mixN.

The real datasets with sign priors are in `inst/sign_prior_data`.

## Files

| file | contents |
|---|---|
| [sign_rashomon_lib.R](sign_rashomon_lib.R) | designs, baselines, `cv_suni_prior`, the 1-SE-set analysis, one replicate (`run_rep`) |
| [sign_rashomon_settings.R](sign_rashomon_settings.R) | the 20 settings; formal replicates 101-300 |
| [run_sign_rashomon.R](run_sign_rashomon.R) | resumable driver with lock-directory claims: `Rscript run_sign_rashomon.R <settings or all> <reps> <ncores> <out_dir>` |
| [argon/runjob_sign_rashomon.txt](argon/runjob_sign_rashomon.txt) | SGE job script (UI queue, 40 slots) |
| [summarize_sign_rashomon.R](summarize_sign_rashomon.R) | writes `results/tables.md` and the CSV summaries |
| [readme_tables.R](readme_tables.R) | per-setting tables, written to `results/readme_tables.md` |
| [plot_sign_rashomon.R](plot_sign_rashomon.R) | the figures in `results/figures` |
| `results/summary_long.csv` | mean and SE for every setting x method x metric |
| `results/replicate_metrics.csv` | one row per replicate x method |
| `results/paired_vs_adalasso_path.csv`, `rashomon_set.csv`, `sign_fate.csv`, `endpoint_check.csv` | the tables above |
| `results/figures/fig_mixS_snr`, `fig_mixN_snr`, `fig_mixD_snr` (.pdf, .png) | SNR sweeps: RPE, reversals, bad twists, conflict signs, zeroed signals, false positives |
| `results/figures/fig_example_grid` (.pdf, .png) | one replicate's grid: bad twists and conflict signs in every cell, the 1-SE set, and the selected cells |

The 4,000 per-replicate files are about 550 MB, with full CV and metric grids
for both suni2D fits. They stay on Argon in
`/old_Users/zchen190/sulnet/sign_rashomon/results/reps` and are not copied
into the repository. The R package version, the sulnet commit and the node
are stored in each file.

The Argon jobs were 6821052, 6821053, 6821064, 6821121 and 6821123
(29 November 2026). The first submission was stopped and rerun after the
adalasso_uni-path rules were added. On Argon the study used R 4.2.2 and
glmnet 5.2; on Windows, R 4.5.0 and glmnet 4.1-10. All runs used
uniLasso 2.11 and sulnet 0.4.2 (3afdd73). A replicate run on both platforms
gave the same results to the printed precision.
