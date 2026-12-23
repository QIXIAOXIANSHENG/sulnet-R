# Sign-prior robustness: suni2D with wrong, partial or irrelevant sign priors

What happens to suni2D when the sign prior it is given is wrong, only
partly right, or covers predictors that do not matter? This study checks
two things:

1. whether the zeta-tau grid still contains penalties whose prediction
   error is acceptable, i.e. within one SE of the worst baseline;
2. how the signs behave along the grid for each kind of prior.

Run on Argon on 30 November 2026:

- 6 settings x 200 replicates, each with 28 suni2D fits and 4 baselines;
- 10 jobs, about 25 minutes of wall time;
- sulnet 0.4.2 (GitHub 3afdd73), R 4.2.2;
- no fit failed or raised a warning.

## Terms used in this README

Most names below were made up for this study. They are not arguments or
outputs of sulnet. The package terms used as they are in sulnet are:

- `zeta_tau`, `beta`, `prior.anchor`, `sign.penalty`;
- `tau.grid = "negative_threshold"`, `tau.sat`;
- `cv.min`, `cv.1se`.

### Predictors and settings

| term | meaning |
|---|---|
| signal | a predictor whose true coefficient is nonzero |
| null | a predictor whose true coefficient is 0 |
| `m1`, `m1_snr1` (tables: m1 SNR 51, m1 SNR 1) | linear_tuned model 1 at two noise levels |
| `m6`, `m6_snr10` (tables: m6 SNR 3, m6 SNR 10) | linear_tuned model 6, the sign-conflict design, at two noise levels |
| `boston`, `cps` | the real BostonHousing2 and CPS1985 predictor rows, with a simulated response |
| conflict members | in m6, the three signals with true coefficient -1. Each has a positive univariate slope, so its marginal sign is wrong. |
| RPE | relative prediction error: the test mean squared distance to the true mean, divided by sigma^2. 0 is the truth. |

The settings are described fully in [Settings](#settings).

### Interfaces: how the prior is passed to suni2D

"Interface" means the way a prior sign vector s is turned into the `beta`
argument. Here s_j = +1 or -1 means the prior gives predictor j that sign,
and s_j = 0 means it says nothing about j.

| term | meaning |
|---|---|
| sign-only interface (`sign`) | `beta_j` = s_j abs(r_j), with r_j = cor(x_j, y) on the training data, or `beta_j` = r_j when s_j = 0. Passed with `prior.anchor = "median"` and recomputed in every CV fold. The prior changes only the signs. The weights stay the univariate ones, so the tau = 0 column equals adalasso_uni. |
| package default (`max`) | `beta` = s itself, with the default `prior.anchor = "max"`. Every signed predictor gets the largest univariate weight, so the prior also says "this predictor matters". |
| `max_sp` | `max` plus `sign.penalty = "prior"`, so tau acts only on the signed predictors. It is not run when every predictor is signed, because there it equals `max`. |
| plain suni2D (`none`) | suni2D with no prior |

The exact calls are in [Three ways to give the prior](#three-ways-to-give-the-prior).

### Sign-prior inputs (scenarios)

Each replicate draws its own random subsets and null signs. All scenarios of
a replicate share them, so the scenarios are paired. "Random sign" means +1
or -1 with probability 1/2 each.

| scenario | signs given on the signals | signs given on the nulls |
|---|---|---|
| `none` | none (plain suni2D) | none |
| `true` | the true sign on every signal | none |
| `half` | the true sign on a random half (rounded up) of the signals; nothing on the rest | none |
| `flip25` | every signal; a random 25% of them (rounded) get the wrong sign | none |
| `flip50` | every signal; a random 50% of them (rounded) get the wrong sign | none |
| `flipall` | the wrong sign on every signal | none |
| `true_noise` | the true sign on every signal | a random sign on every null |
| `noise` | none | a random sign on every null |
| `random` | a random sign on every signal, unrelated to the truth | a random sign on every null |
| `flipall_noise` | the wrong sign on every signal | a random sign on every null |
| `mix` | the `half` signals, with a random third of them flipped; nothing on the rest | a random sign on as many randomly chosen nulls as there are signals: a careless analyst |

The "wrong-sign scenarios" are `flip25`, `flip50`, `flipall`, `random`,
`flipall_noise` and `mix`.

### Baselines and the threshold

| term | meaning |
|---|---|
| adalasso_uni | adaptive lasso with the univariate slopes as weights. Its CV is honest: the weights are recomputed in every training fold. |
| uniLasso, uniLasso_loo | the uniLasso method without and with leave-one-out first-stage fits |
| lasso | glmnet lasso, for reference only |
| true-prior fits | suni2D with the `true` scenario through the `sign` and `max` interfaces, at cv.min |
| worst baseline | of adalasso_uni, uniLasso, uniLasso_loo, plain suni2D (cv.min) and the true-prior fits, the one with the largest mean RPE in that setting |
| T | the worst baseline's mean RPE + its Monte Carlo SE (SD / sqrt(200)). An RPE at most T is called **acceptable**. |
| paired difference to adalasso_uni (`d_ada`) | the mean over replicates of (fit RPE - adalasso_uni RPE) in the same replicate |

### The penalty grid

| term | meaning |
|---|---|
| tau position | the index 0-19 along tau within one zeta row: 0 = tau 0 (no sign penalty), 19 = tau Inf (the hard sign constraint). The positions in between are the package's negative-threshold grid. |
| row | all tau positions at one zeta value |
| tau = 0 column | the cells at tau position 0, one per zeta value |
| saturation fraction | t_eff / `tau.sat`, with t_eff = min(tau, `tau.sat`): how far along the way to the sign-constrained fit a cell is (0 = no sign penalty, 1 = fully constrained) |
| grid position | a (zeta index, tau position) pair, kept fixed across replicates and averaged over them. It is a relative penalty, not a penalty value. |
| best position | the grid position with the smallest mean RPE |
| share | the fraction of grid positions whose mean RPE is acceptable (at most T) |
| strongest tau | the largest tau position where some zeta value still gives an acceptable mean RPE |
| oracle | the best cell of the grid in a single replicate, picked with the test RPE (not available in practice) |
| acceptable region | the set of grid positions with acceptable mean RPE |
| safety net | the tau = 0 column, which does not depend on the prior's signs (see [Why tau = 0 is a safety net](#why-tau--0-is-a-safety-net)) |

### Sign behaviour

| term | meaning |
|---|---|
| wrongly signed signal | a signal that the prior gives the wrong sign |
| keeps the true sign / at 0 / takes (follows) the prior's sign | the fitted coefficient of a wrongly signed signal has the true sign, is exactly 0, or has the prior's (wrong) sign |
| false positives (FP) | nulls with a nonzero fitted coefficient |
| support information | which predictors the prior signs at all, as opposed to which sign it gives them. Under the `max` interface this alone changes the weights. |

## Short answers

1. **The grid almost always contains acceptable penalties, even for a
   completely wrong prior.**
   - In 5 of the 6 settings, every prior and every interface has grid
     positions whose mean test RPE is within one SE of the worst baseline
     (T). Under the sign-only interface the best position is always at or
     below adalasso_uni's error.
   - The one exception is m1 SNR 51 with random signs on the nulls only,
     given through the package default (`noise` with `max` or `max_sp`).
     There no position comes within T. The same input is the worst fit in
     every high-dimensional setting; in m6 SNR 10 it only just meets T.
   - The safety net is the tau = 0 column, which does not depend on the
     signs (see [Why tau = 0 is a safety net](#why-tau--0-is-a-safety-net)).
     - With the sign-only interface, the tau = 0 column is adalasso_uni for
       any prior.
     - So the best grid position under a wrong prior is the plain fit's best
       position: the same value in m1 and m6, within 0.003 in Boston and
       CPS.
2. **CV finds these penalties; the 1-SE rule does not always.**
   - **At cv.min** a wrong sign prior costs almost nothing.
     - With the sign-only interface, no prior is more than 0.02 RPE above
       adalasso_uni (paired), in any setting.
     - CV switches the sign penalty off: the mean saturation fraction at
       cv.min is 0.00 when every signal is flipped. With the true prior it is
       0.72-0.98.
   - **At cv.1se** a wrong prior costs.
     - The zeta-tau 1-SE rule moves toward the sign constraint first, so it
       follows the wrong prior part of the way.
     - That adds 0.05-0.18 RPE over adalasso_uni (sign-only interface).
     - In CPS (every wrong-sign scenario) and Boston (`flip50`, `flipall`,
       `flipall_noise`), this is above T: worse than every baseline.
3. **Along tau, a signal given the wrong sign goes from its true sign to 0,
   not to the wrong sign.**
   - At any tau position, at most about 4% of the wrongly signed signals take
     the prior's sign.
   - The exception is m6's -1 coefficients, whose flipped prior (+) is also
     their univariate sign.
     - At tau = Inf, 12-20% of the wrongly signed signals there follow the
       prior with the package default, and 3-5% with sign-only.
     - All of them are these -1 members. uniLasso does the same without any
       prior.
   - As more signs are wrong, the acceptable region of the grid shrinks
     toward tau = 0:
     - share of grid positions within T: 0.23-0.68 with no prior, 0.03-0.29
       with all signs flipped;
     - strongest acceptable tau position: 19 of 19 with no prior, 2-12 with
       all signs flipped.
4. **With the package default (`beta` = signs, max anchor), *which*
   predictors get a sign matters more than *which sign* they get.**
   - That interface gives every signed predictor the largest univariate
     weight.
   - **Flipped priors on exactly the signals:**
     - At cv.min they are as accurate as the true prior and much better than
       every prior-free method: m1 0.250 against adalasso_uni 0.560, m6 0.179
       against 0.466.
     - At cv.1se they lose 0.08-0.14 RPE against the true prior.
   - **Signs on the nulls:** they make the nulls "important".
     - The false positives roughly double.
     - Signing only the nulls (`noise`) is the single failure in point 1.
   - **Random signs on the nulls under the sign-only interface** make no
     null more important. A sign constraint on a null is never wrong, since
     0 satisfies both signs.
     - At cv.min they are never more than 0.01 worse than no prior.
     - Added to the true signal signs (`true_noise`), they help: m6 0.364
       against 0.466 for the true signs alone.
5. **Practical reading.**
   - If the prior may be wrong, use cv.min, or check the tau saturation
     fraction at cv.min.
     - A fraction near 0 means the data rejected the prior.
     - That happened in 100% of the replicates when every sign was wrong,
       and in 1-20% when the prior was right.
     - It does not detect irrelevant signs on nulls.
   - Do not give `beta` signs for predictors you have no view on.
   - If the prior should only change signs, not importance, use the
     sign-only form: `beta` = s_j abs(cor_j) on every predictor with
     `prior.anchor = "median"`.

## Results

Every RPE below is a mean over 200 replicates, relative to sigma^2 (0 is
the truth). The full per-setting tables are in `results/tables.md`; the
condensed tables are generated in `results/readme_tables.md`.

### Baselines and the threshold T

| quantity | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| worst baseline | uniLasso_loo | uniLasso | uniLasso | uniLasso | uniLasso_loo | uniLasso_loo |
| T = worst + 1 SE | 0.753 | 0.467 | 0.929 | 2.203 | 0.140 | 0.083 |
| adalasso_uni | 0.560 | 0.294 | 0.466 | 0.447 | 0.057 | 0.057 |
| plain suni2D, cv.min / cv.1se | 0.563 / 0.562 | 0.305 / 0.304 | 0.465 / 0.599 | 0.447 / 0.566 | 0.056 / 0.119 | 0.057 / 0.056 |
| suni2D + true signs (max), cv.min | 0.257 | 0.225 | 0.179 | 0.148 | 0.048 | 0.047 |

T is generous where uniLasso is poor (m6: two to five times adalasso_uni).
So the tables also give adalasso_uni, the prior-free fit that the
sign-only tau = 0 column reproduces.

### 1. What CV picks

RPE at cv.min / cv.1se. **Bold** = above T.

Sign-only interface (`sign`):

| prior | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| `true` | 0.560 / 0.544 | 0.305 / 0.304 | 0.466 / 0.467 | 0.447 / 0.446 | 0.050 / 0.047 | 0.057 / 0.056 |
| `half` | 0.562 / 0.552 | 0.305 / 0.304 | 0.465 / 0.558 | 0.447 / 0.546 | 0.053 / 0.084 | 0.057 / 0.056 |
| `flip25` | 0.570 / 0.717 | 0.305 / 0.356 | 0.466 / 0.620 | 0.448 / 0.564 | 0.057 / 0.128 | 0.059 / **0.110** |
| `flip50` | 0.564 / 0.733 | 0.309 / 0.403 | 0.465 / 0.619 | 0.448 / 0.558 | 0.058 / **0.142** | 0.059 / **0.133** |
| `flipall` | 0.560 / 0.742 | 0.295 / 0.456 | 0.465 / 0.620 | 0.448 / 0.538 | 0.058 / **0.143** | 0.058 / **0.145** |
| `true_noise` | 0.483 / 0.452 | 0.276 / 0.259 | 0.364 / 0.348 | 0.343 / 0.330 | 0.052 / 0.049 | 0.052 / 0.049 |
| `noise` | 0.502 / 0.480 | 0.276 / 0.259 | 0.474 / 0.579 | 0.451 / 0.567 | 0.058 / 0.114 | 0.054 / 0.051 |
| `random` | 0.563 / 0.703 | 0.308 / 0.374 | 0.464 / 0.604 | 0.446 / 0.552 | 0.057 / 0.137 | 0.058 / **0.133** |
| `flipall_noise` | 0.561 / 0.724 | 0.301 / 0.441 | 0.466 / 0.618 | 0.448 / 0.563 | 0.058 / **0.145** | 0.058 / **0.144** |
| `mix` | 0.568 / 0.714 | 0.314 / 0.339 | 0.466 / 0.616 | 0.448 / 0.558 | 0.058 / 0.123 | 0.058 / **0.106** |

Package default (`max`):

| prior | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| `true` | 0.257 / 0.254 | 0.225 / 0.223 | 0.179 / 0.179 | 0.148 / 0.148 | 0.048 / 0.045 | 0.047 / 0.046 |
| `half` | 0.417 / 0.412 | 0.256 / 0.254 | 0.327 / 0.403 | 0.302 / 0.399 | 0.052 / 0.083 | 0.053 / 0.052 |
| `flip25` | 0.254 / 0.387 | 0.230 / 0.274 | 0.179 / 0.281 | 0.148 / 0.248 | 0.051 / 0.125 | 0.049 / **0.100** |
| `flip50` | 0.253 / 0.391 | 0.218 / 0.320 | 0.179 / 0.279 | 0.148 / 0.245 | 0.051 / 0.132 | 0.048 / **0.124** |
| `flipall` | 0.250 / 0.382 | 0.210 / 0.358 | 0.179 / 0.276 | 0.148 / 0.242 | 0.051 / 0.135 | 0.047 / **0.131** |
| `true_noise` | 0.531 / 0.478 | 0.339 / 0.303 | 0.511 / 0.491 | 0.516 / 0.496 | 0.050 / 0.047 | 0.050 / 0.047 |
| `noise` | **1.793** / **1.684** | 0.461 / 0.426 | 0.900 / 0.876 | **2.293** / **2.265** | 0.061 / 0.115 | 0.055 / 0.052 |
| `random` | 0.603 / 0.741 | 0.365 / 0.418 | 0.644 / 0.783 | 0.685 / 0.794 | 0.054 / 0.134 | 0.056 / **0.134** |
| `flipall_noise` | 0.592 / 0.739 | 0.356 / **0.484** | 0.642 / 0.787 | 0.684 / 0.795 | 0.054 / **0.140** | 0.054 / **0.140** |
| `mix` | 0.540 / 0.679 | 0.290 / 0.318 | 0.357 / 0.496 | 0.346 / 0.460 | 0.059 / 0.124 | 0.060 / **0.107** |

`max_sp` (tau only on the signed predictors) is within 0.02 of `max`
everywhere except where some predictors have no prior and the 1-SE rule
would anchor them at their univariate signs:

- `half` at cv.1se: m6 0.326 against 0.403, m6 SNR 10 0.302 against 0.399,
  Boston 0.054 against 0.083;
- Boston `noise` at cv.1se: 0.051 against 0.115.

It does not fix `noise` in the synthetic settings: there the damage comes
from the weights, not from tau. m6 SNR 10 improves by only 0.08-0.10, to
2.17-2.21. See `results/readme_tables.md`.

**Reading the tables:**

- **cv.min is stable under the sign-only interface.**
  - Every wrong-sign prior is within 0.02 of adalasso_uni (paired
    differences, `results/rules_summary.csv`).
  - The selected cell has a saturation fraction of 0.00-0.05 in the
    high-SNR settings: CV goes to (nearly) tau = 0.
- **The 1-SE rule is where wrong signs cost.**
  - Its first ranking key is the saturation fraction, so among the cells
    within one SE it picks the one closest to the (wrong) sign constraint.
  - With the sign-only interface that adds 0.08-0.18 over adalasso_uni in
    every setting.
  - At SNR 3-51 this stays within T because the worst baseline is far
    above adalasso_uni.
  - In the n > p real-X settings it does not:
    - in CPS the flipped-prior 1-SE fit is worse than the replicate's worst
      baseline in 98% of replicates;
    - in Boston, in 50%.
- **With the package default, a prior on exactly the signals helps even
  when its signs are wrong**, because the tau = 0 column already uses the
  support information:
  - `flip*` at cv.min equals `true` at cv.min;
  - `flip*` at cv.1se is still better than every prior-free method in m1
    SNR 51 and both m6 settings (m1 0.38-0.39 against 0.56; m6 0.28
    against 0.47).
- **Signing every predictor** (`random`, `flipall_noise`) makes all weights
  equal, so their tau = 0 column is the lasso. cv.min then sits near the
  lasso: worse than adalasso_uni by 0.03-0.24 in the synthetic settings, but
  within T.

### 2. Where on the grid the error is acceptable

Per grid position (zeta index x tau position), the mean RPE over the
replicates. Each cell gives three numbers:

- best position: the smallest mean RPE of any single grid position, fixed
  across replicates;
- share: the fraction of the grid positions whose mean RPE is at most T;
- strongest tau: the largest tau position (0-19; 19 = tau Inf) at which some
  zeta keeps the mean RPE at most T.

Sign-only interface:

| prior | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| `none` | 0.517 / 0.23 / 19 | 0.255 / 0.30 / 19 | 0.453 / 0.35 / 19 | 0.437 / 0.52 / 19 | 0.050 / 0.59 / 19 | 0.054 / 0.68 / 19 |
| `true` | 0.513 / 0.24 / 19 | 0.255 / 0.30 / 19 | 0.453 / 0.41 / 19 | 0.437 / 0.66 / 19 | 0.045 / 0.61 / 19 | 0.054 / 0.68 / 19 |
| `flip25` | 0.517 / 0.07 / 7 | 0.255 / 0.28 / 19 | 0.453 / 0.33 / 19 | 0.437 / 0.47 / 18 | 0.051 / 0.50 / 17 | 0.055 / 0.55 / 17 |
| `flip50` | 0.517 / 0.04 / 4 | 0.255 / 0.22 / 19 | 0.453 / 0.20 / 12 | 0.437 / 0.33 / 12 | 0.053 / 0.38 / 15 | 0.055 / 0.43 / 15 |
| `flipall` | 0.517 / 0.03 / 2 | 0.255 / 0.10 / 8 | 0.453 / 0.11 / 7 | 0.437 / 0.21 / 7 | 0.053 / 0.27 / 12 | 0.055 / 0.29 / 11 |
| `noise` | 0.450 / 0.27 / 19 | 0.225 / 0.34 / 19 | 0.453 / 0.39 / 19 | 0.437 / 0.58 / 19 | 0.052 / 0.60 / 19 | 0.049 / 0.68 / 19 |
| `random` | 0.517 / 0.06 / 6 | 0.255 / 0.27 / 19 | 0.453 / 0.25 / 13 | 0.437 / 0.39 / 13 | 0.053 / 0.38 / 15 | 0.055 / 0.41 / 14 |
| `flipall_noise` | 0.517 / 0.04 / 3 | 0.255 / 0.12 / 9 | 0.453 / 0.14 / 8 | 0.437 / 0.26 / 8 | 0.053 / 0.26 / 12 | 0.055 / 0.30 / 12 |

Package default:

| prior | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| `true` | 0.230 / 0.41 / 19 | 0.180 / 0.33 / 19 | 0.165 / 0.48 / 19 | 0.140 / 0.74 / 19 | 0.043 / 0.70 / 19 | 0.041 / 0.81 / 19 |
| `flip25` | 0.230 / 0.21 / 11 | 0.181 / 0.31 / 19 | 0.165 / 0.42 / 19 | 0.140 / 0.61 / 19 | 0.045 / 0.57 / 17 | 0.042 / 0.69 / 17 |
| `flipall` | 0.230 / 0.13 / 8 | 0.181 / 0.15 / 10 | 0.165 / 0.21 / 10 | 0.140 / 0.37 / 11 | 0.045 / 0.35 / 13 | 0.042 / 0.47 / 14 |
| `noise` | **1.599** / 0.00 / - | 0.374 / 0.13 / 19 | 0.846 / 0.08 / 19 | 2.198 / 0.004 / 19 | 0.056 / 0.59 / 19 | 0.051 / 0.67 / 19 |
| `random` | 0.532 / 0.04 / 4 | 0.290 / 0.15 / 19 | 0.609 / 0.11 / 10 | 0.654 / 0.34 / 11 | 0.050 / 0.46 / 15 | 0.051 / 0.56 / 16 |
| `flipall_noise` | 0.532 / 0.02 / 3 | 0.290 / 0.06 / 7 | 0.609 / 0.06 / 5 | 0.654 / 0.22 / 7 | 0.050 / 0.35 / 13 | 0.051 / 0.47 / 15 |

- **Under the sign-only interface the best position never moves.** It is
  the plain fit's (m1 0.517, m6 0.453, ...) whatever the prior, because it
  lies in or next to the tau = 0 column.
- **Under the package default** the best position follows which predictors
  are signed:
  - the true support gives about half the plain fit's error;
  - signing everything gives the lasso;
  - signing only the nulls gives the failure.
- **The acceptable region becomes a wedge along tau = 0.** It narrows as more
  signs are wrong and as the SNR grows, because a wrong constraint on a
  strong signal costs more.
- **At low SNR the wrong constraint stays within T.** In m1 SNR 1 with 25-50%
  of the signs wrong, even the fully constrained column (tau = Inf) is within
  T: the flipped signals are weak and are mostly 0 anyway.
- **Per replicate**, the best cell on the grid beats that replicate's worst
  baseline in 100% of replicates for every sign-only prior. Under the
  package default, `noise` manages it in only 5-51% of the replicates of
  the synthetic settings (5% in m1 SNR 51). All of these are in
  `results/grid_summary.csv` (`oracle_le_worst`).

Figures `results/figures/grid_<setting>.png` map the grid for each setting:

- dark = within one SE of the best baseline, mid = within T, light = above
  T;
- circle = the median cv.min cell, triangle = the median cv.1se cell.

![grid m6](results/figures/grid_m6.png)

### 3. How the signs move along the grid

On the row of each fit's tau = 0 CV minimum (zeta fixed), the figures
`results/figures/wrong_signals_path_<sign|max>.png` follow the signals that
the prior gives the wrong sign. For each tau position they show the share
that keeps the true sign, the share at 0, and the share that takes the
prior's sign.

![wrong signals, sign-only](results/figures/wrong_signals_path_sign.png)

- **True sign to 0.** As tau grows, the true-sign share falls and the zero
  share rises; at tau = Inf the signal is 0.
- **Almost never the prior's (wrong) sign.** In every setting at most about
  4% of the wrongly signed signals take the prior's sign at any tau position,
  except in m6.
- **m6.** At tau = Inf, 3-5% (sign-only) and 12-20% (package default) take
  the prior's sign. A refit of 6 replicates of m6 SNR 10 showed which ones:
  always the -1 members of the conflict blocks (columns 4, 8, 12). Their
  flipped prior (+) is also their univariate sign, so the constraint agrees
  with the marginal correlation, as uniLasso does without a prior.
- **The other signals and the RPE.** Correctly signed signals keep their
  sign along the whole row. The RPE along the same row
  (`rpe_path_<sign|max>.png`) rises steadily with tau for wrong priors; it is
  flat or falls for correct ones.

The selected cells (from `results/tables.md`): share of the wrongly signed
signals with the true sign / at 0 / with the prior's sign, sign-only
interface, `flipall`.

| setting | cv.min | cv.1se | tau = Inf (its CV minimum) |
|---|---|---|---|
| m1 SNR 51 | 0.92 / 0.08 / 0.00 | 0.88 / 0.12 / 0.00 | 0.00 / 1.00 / 0.00 |
| m1 SNR 1 | 0.52 / 0.48 / 0.00 | 0.37 / 0.63 / 0.00 | 0.00 / 1.00 / 0.00 |
| m6 SNR 3 | 0.94 / 0.06 / 0.00 | 0.85 / 0.15 / 0.00 | 0.00 / 0.97 / 0.03 |
| m6 SNR 10 | 0.99 / 0.01 / 0.00 | 0.99 / 0.01 / 0.00 | 0.00 / 0.96 / 0.04 |
| Boston | 0.93 / 0.05 / 0.02 | 0.71 / 0.27 / 0.01 | 0.00 / 1.00 / 0.00 |
| CPS | 0.95 / 0.04 / 0.01 | 0.74 / 0.26 / 0.00 | 0.00 / 1.00 / 0.00 |

In m1 SNR 1 about half of every subset of signals is 0 even without a prior
(plain suni2D has 7.9 of 15 true signs). So the 0.48 at cv.min is the
baseline rate, not an effect of the prior.

**Nulls with random signs.**

- **Sign-only interface.** The signed nulls' false positives mostly take the
  prior's sign at 1-SE, and their number does not grow: m6 cv.1se, 13.8 for
  `noise` against 16.7 for plain suni2D.
- **Package default.** A sign also raises a null's weight, and the false
  positives roughly double:
  - m6 cv.min: 50 for `true_noise` against 25 for plain;
  - m1: 39 for `noise` against 11 for plain.

### 4. The saturation fraction as a check of the prior

The mean saturation fraction t_eff / tau_sat of the cv.min cell, sign-only
interface. The package default shows the same pattern, except for `noise`.

| prior | m1 SNR 51 | m1 SNR 1 | m6 SNR 3 | m6 SNR 10 | Boston | CPS |
|---|---|---|---|---|---|---|
| `none` | 0.64 | 0.98 | 0.09 | 0.00 | 0.15 | 0.81 |
| `true` | 0.73 | 0.98 | 0.94 | 0.72 | 0.81 | 0.85 |
| `half` | 0.70 | 0.98 | 0.27 | 0.09 | 0.46 | 0.83 |
| `flip25` | 0.00 | 0.30 | 0.00 | 0.00 | 0.08 | 0.11 |
| `flip50` | 0.00 | 0.12 | 0.00 | 0.00 | 0.01 | 0.03 |
| `flipall` | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| `random` | 0.01 | 0.20 | 0.02 | 0.01 | 0.03 | 0.05 |
| `true_noise` | 0.82 | 0.77 | 0.80 | 0.81 | 0.81 | 0.85 |

- **A wrong prior pushes the fraction to 0.**
  - With every signal flipped, the cv.min fraction is below 0.05 in 100% of
    the replicates of every setting.
  - With the true signs it is below 0.05 in 1-20%.
- **Plain suni2D in m6 also sits at 0.** Its univariate anchors are wrong on
  the conflict signals there, so the check flags any wrong anchor, including
  the default one.
- **The check cannot see irrelevant signs on nulls.** With `noise` and the
  package default, the fraction stays at 0.72-0.78 in the synthetic settings
  while the RPE is the worst of the study. The damage there is in the
  weights, not in tau.

## Design

### Settings

Six Gaussian settings, 200 replicates each:

| setting | data | n (train) | p | signals | SNR |
|---|---|---|---|---|---|
| `m1` | linear_tuned model 1 (Huang et al.): AR(1) rho 0.5 among the 15 signals and among the 185 nulls; coefficients 5 x 2.5, 5 x 1.5, 5 x 0.5, all positive | 100 | 200 | 15 | 51 (sigma 1.5) |
| `m1_snr1` | the same, sigma raised | 100 | 200 | 15 | 1 |
| `m6` | linear_tuned model 6 (sign conflict): 3 blocks of 4 equicorrelated (rho 0.5) signals (1, 1, 1, -1), 488 independent nulls; each -1 has a positive univariate slope | 200 | 500 | 12 | 3 (sigma 2) |
| `m6_snr10` | the same, sigma lowered | 200 | 500 | 12 | 10 |
| `boston` | semi-synthetic: the real BostonHousing2 rows and the "sparse" truth of `inst/sign_prior_data/simulation` (lasso 1-SE support refitted by OLS) at the real noise level | 253 | 12 | 8 (one, `dis`, with a wrong univariate sign) | 3.4 |
| `cps` | the same for CPS1985 | 267 | 15 | 9 | 0.52 |

- **Synthetic settings** (`m1`, `m6`): x is redrawn in every replicate. The
  covariance is known, so the test RPE of any coefficient vector is exact:
  (b0^2 + (b - beta)' Sigma (b - beta)) / sigma^2.
- **Semi-synthetic settings** (`boston`, `cps`): a random half of the real rows
  is the training set and y is simulated on it. RPE is the mean squared
  distance to the true mean on the other half, over sigma^2.
- **Pairing:** the two SNR levels of `m1` (and of `m6`) share x, the noise
  draw, the folds and the priors, so the SNR comparison is paired.

### Prior scenarios

The ten scenarios are defined in [Sign-prior inputs
(scenarios)](#sign-prior-inputs-scenarios). The null signs are drawn once
per replicate. `true_noise`, `noise`, `random`, `flipall_noise` and `mix`
all use the same null signs, so they differ only in what they give the
signals.

### Three ways to give the prior

| interface | call | what the prior changes |
|---|---|---|
| `sign` | `beta` = s_j abs(cor(x_j, y)) on every predictor, with s_j the prior sign or, without a prior, the sample marginal sign; `prior.anchor = "median"`; recomputed in every training fold | only the sign anchors. The first-stage weights stay the univariate slopes, so the tau = 0 column is adalasso_uni. |
| `max` | `beta` = the sign vector (0 = no prior), `prior.anchor = "max"`: the package default | the signs **and** the weights: every signed predictor gets the largest univariate weight, so the prior also says "this predictor matters" |
| `max_sp` | `max` + `sign.penalty = "prior"` | as `max`, but tau acts only on the signed predictors (skipped when every predictor is signed, where it equals `max`) |

### Fits and grid

- **suni2D:** zeta_tau with `standardize = FALSE` and `lambda.factor = 1e-4`.
  The grid is the negative-threshold grid: 100 zeta values x 20 tau
  positions.
  - Position 19 is tau = Inf, the hard sign constraint; position 0 is
    tau = 0.
  - In between, the negative threshold zeta + kappa tau rises
    geometrically from zeta to the saturation value zeta + kappa tau_sat.
  - So a position is "how far along the way to the sign-constrained fit"
    the cell is.
- **CV:** 10 folds shared by every method. The folds refit the full-data
  zeta and tau values.
- **Package choices:** `cv.min` and `cv.1se` (the zeta-tau 1-SE rule, which
  moves toward the sign constraint first).
- **Baselines**, on the same data and folds:
  - adalasso_uni (univariate weights, honest CV);
  - uniLasso, without and with LOO;
  - the lasso (reference only);
  - plain suni2D (no prior, cv.min);
  - suni2D with the true signs (`true`, `sign` and `max` interfaces, cv.min).
- **Threshold T** of a setting = the worst baseline's mean RPE + its Monte
  Carlo SE (SD / sqrt(200)). The worst baseline is the one with the largest
  mean RPE among adalasso_uni, uniLasso, uniLasso_loo, plain suni2D and the
  two true-prior fits.
- **Every cell of every suni2D fit is scored:**
  - the test RPE;
  - the CV error and its SE;
  - the sign of every coefficient against the truth and against the prior.

### Why tau = 0 is a safety net

The tau = 0 column of the grid does not depend on the prior's signs. The
first stage builds F_j = beta_j x_j + c_j, and at tau = 0 the penalty is
zeta sum_j |theta_j|, which is symmetric. Flipping the sign of beta_j flips
theta_j and leaves gamma_j = beta_j theta_j and the penalty unchanged.

- **With the `sign` interface** |beta_j| is the univariate slope whatever the
  prior says. So the tau = 0 column is adalasso_uni for every prior,
  including a completely wrong one.
- **With the `max` interface** |beta_j| depends on *which* predictors are
  signed, not on their signs. `true`, `flip25`, `flip50` and `flipall` sign
  the same predictors, so they share the same tau = 0 column. With every
  predictor signed (`true_noise`, `random`, `flipall_noise`), every weight is
  the same and tau = 0 is the lasso.

The runs confirm this up to solver tolerance (`results/summary/tau0_check.csv.gz`).
Each sign-only fit was compared with plain suni2D, and each `max` fit with
the `max` fit that signs the same predictors:

- **Zeta grid:** identical in every replicate.
- **CV pick in the tau = 0 column:** the same cell in 84-100% of the pairs,
  depending on the setting.
- **Test RPE at that cell:** differs by 0.002 on average (99th percentile
  at most 0.05). The largest single difference, 0.33 in one m1 replicate, is
  a near-flat CV curve whose minimum moved.

The differences come from warm starts, since the tau = 0 column is reached
from different sign-constrained fits.

A wrong sign can therefore only hurt through tau > 0. A wrong or
irrelevant *support* (which predictors are signed) can hurt the `max`
interface at every tau.

## Caveats

- **T is lenient where uniLasso is poor.** In m6 it is 2-5 times
  adalasso_uni's error. The tables therefore also report adalasso_uni and
  the paired differences to it (`results/rules_summary.csv`: `d_ada`,
  `se_d_ada`).
- **"Fixed grid position" is a position, not a penalty value.**
  - It is the same zeta index and tau position in every replicate.
  - The zeta grid is relative to each replicate's zeta_max, and the tau
    values of a position depend on tau_sat(zeta).
  - So the best fixed position is an oracle for a relative penalty; the
    per-replicate oracle (`oracle` in `results/grid_summary.csv`) is an
    oracle for the replicate.
- **The negative-threshold tau grid was used, not the package default.**
  - The default is the rectangular grid. The two chose equally good
    penalties in the earlier grid study.
  - On the negative-threshold grid, every row runs from tau = 0 to the
    saturation value, which makes the positions comparable along tau.
- **m1 here is not linear_tuned's m1.** x is redrawn in every replicate, so
  its RPEs differ from `inst/simulation/linear_tuned` (fixed x there).
- **Random subsets.** The flipped subsets (`flip25`, `flip50`, `mix`) are
  random per replicate, so they mix strong and weak signals. Flipping only
  the strong signals would cost more at tau > 0.
- **Scope:** Gaussian responses only; the binomial version was not run.
- **One task ran twice.** Two jobs claimed it in the same instant. The fits
  are deterministic, so the second copy overwrote the first with the same
  result.

## Files

| file | what it is |
|---|---|
| `robust_lib.R` | data, priors, baselines, the suni2D fits (`cv_suni_foldprior` for the sign-only interface), grid scoring, one replicate (`run_rep`) |
| `robust_settings.R` | the 6 settings |
| `make_real_designs.R`, `real_designs.rds` | the BostonHousing2 and CPS1985 rows and sparse truths, from `inst/sign_prior_data` |
| `run_robust.R` | claim-based driver (lock directories, atomic saves; several jobs can share the task list) |
| `argon/runjob_robust.txt` | the SGE job (Argon `~/sulnet/sign_robustness`, R_LIBS = the 3afdd73 build in `~/sulnet/sign_rashomon/Rlib`) |
| `summarize_robust.R` | run on Argon: reads the 1,200 replicate files and writes `results/summary/` |
| `report_robust.R` | run locally: tables (`results/tables.md`, `results/readme_tables.md`, CSVs) and figures |
| `results/summary/` | `base.csv.gz` (baselines per replicate), `rules.csv.gz` (cv.min, cv.1se, tau = 0, tau = Inf and oracle cells of every fit and replicate), `accept.csv.gz`, `tau0_check.csv.gz`, `grid_<setting>.rds` (mean grids), `path_<setting>.rds` (mean paths along tau) |
| `results/tables.md` | full per-setting tables: baselines, every prior and interface at cv.min and cv.1se, grid summaries, wrong-signal and null tables |
| `results/rules_summary.csv`, `grid_summary.csv`, `baselines.csv`, `thresholds.csv` | the numbers behind the tables |
| `results/figures/` | `grid_<setting>.png`; `wrong_signals_path_sign.png` / `_max.png`; `rpe_path_sign.png` / `_max.png` |

The 1,200 replicate files (2.3 GB, with every grid cell of every fit) are
only on Argon, in `~/sulnet/sign_robustness/results/reps`.

To redo the run, from `~/sulnet/sign_robustness` on Argon:

```sh
qsub -N rb_ui1 runjob_robust.txt all 1:200
qsub -N rb_all1 -q all.q -ckpt user -r y runjob_robust.txt all 1:200
Rscript summarize_robust.R results/reps results/summary
```

Then, locally:

```sh
Rscript report_robust.R results/summary results
```
