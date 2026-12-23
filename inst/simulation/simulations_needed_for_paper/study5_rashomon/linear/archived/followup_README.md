# Follow-up: a longer zeta grid, sign paths over the whole grid, and the prior anchor

This follow-up answers three questions about the sign-Rashomon study in the
folder above:

1. Does searching a larger zeta region lower the prediction error or recover
   more true signs?
2. Away from the 1-SE set and along a longer path, does a coefficient that
   adalasso_uni reverses ever take its true sign, rather than going to 0?
3. Does `prior.anchor = "max"` give better results than `"median"`?

It reuses the main study's 200 replicates (101-300), with the same data and
folds, in 18 settings. The two `*_lf6` settings are left out because the
extended grid covers them. The run used Argon jobs 6823177, 6823178 and
6823180 on 29 November 2026. It took 57 minutes, with no errors, using sulnet
0.4.2 (3afdd73).

## Short answers

1. **A larger zeta region mostly changes nothing.** It helps only where the
   default grid was too short: mixD at SNR 10-20, and marginally mixS at
   SNR 20.
   - There the 1-SE rule's RPE falls by 0.001 and 0.007, and the best RPE
     anywhere on the grid falls from 0.123 to 0.120 and from 0.131 to 0.120.
   - Signs get slightly worse, not better. The baseline moves to a smaller
     zeta, where adalasso_uni has more wrong signs.
   - In every other setting the CV minimum is interior. The selected models
     predict the same, and the RPE changes by at most 0.001.
2. **Real sign flips exist, but they are small or cost CV error.**
   - Along tau at adalasso_uni's zeta, no reversed coefficient stays
     reversed. 57-100% end at exactly 0, and 0-43% cross to the true sign.
   - Over the whole extended grid, 2-59% take the true sign somewhere,
     depending on the SNR. Inside the 1-SE set, 0-22% do.
   - The best-CV cell with the true sign is typically 1-3 SE above the
     baseline's CV error. There the coefficient is at most 6% of its true
     size (median).
   - Inside the 1-SE set, only 0-8% of the reversed signals reach a quarter
     of their true size with the true sign.
3. **The answer depends on how the prior is given.**
   - **Prior on every predictor** (the main study's true-sign prior): `"max"`
     gives the same full-data path as `"median"`. The CV differs only
     because each training fold computes its own rescaling factor. The
     averages are equal (RPE within 0.002, the same signs), so `"max"`
     neither helps nor hurts.
   - **`beta` = the true signs, 0 on the nulls**, the package's usual call:
     `"max"` gives the best results of the study and `"median"` much worse
     ones. But most of the gain comes from the zeros, which mark the nulls,
     not from the signs.

## What was run

**Extended zeta grid.** The main grid has 100 zeta values from zeta_max down
to 1e-4 zeta_max, in a constant ratio of 0.911. It was extended with the same
ratio down to 1e-6 zeta_max, giving 150 values with the same tau-grid rule.
The CV folds refit the full-data zeta and tau values, as in the main study.
- Every main-grid cell is reproduced: the CV errors on the shared cells are
  identical (difference 0).
- The exception is the rectangular-grid setting, where the tau values depend
  on the zeta range. There the CV errors differ by up to 0.002.
- A full-data refit of the main grid reproduces the stored RPE grid exactly.

**Sign paths (Q2).** Each tracked signal is a true signal that adalasso_uni
reverses, where adalasso_uni is the tau = 0 row's CV choice on the main grid.
Its sample univariate slope must have the true sign. A reversed conflict
signal is left out, because the tau penalty pushes it further from its true
sign (0-29 per setting). Two things were recorded for every cell of the main
grid and the extended grid:
- the signal's sign;
- the cell's CV error, against the main study's 1-SE threshold (the better
  baseline's CV minimum + 1 SE).

**Prior forms and anchors (Q3).** All fits use the main grid and the same
folds. The 1-SE threshold comes from the plain fit's baselines. Each rule
starts from the fit's own tau = 0 row CV minimum.

| fit | `beta` | anchor |
|---|---|---|
| true-sign prior (main study) | s_j abs(cor_j) for every predictor; s_j is the true sign of a signal and the sample marginal sign of a null | `"median"` |
| p1max | the same | `"max"` |
| beta = true signs | +1 / -1 on the signals, 0 (no prior) on the nulls | `"max"` and `"median"` |
| beta = sample signs on the signals (control) | sample marginal sign on the signals, 0 on the nulls: the same support information without the true signs | `"max"` |

The CV of every prior fit recomputes the priors and the rescaling in each
training fold (`cv_suni_prior2` in [followup_lib.R](followup_lib.R)). For a
fixed prior it matches `cv.suni2D` exactly (CV error difference 0, the same
selections).

## Q1. A larger zeta region

**Main grid (1e-4) -> extended grid (1e-6), plain suni2D**

| setting | tau = 0 row CV min at the main grid's end | ... in the added part | 2-D CV min in the added part | 1-SE set reaches the added part | adalasso_uni (tau = 0 row) RPE | 1-SE rule RPE | 1-SE rule bad twists | best-signs member RPE | best RPE anywhere on the grid |
|---|---|---|---|---|---|---|---|---|---|
| mixS SNR 1 | 0% | 0% | 0% | 45% | 0.157 | 0.199 | 0.00 | 0.141 | 0.136 |
| mixS SNR 2 | 0% | 0% | 0% | 48% | 0.160 | 0.259 | 0.01 | 0.149 | 0.140 |
| mixS SNR 5 | 0% | 0% | 0% | 53% | 0.162 -> 0.163 | 0.274 | 0.12 | 0.158 | 0.141 |
| mixS SNR 10 | 1% | 0% | 2% | 64% | 0.170 | 0.267 | 0.24 | 0.175 | 0.147 |
| mixS SNR 20 | 2% | 2% | 4% | 75% | 0.189 -> 0.188 | 0.288 -> 0.287 | 0.55 -> 0.56 | 0.202 -> 0.200 | 0.164 -> 0.157 |
| mixS SNR 5, p = 100 | 0% | 0% | 0% | 0% | 0.224 | 0.347 | 0.08 | 0.221 | 0.201 |
| mixS SNR 5, p = 200 | 0% | 0% | 0% | 0% | 0.306 | 0.438 | 0.06 | 0.297 | 0.279 |
| mixS SNR 5, n = 100 | 0% | 0% | 1% | 29% | 0.418 | 0.597 | 0.13 | 0.399 -> 0.401 | 0.355 |
| mixS SNR 5, rect. grid | 0% | 0% | 0% | 52% | 0.162 -> 0.163 | 0.272 | 0.10 | 0.157 -> 0.156 | 0.141 |
| mixN SNR 2 | 0% | 0% | 1% | 52% | 0.152 | 0.263 | 0.05 | 0.139 | 0.132 |
| mixN SNR 5 | 0% | 0% | 2% | 56% | 0.148 | 0.255 | 0.14 | 0.148 | 0.132 |
| mixN SNR 10 | 0% | 0% | 2% | 60% | 0.156 | 0.249 | 0.32 | 0.154 | 0.137 |
| mixD SNR 2 | 1% | 2% | 4% | 97% | 0.109 | 0.176 | 0.07 -> 0.08 | 0.103 | 0.099 |
| mixD SNR 5 | 8% | 10% | 17% | 100% | 0.134 | 0.199 | 0.09 -> 0.10 | 0.134 | 0.118 |
| mixD SNR 10 | 22% | 31% | 41% | 100% | 0.136 | 0.202 -> 0.201 | 0.24 -> 0.28 | 0.156 -> 0.155 | 0.123 -> 0.120 |
| mixD SNR 20 | 37% | 43% | 55% | 100% | 0.144 -> 0.137 | 0.213 -> 0.206 | 0.80 -> 0.90 | 0.175 -> 0.168 | 0.131 -> 0.120 |
| mixD SNR 5, n = 200 | 1% | 1% | 2% | 76% | 0.308 | 0.428 | 0.22 | 0.304 | 0.275 |
| mixD E98 | 2% | 4% | 10% | 100% | 0.119 | 0.187 | 0.08 -> 0.09 | 0.121 | 0.106 |

"a -> b" gives the main grid's value and then the extended grid's; a single
number means no change at that precision. The 1-SE rule is the anchored rule
of the main study. The best-signs member is the member of the 1-SE set with
the fewest bad twists.

- **Where the CV minimum is interior, the predictions do not change.** This
  covers mixS and mixN below SNR 20, the larger-p settings, and mixD at
  SNR 2-5.
  - In mixS and mixN the rules pick the same cell in at least 94% of
    replicates.
  - In mixD the selected cell moves in up to 17% of replicates (up to 41%
    for the prior fit's CV-minimum and best-signs choices), but to a nearby
    cell: every RPE change is at most 0.001.
- **The 1-SE set does reach the added cells.** In most n > p settings
  (29-100% of replicates; 0.5% at p = 100, never at p = 200),
  sign-constrained fits with almost no zeta penalty predict within one SE of
  adalasso_uni. The rules seldom use them:
  - the anchored rule never goes below the baseline's zeta, so it enters the
    added cells only when the baseline does;
  - the best-signs member moves there only in mixD (12-29% of replicates at
    SNR 5-20), for at most 0.007 lower RPE.
- **mixD at SNR 10-20 is the truncated case** (mixS SNR 20 is a milder
  one). There the tau = 0 row's CV minimum lies in the added cells in 31%
  and 43% of replicates.
  - At SNR 20 the row's RPE falls from 0.144 to 0.137, matching the glmnet
    adalasso_uni.
  - The 1-SE rule and the best-signs member gain 0.001 (SNR 10) and 0.007
    (SNR 20).
- **The signs get slightly worse.** The baseline moves to a smaller zeta,
  where it has more wrong signs, and the anchored rule follows it. The 1-SE
  rule gains 0.04 and 0.10 bad twists and 0.4 and 0.6 false positives. The
  number of reversed signals given their true sign changes by at most 0.01
  per replicate.

**The same for the true-sign prior fit**

| setting | prior 1-SE rule RPE | prior best-signs member RPE |
|---|---|---|
| mixS SNR 1 | 0.153 | 0.138 |
| mixS SNR 2 | 0.152 | 0.134 |
| mixS SNR 5 | 0.151 | 0.134 |
| mixS SNR 10 | 0.158 | 0.142 |
| mixS SNR 20 | 0.174 -> 0.173 | 0.158 -> 0.151 |
| mixS SNR 5, p = 100 | 0.219 | 0.198 -> 0.199 |
| mixS SNR 5, p = 200 | 0.305 | 0.283 |
| mixS SNR 5, n = 100 | 0.387 | 0.325 |
| mixS SNR 5, rect. grid | 0.152 | 0.134 |
| mixN SNR 2 | 0.146 | 0.128 |
| mixN SNR 5 | 0.140 | 0.128 |
| mixN SNR 10 | 0.144 | 0.132 |
| mixD SNR 2 | 0.104 | 0.099 |
| mixD SNR 5 | 0.123 | 0.107 |
| mixD SNR 10 | 0.122 -> 0.121 | 0.111 -> 0.108 |
| mixD SNR 20 | 0.129 -> 0.121 | 0.120 -> 0.109 |
| mixD SNR 5, n = 200 | 0.288 | 0.269 |
| mixD E98 | 0.112 | 0.100 |

The prior fit behaves the same way. `lambda.factor = 1e-6` (or this
extension) remains the right choice for high-SNR problems with n > p,
because it removes the truncation. It does not improve the signs.

## Q2. Sign paths over the whole grid

**Which "1-SE" the main study meant.** The main README says that the rules
fix a wrong sign by zeroing it. That refers to the 1-SE set defined by the
better baseline's CV minimum + 1 SE, not suni2D's own minimum. The better
baseline is adalasso_uni in 89-100% of replicates.
- The split of mixD SNR 5's 340 reversals (315 set to 0, 12 given the true
  sign, 13 still reversed) is for the one model the anchored 1-SE rule
  picks.
- The "0-28% of replicates" figure searched every member of that set.

Here every cell is searched, inside the 1-SE set and outside it, on the
longer grid as well.

**Fate of each signal adalasso_uni reverses (main grid / extended grid)**

| setting | reversed signals | true sign inside the 1-SE set | true sign anywhere on the grid | ... on the tau = Inf row | along tau at adalasso_uni's zeta: true / zero / still reversed |
|---|---|---|---|---|---|
| mixS SNR 1 | 105 | 4% / 4% | 5% / 5% | 4% | 0% / 100% / 0% |
| mixS SNR 2 | 140 | 1% / 1% | 2% / 2% | 2% | 0% / 100% / 0% |
| mixS SNR 5 | 122 | 1% / 1% | 9% / 10% | 8% | 4% / 96% / 0% |
| mixS SNR 10 | 107 | 11% / 12% | 25% / 26% | 23% | 14% / 86% / 0% |
| mixS SNR 20 |  62 | 10% / 16% | 26% / 29% | 21% | 15% / 85% / 0% |
| mixS SNR 5, p = 100 |  44 | 0% / 0% | 7% / 9% | 5% | 0% / 100% / 0% |
| mixS SNR 5, p = 200 |  14 | 0% / 0% | 7% / 57% | 0% | 0% / 100% / 0% |
| mixS SNR 5, n = 100 | 123 | 4% / 5% | 10% / 11% | 6% | 0% / 100% / 0% |
| mixS SNR 5, rect. grid | 122 | 1% / 1% | 9% / 10% | 8% | 4% / 96% / 0% |
| mixN SNR 2 |  49 | 2% / 4% | 10% / 10% | 8% | 0% / 100% / 0% |
| mixN SNR 5 |  37 | 5% / 8% | 19% / 22% | 16% | 5% / 95% / 0% |
| mixN SNR 10 |  31 | 10% / 13% | 39% / 42% | 35% | 16% / 84% / 0% |
| mixD SNR 2 | 232 | 3% / 4% | 8% / 9% | 7% | 2% / 98% / 0% |
| mixD SNR 5 | 338 | 8% / 9% | 28% / 29% | 27% | 14% / 86% / 0% |
| mixD SNR 10 | 264 | 14% / 17% | 46% / 48% | 40% | 31% / 69% / 0% |
| mixD SNR 20 | 128 | 18% / 22% | 57% / 59% | 53% | 43% / 57% / 0% |
| mixD SNR 5, n = 200 | 236 | 3% / 3% | 14% / 14% | 13% | 3% / 97% / 0% |
| mixD E98 | 258 | 4% / 5% | 21% / 22% | 21% | 7% / 93% / 0% |

- **Along tau at adalasso_uni's zeta, nothing stays reversed.** At the
  saturating tau no coefficient may take the sign opposite to its univariate
  slope, so each reversed signal must reach 0 or its true sign.
  - Most end at exactly 0 and stay there up to tau = Inf.
  - A crossing to the true sign becomes common only at high SNR: 14%, 31% and
    43% in mixD at SNR 5, 10 and 20.
- **Over the whole grid, more signals reach the true sign:** 2-59%,
  increasing with the SNR. Inside the 1-SE set it is 0-22%. The longer grid
  adds 0-6 percentage points inside the 1-SE set.
  - At p = 200 it adds 50 points anywhere on the grid. Those cells are in the
    interpolation regime, about 60 SE above the baseline's CV error.

**Reversed signals that do take the true sign somewhere (extended grid; medians)**

| setting | signals with a true-signed cell | lowest-CV such cell: CV excess (SE) | ... RPE minus adalasso_uni's | ... size gamma/beta | largest true-signed size anywhere | largest inside the 1-SE set | size > 0.25 of truth inside the 1-SE set |
|---|---|---|---|---|---|---|---|
| mixS SNR 1 |   5 | 0.39 | -0.023 | 0.004 | 0.49 | 0.28 | 3% |
| mixS SNR 2 |   3 | 1.28 | -0.021 | 0.016 | 2.11 | 1.52 | 1% |
| mixS SNR 5 |  12 | 1.65 | 0.005 | 0.006 | 1.22 | 0.57 | 1% |
| mixS SNR 10 |  28 | 1.23 | 0.107 | 0.011 | 0.81 | 0.31 | 7% |
| mixS SNR 20 |  18 | 0.71 | -0.022 | 0.007 | 0.52 | 0.26 | 8% |
| mixS SNR 5, p = 100 |   4 | 4.55 | 0.442 | 0.009 | 0.49 | - | 0% |
| mixS SNR 5, p = 200 |   8 | 59.80 | 11.199 | 0.062 | 1.32 | - | 0% |
| mixS SNR 5, n = 100 |  14 | 1.57 | 0.356 | 0.013 | 0.72 | 0.76 | 4% |
| mixS SNR 5, rect. grid |  12 | 1.74 | 0.064 | 0.056 | 1.22 | 0.57 | 1% |
| mixN SNR 2 |   5 | 3.26 | 0.317 | 0.044 | 0.63 | 1.22 | 2% |
| mixN SNR 5 |   8 | 1.41 | 0.236 | 0.007 | 1.10 | 0.17 | 3% |
| mixN SNR 10 |  13 | 2.21 | 0.104 | 0.005 | 0.48 | 0.17 | 3% |
| mixD SNR 2 |  20 | 1.09 | 0.078 | 0.006 | 0.23 | 0.09 | 0% |
| mixD SNR 5 |  97 | 2.19 | 0.138 | 0.005 | 0.42 | 0.18 | 3% |
| mixD SNR 10 | 128 | 2.55 | 0.160 | 0.004 | 0.48 | 0.12 | 4% |
| mixD SNR 20 |  76 | 1.94 | 0.124 | 0.003 | 0.65 | 0.08 | 1% |
| mixD SNR 5, n = 200 |  33 | 2.09 | 0.168 | 0.019 | 0.66 | 0.46 | 2% |
| mixD E98 |  57 | 3.21 | 0.215 | 0.004 | 0.37 | 0.12 | 0% |

- **True-signed values are tiny where the CV error is good.** The true-signed
  cell with the lowest CV error is typically 1-3 SE above the baseline. In
  mixD it costs 0.08-0.22 RPE. The coefficient there is 0.3-6% of its true
  size (0.3-2% in mixD).
- **Large true-signed values exist, but mostly outside the 1-SE set.** The
  largest true-signed value of each signal has a median of 0.2-2 times the
  true coefficient.
  - Inside the 1-SE set the median is 0.08-0.46 of the truth in mixD
    (0.08-0.18 at n = 500).
  - Only 0-8% of the reversed signals reach a quarter of their true size
    with the true sign inside the 1-SE set.
- **The true sign comes mainly from more shrinkage, not from tau.** The
  lowest-CV true-signed cell usually has little sign penalty (median
  t / tau_sat at most 0.26 in 15 of the 18 settings) and a larger zeta (in
  13 of the 18 settings, a median of 2.4-31 times adalasso_uni's). The other
  source is the fully sign-constrained rows at small zeta: 0-53% of the
  reversed signals are true-signed somewhere on the tau = Inf row.
- **The KKT explanation from the main README stands.** Once its negative side
  is penalized, a coefficient whose own fit wants the wrong sign stops at 0.
  It turns positive only when the other coefficients in its rho = 0.95 block
  shrink enough. That happens with more zeta, or with the whole block held
  to its marginal signs.

![Sign of each reversed coefficient over the extended grid](results/figures/fig_reversal_paths.png)

The figure shows the main study's example replicate (mixD SNR 5, replicate
102), which has two reversed signals.
- **Predictor 16** is never true-signed anywhere on the grid.
- **Predictor 22** is true-signed in two regions, both outside the 1-SE set:
  - at 13-50 times adalasso_uni's zeta, for most tau values;
  - on the most sign-constrained rows (tau positions 17-19), at smaller
    zeta.

## Q3. `prior.anchor = "max"` versus `"median"`

**(a) Prior on every predictor.** The anchor multiplies every full-data
first-stage weight by one factor, max abs(cor) / median abs(cor) (3.3-8.2
here). The zeta and tau grids scale with it, so the full-data coefficient
path is the same; the coefficients agree to 1e-15.

Every training fold, however, computes its own factor:
- with `"median"` the factor is exactly 1 in every fold;
- with `"max"` it varies with the fold's largest correlation. In mixS SNR 5,
  replicate 101, it ranges from 3.37 to 4.59, against 4.01 on the full data.

So with `"max"` one grid cell is a slightly different penalty in each fold.

**Main-study prior (s_j |cor_j| on every predictor): anchor "max" vs "median"**

| setting | zeta scale factor (full data) | CV error difference, mean (max) | same cell chosen | 1-SE rule RPE, max minus median | false positives, max minus median |
|---|---|---|---|---|---|
| mixS SNR 1 | 3.48 | 2% (8%) | 49% | 0.000 (0.001) | 0.10 |
| mixS SNR 2 | 3.78 | 4% (15%) | 51% | -0.001 (0.000) | 0.04 |
| mixS SNR 5 | 4.05 | 6% (25%) | 53% | -0.002 (0.001) | 0.17 |
| mixS SNR 10 | 4.16 | 7% (28%) | 51% | 0.000 (0.001) | 0.20 |
| mixS SNR 20 | 4.21 | 7% (30%) | 53% | -0.000 (0.000) | 0.07 |
| mixS SNR 5, p = 100 | 6.95 | 5% (21%) | 51% | -0.001 (0.001) | 0.46 |
| mixS SNR 5, p = 200 | 8.19 | 5% (19%) | 52% | -0.001 (0.001) | 0.98 |
| mixS SNR 5, n = 100 | 3.26 | 6% (26%) | 50% | -0.001 (0.001) | 0.04 |
| mixS SNR 5, rect. grid | 4.05 | 6% (25%) | 52% | -0.002 (0.001) | 0.17 |
| mixN SNR 2 | 4.07 | 3% (13%) | 52% | -0.001 (0.001) | 0.10 |
| mixN SNR 5 | 4.28 | 4% (13%) | 54% | -0.000 (0.000) | 0.03 |
| mixN SNR 10 | 4.38 | 6% (30%) | 55% | -0.000 (0.000) | 0.08 |
| mixD SNR 2 | 5.70 | 4% (12%) | 56% | -0.000 (0.000) | 0.01 |
| mixD SNR 5 | 5.99 | 5% (21%) | 62% | -0.000 (0.000) | 0.01 |
| mixD SNR 10 | 6.08 | 5% (24%) | 65% | 0.000 (0.000) | 0.00 |
| mixD SNR 20 | 6.11 | 6% (22%) | 70% | -0.000 (0.000) | 0.07 |
| mixD SNR 5, n = 200 | 4.67 | 5% (15%) | 55% | -0.002 (0.002) | 0.06 |
| mixD E98 | 7.58 | 5% (18%) | 58% | -0.000 (0.000) | 0.13 |

The CV errors differ, and the two anchors choose the same cell only about
half the time. On average the results are the same:
- the 1-SE rule's RPE differs by at most 0.002;
- both have no reversed signals and no bad twists;
- `"max"` keeps 0-1 more false positives.

`"max"` therefore does not improve this prior. `"median"` is the cleaner
choice here, because it gives every fold the same scale.

**(b) `beta` = the true signs, 0 on the nulls.** This is the package's usual
way to pass known signs, and here the anchor matters a lot.

**RPE of the 1-SE rule (anchored at each fit's tau = 0 row) by prior form and anchor**

| setting | adalasso_uni | plain suni2D 1-SE | true-sign prior, median (main study) 1-SE | beta = true signs, max: tau = 0 row | ... 1-SE | beta = true signs, median: 1-SE | beta = sample signs on the signals, max: 1-SE |
|---|---|---|---|---|---|---|---|
| mixS SNR 1 | 0.157 | 0.199 | 0.153 | 0.109 | 0.106 | 0.151 | 0.168 |
| mixS SNR 2 | 0.161 | 0.259 | 0.152 | 0.109 | 0.106 | 0.150 | 0.236 |
| mixS SNR 5 | 0.163 | 0.274 | 0.151 | 0.114 | 0.113 | 0.155 | 0.271 |
| mixS SNR 10 | 0.170 | 0.267 | 0.158 | 0.125 | 0.122 | 0.163 | 0.285 |
| mixS SNR 20 | 0.189 | 0.288 | 0.174 | 0.136 | 0.133 | 0.173 | 0.295 |
| mixS SNR 5, p = 100 | 0.223 | 0.347 | 0.219 | 0.129 | 0.128 | 0.309 | 0.337 |
| mixS SNR 5, p = 200 | 0.305 | 0.438 | 0.305 | 0.159 | 0.159 | 0.648 | 0.425 |
| mixS SNR 5, n = 100 | 0.417 | 0.597 | 0.387 | 0.267 | 0.259 | 0.360 | 0.544 |
| mixS SNR 5, rect. grid | 0.163 | 0.272 | 0.152 | 0.114 | 0.112 | 0.155 | 0.266 |
| mixN SNR 2 | 0.152 | 0.263 | 0.146 | 0.105 | 0.103 | 0.159 | 0.246 |
| mixN SNR 5 | 0.149 | 0.255 | 0.140 | 0.108 | 0.107 | 0.168 | 0.256 |
| mixN SNR 10 | 0.156 | 0.249 | 0.144 | 0.113 | 0.111 | 0.177 | 0.265 |
| mixD SNR 2 | 0.109 | 0.176 | 0.104 | 0.076 | 0.073 | 0.093 | 0.170 |
| mixD SNR 5 | 0.134 | 0.199 | 0.123 | 0.083 | 0.082 | 0.100 | 0.194 |
| mixD SNR 10 | 0.137 | 0.202 | 0.122 | 0.086 | 0.086 | 0.103 | 0.201 |
| mixD SNR 20 | 0.137 | 0.213 | 0.129 | 0.089 | 0.089 | 0.105 | 0.200 |
| mixD SNR 5, n = 200 | 0.308 | 0.428 | 0.288 | 0.209 | 0.202 | 0.251 | 0.408 |
| mixD E98 | 0.119 | 0.187 | 0.112 | 0.075 | 0.074 | 0.093 | 0.183 |

**Signs and support (selected settings)**

| setting | fit | model | RPE | reversed | bad twists | conflict signs (of 2) | signals at 0 | false positives |
|---|---|---|---|---|---|---|---|---|
| mixS SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.162 | 0.61 | 1.80 | 1.98 | 4.83 | 6.61 |
| mixS SNR 5 | plain suni2D | 1-SE rule | 0.274 | 0.06 | 0.12 | 1.85 | 5.84 | 5.21 |
| mixS SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.161 | 0.60 | 1.79 | 1.98 | 4.82 | 6.60 |
| mixS SNR 5 | true-sign prior, median | 1-SE rule | 0.151 | 0.00 | 0.00 | 1.98 | 5.58 | 5.48 |
| mixS SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.114 | 0.12 | 0.26 | 2.00 | 5.27 | 2.17 |
| mixS SNR 5 | beta = true signs, max | 1-SE rule | 0.113 | 0.00 | 0.00 | 2.00 | 5.41 | 2.02 |
| mixS SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.160 | 0.08 | 1.50 | 2.00 | 5.45 | 8.44 |
| mixS SNR 5 | beta = true signs, median | 1-SE rule | 0.155 | 0.00 | 0.00 | 2.00 | 5.50 | 7.08 |
| mixS SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.114 | 0.12 | 0.26 | 2.00 | 5.27 | 2.17 |
| mixS SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.271 | 0.00 | 0.00 | 1.93 | 5.75 | 1.75 |
| mixN SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.148 | 0.18 | 1.75 | 2.00 | 2.94 | 9.39 |
| mixN SNR 5 | plain suni2D | 1-SE rule | 0.255 | 0.03 | 0.14 | 1.92 | 3.39 | 7.80 |
| mixN SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.148 | 0.18 | 1.75 | 2.00 | 2.94 | 9.38 |
| mixN SNR 5 | true-sign prior, median | 1-SE rule | 0.140 | 0.00 | 0.00 | 2.00 | 3.21 | 7.86 |
| mixN SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.108 | 0.10 | 0.38 | 2.00 | 2.35 | 3.12 |
| mixN SNR 5 | beta = true signs, max | 1-SE rule | 0.107 | 0.00 | 0.00 | 2.00 | 2.45 | 2.84 |
| mixN SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.173 | 0.04 | 1.87 | 2.00 | 4.65 | 13.20 |
| mixN SNR 5 | beta = true signs, median | 1-SE rule | 0.168 | 0.00 | 0.00 | 2.00 | 4.70 | 11.32 |
| mixN SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.108 | 0.10 | 0.38 | 2.00 | 2.33 | 3.12 |
| mixN SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.256 | 0.00 | 0.00 | 1.98 | 2.62 | 2.50 |
| mixD SNR 5 | plain suni2D | tau = 0 row (CV min) | 0.134 | 1.70 | 4.96 | 2.00 | 3.08 | 11.80 |
| mixD SNR 5 | plain suni2D | 1-SE rule | 0.199 | 0.07 | 0.09 | 1.99 | 6.73 | 8.03 |
| mixD SNR 5 | true-sign prior, median | tau = 0 row (CV min) | 0.134 | 1.71 | 4.96 | 2.00 | 3.10 | 11.78 |
| mixD SNR 5 | true-sign prior, median | 1-SE rule | 0.123 | 0.00 | 0.00 | 2.00 | 4.96 | 8.58 |
| mixD SNR 5 | beta = true signs, max | tau = 0 row (CV min) | 0.083 | 0.17 | 0.39 | 2.00 | 3.10 | 2.15 |
| mixD SNR 5 | beta = true signs, max | 1-SE rule | 0.082 | 0.00 | 0.00 | 2.00 | 3.29 | 1.91 |
| mixD SNR 5 | beta = true signs, median | tau = 0 row (CV min) | 0.103 | 0.04 | 1.90 | 2.00 | 3.42 | 8.91 |
| mixD SNR 5 | beta = true signs, median | 1-SE rule | 0.100 | 0.00 | 0.00 | 2.00 | 3.48 | 7.02 |
| mixD SNR 5 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.083 | 0.17 | 0.39 | 2.00 | 3.09 | 2.15 |
| mixD SNR 5 | beta = sample signs on signals, max | 1-SE rule | 0.194 | 0.02 | 0.00 | 2.00 | 5.34 | 1.61 |
| mixD SNR 10 | plain suni2D | tau = 0 row (CV min) | 0.136 | 1.32 | 6.86 | 2.00 | 0.70 | 15.61 |
| mixD SNR 10 | plain suni2D | 1-SE rule | 0.202 | 0.10 | 0.24 | 2.00 | 3.89 | 9.65 |
| mixD SNR 10 | true-sign prior, median | tau = 0 row (CV min) | 0.136 | 1.31 | 6.89 | 2.00 | 0.70 | 15.65 |
| mixD SNR 10 | true-sign prior, median | 1-SE rule | 0.122 | 0.00 | 0.00 | 2.00 | 2.08 | 10.12 |
| mixD SNR 10 | beta = true signs, max | tau = 0 row (CV min) | 0.086 | 0.04 | 0.43 | 2.00 | 1.66 | 2.18 |
| mixD SNR 10 | beta = true signs, max | 1-SE rule | 0.086 | 0.00 | 0.00 | 2.00 | 1.73 | 1.78 |
| mixD SNR 10 | beta = true signs, median | tau = 0 row (CV min) | 0.106 | 0.01 | 2.50 | 2.00 | 1.74 | 9.12 |
| mixD SNR 10 | beta = true signs, median | 1-SE rule | 0.103 | 0.00 | 0.00 | 2.00 | 1.75 | 6.64 |
| mixD SNR 10 | beta = sample signs on signals, max | tau = 0 row (CV min) | 0.086 | 0.04 | 0.43 | 2.00 | 1.66 | 2.18 |
| mixD SNR 10 | beta = sample signs on signals, max | 1-SE rule | 0.201 | 0.00 | 0.00 | 2.00 | 2.92 | 1.48 |

- **With `"max"` (the default) this gives the best results of the study.** In
  every setting the 1-SE rule:
  - has an RPE 0.035-0.16 below adalasso_uni's;
  - has no reversed signals and no bad twists;
  - keeps both conflict signs (1.86 of 2 at SNR 1);
  - has 1.3-5.9 false positives instead of adalasso_uni's 6-18.
- **With `"median"` it is much worse.** The signals get the median absolute
  correlation, which is about a null's. Many nulls are then penalized less
  than the signals. At p = 100 and 200 the result is worse than
  adalasso_uni: 0.309 and 0.648 against 0.223 and 0.305.
- **Most of the `"max"` gain is support information, not sign
  information.** The zeros mark the nulls, and every signal gets the
  largest weight. The control has the same support information but sample
  signs, and its tau = 0 row is identical: 0.114 against adalasso_uni's
  0.163 in mixS SNR 5, and 0.083 against 0.134 in mixD SNR 5.
  - The true signs then remove the remaining reversals (up to 0.64 per
    replicate) and bad twists (0.2-0.6) at no RPE cost.
  - With sample signs, the 1-SE rule is drawn toward the marginal signs. In
    mixS SNR 5 its RPE rises from 0.114 to 0.271.

When the support is unknown, (b) is not available. The fair "signs only"
comparison is then the main study's prior, whose 1-SE rule is 0.001-0.031
below adalasso_uni.

## Files

| file | contents |
|---|---|
| [followup_lib.R](followup_lib.R) | extended grid, `cv_suni_prior2`, the sign-path analysis, one replicate (`run_rep_followup`) |
| [run_followup.R](run_followup.R) | resumable driver: `Rscript run_followup.R <settings or all> <reps> <ncores> <main_reps_dir> <out_dir>` |
| [argon/runjob_followup.txt](argon/runjob_followup.txt) | SGE job script (UI queue, 40 slots) |
| [summarize_followup.R](summarize_followup.R) | writes `results/*.csv` and `results/followup_summary.rds` |
| [q2_magnitude.R](q2_magnitude.R) | the size of true-signed values (`results/q2_magnitude.csv`) |
| [readme_tables_followup.R](readme_tables_followup.R) | the tables above (`results/readme_tables.md`) |
| [plot_followup.R](plot_followup.R) | `results/figures/fig_reversal_paths` (.pdf, .png) |
| [show_summary.R](show_summary.R) | prints the summary tables |
| `results/q1_gridend.csv`, `q1_rules.csv`, `q1_paired.csv` | Q1: grid-end diagnostics; every rule on both grids; paired differences |
| `results/q2_signals.csv`, `q2_magnitude.csv` | Q2: fates of the reversed signals |
| `results/q3_rules.csv`, `q3_paired.csv`, `q3_anchor_identity.csv` | Q3: every rule for every prior form; paired differences; the anchor comparison |

The 3,600 per-replicate files (840 MB) stay on Argon in
`/old_Users/zchen190/sulnet/sign_rashomon/followup/results/reps`. They hold
the extended-grid CV errors and metrics, the sign of every signal in every
cell, and the coefficient paths of the reversed signals. The summaries also
read the main study's files in `../results/reps`.
