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

TABLE:Q1. Main grid (1e-4) -> extended grid (1e-6), plain suni2D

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

TABLE:Q1. The same for the true-sign prior fit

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

TABLE:Q2. Fate of each signal adalasso_uni reverses (main grid / extended grid)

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

TABLE:Q2. Reversed signals that do take the true sign somewhere (extended grid; medians)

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

TABLE:Q3a. Main-study prior (s_j |cor_j| on every predictor): anchor "max" vs "median"

The CV errors differ, and the two anchors choose the same cell only about
half the time. On average the results are the same:
- the 1-SE rule's RPE differs by at most 0.002;
- both have no reversed signals and no bad twists;
- `"max"` keeps 0-1 more false positives.

`"max"` therefore does not improve this prior. `"median"` is the cleaner
choice here, because it gives every fold the same scale.

**(b) `beta` = the true signs, 0 on the nulls.** This is the package's usual
way to pass known signs, and here the anchor matters a lot.

TABLE:Q3b. RPE of the 1-SE rule (anchored at each fit's tau = 0 row) by prior form and anchor

TABLE:Q3b. Signs and support (selected settings)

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
