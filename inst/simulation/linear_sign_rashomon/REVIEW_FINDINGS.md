# Review findings for `linear_sign_rashomon`

Review date: 30 November 2026

## Overall assessment

This folder contains a complete, carefully documented simulation program rather
than a single experiment. It has three parts: a designed Gaussian simulation, a
follow-up on grid length and coefficient sign paths, and a semi-synthetic screen
using correlations from real datasets. The code, saved summaries, and principal
claims are internally consistent. I found no result-invalidating error.

The strongest conclusion supported by the work is narrow but useful: in the
constructed high-collinearity, mostly low-dimensional settings, adalasso_uni can
estimate weak signals with the wrong sign. A suni2D Rashomon set often contains
models with substantially cleaner signs and almost the same population
prediction error. The practical anchored 1-SE rule also removes most wrong
signs, but usually by setting coefficients to zero and at a nontrivial prediction
cost. The advantage of penalizing sign twists rather than applying more global
shrinkage is clearest in `mixD`, where extra shrinkage discards independent weak
signals.

These results look reasonable from both the code and the outputs. They should
not be read as a general claim that suni2D flips wrong coefficients to their
correct nonzero values, or that it dominates adalasso_uni in arbitrary data.

## What has been done

### 1. Main designed simulation

The main study is defined by
[`sign_rashomon_settings.R`](sign_rashomon_settings.R), implemented in
[`sign_rashomon_lib.R`](sign_rashomon_lib.R), and run by
[`run_sign_rashomon.R`](run_sign_rashomon.R).

- There are 20 settings and 200 formal replicates per setting (replicates
  101-300), for 4,000 fitted replicate records. Replicates 1-24 were used for
  design exploration and excluded from the reported run.
- All designs are Gaussian with known block covariance. Coefficients are scaled
  so that population signal variance is one, which makes normalized population
  prediction error (RPE) available analytically rather than through a finite
  test set.
- Every design contains two sign-conflict blocks. It also contains highly
  collinear blocks that make weak coefficients susceptible to reversal.
- `mixS` has unequal same-sign coefficients in the collinear blocks, `mixN`
  adds within-block nulls, and `mixD` adds 15 independent weak signals so that
  indiscriminate extra shrinkage has a measurable cost.
- The methods are adalasso_uni, uniLasso with and without LOO, plain suni2D,
  and suni2D supplied with true signs but univariate magnitudes. All use the same
  folds. The custom adalasso and prior CV loops refit the first-stage information
  in every training fold.
- The analysis distinguishes reversed signals, good and bad sign twists,
  conflict signals retained with the correct sign, zeroed signals, false
  positives, and the fate of each wrong sign in the tau = 0 model.
- The Rashomon set is defined relative to the better endpoint baseline's CV
  minimum plus one SE. It is searched with practical 1-SE/1/2-SE rules and
  truth-dependent oracle rules. The README correctly identifies the oracle
  rules as descriptions of what the set contains, not deployable procedures.

The main summaries and figures are produced by
[`summarize_sign_rashomon.R`](summarize_sign_rashomon.R),
[`readme_tables.R`](readme_tables.R), and
[`plot_sign_rashomon.R`](plot_sign_rashomon.R). The compact retained record is
[`results/replicate_metrics.csv`](results/replicate_metrics.csv); the detailed
tables are in [`results/tables.md`](results/tables.md).

### 2. Follow-up study

The [`followup`](followup/) folder reruns the same data and folds for 18 settings
(3,600 replicates) and answers three questions:

1. What changes if the zeta grid is extended from `1e-4` to `1e-6` of its
   maximum?
2. Can a signal reversed by adalasso_uni ever cross zero and attain its true
   sign anywhere on the grid, and is that value materially nonzero?
3. How do `prior.anchor = "max"` and `"median"` behave for different forms of
   sign prior?

The implementation is in
[`followup/followup_lib.R`](followup/followup_lib.R), with summaries in
[`followup/results`](followup/results/). The follow-up also distinguishes
reversals whose sample univariate sign is correct (and therefore can be helped
by the sign penalty) from reversals whose univariate sign is itself wrong.

### 3. Semi-synthetic study

The [`semisynth`](semisynth/) folder tests whether the phenomenon survives more
realistic correlation structures.

- It retains 74 correlation matrices derived from real regression,
  classification, and sign-prior datasets.
- It creates 562 coefficient vectors and crosses them with two sample sizes and
  three SNRs, giving 3,372 designs.
- A 20-replicate screen (67,440 design-replicates) fits adalasso_uni and
  uniLasso.
- Sixteen selected designs are then evaluated on 20 new replicates each with
  the full main-study workflow. The pilot replicates do not overlap the screen,
  which prevents direct reuse of the selection data.

The generated covariance/configuration objects, aggregate screen, pilot
summaries, and tables are retained in
[`semisynth/results`](semisynth/results/).

## What problem the work focuses on

The central problem is the tension between prediction and coefficient-sign
interpretation in correlated regressions.

adalasso_uni uses univariate slopes to construct its adaptive weights but does
not constrain final coefficient signs. Under strong collinearity it can reverse
weak true signals. uniLasso prevents movement against the marginal/univariate
sign, but then cannot represent a real coefficient whose marginal sign conflicts
with its conditional sign. suni2D connects these endpoints: tau = 0 is the
adalasso_uni-type path and tau = Inf is sign constrained.

The study therefore asks whether the two-dimensional path contains a
"Rashomon" alternative: a model with essentially indistinguishable CV/prediction
performance but better signs. It also asks whether any benefit comes from the
sign-specific tau penalty or merely from selecting a more strongly shrunken
adalasso model, and how genuine prior sign information changes the answer.

## Main empirical findings

### Designed simulations

- adalasso_uni does reverse signals in the targeted regime. At SNR 5, the mean
  reversal counts are 0.66 for `mixS`, 0.19 for `mixN`, and 1.74 for `mixD`.
- uniLasso nearly eliminates reversals but usually drops the two conflict
  signals. At SNR 5 its RPE is 0.574, 0.721, and 0.573 in the three base
  families, versus 0.163, 0.149, and 0.134 for adalasso_uni.
- The best-sign member of the 1-SE set provides the clearest Rashomon result.
  At `mixD_snr5`, for example, it has RPE 0.134 versus 0.134 for adalasso_uni,
  while reducing reversals from 1.74 to 0.05 and bad twists from 5.13 to 0.08.
- The practical suni2D 1-SE rule is more conservative about signs but costs
  prediction accuracy. In `mixD_snr5` it reduces reversals from 1.74 to 0.07
  and bad twists from 5.13 to 0.09, with RPE increasing from 0.134 to 0.199.
  The 1/2-SE rule gives an intermediate tradeoff.
- Most "correction" is deletion, not a nonzero sign flip. In `mixD_snr5`, the
  anchored rule sends 315 of 340 baseline reversals to zero, 12 to their true
  sign, and leaves 13 reversed.
- In `mixS` and `mixN`, stronger adalasso shrinkage often cleans signs about as
  effectively as tau. In `mixD`, the two-dimensional route is more useful:
  at comparable risk it retains roughly 4-5 more true weak signals at low/moderate
  SNR, or removes more bad twists at high SNR. It also tends to retain more false
  positives.
- The true-sign-prior 1-SE fit has zero reversals and zero bad twists in all 20
  settings and lower mean RPE than adalasso_uni in every setting. The mean gain
  ranges from about 0.0006 to 0.030 RPE. This is an informed-prior benchmark,
  not an ordinary data-driven comparison.

### Follow-up

- Extending the zeta path changes little except where the original path is
  visibly truncated, especially `mixD` at SNR 10-20. The long path closes the
  tau = 0 endpoint gap at high SNR but slightly increases wrong signs because
  it permits less-shrunk fits.
- True sign crossings exist, especially at high SNR, but the values with good
  CV error are generally tiny. Within the 1-SE set only 0-8% of the tracked,
  fixable reversals reach at least one quarter of their true magnitude.
- With the main-study prior on every predictor, changing the anchor rescales the
  full-data path and has essentially no average benefit. With `beta` equal to
  true signs on signals and zero on nulls, `"max"` performs much better, but the
  zeros disclose the support; most of that gain is not sign information alone.

### Semi-synthetic results

- Sparse truths rarely produce reversed signals (means 0.02-0.18 depending on
  the coefficient family), although they can produce wrong-signed false
  positives.
- Dense normal and ridge-derived truths produce about two reversals per
  replicate. Reversals increase with collinearity: the mean rises from 0.35 at
  maximum VIF below 5 to 1.36 at maximum VIF at least 100.
- Most reversed dense coefficients are weakly identifiable under the study's
  population OLS-SE proxy; only about 0.2-0.3 reversals per replicate have
  a z-score of at least one.
- The 16-design pilot reproduces the sign-cleaning/prediction-cost tradeoff.
  Several economics/finance designs have a favorable point estimate relative
  to adalasso_uni's own 1-SE rule, but only 20 fresh replicates were used. The
  evidence is strongest for `Computers` and `equity_premium_macro`; two other
  reported differences are only about one Monte Carlo SE from zero.
- The true-sign-prior rule has zero wrong signs and lower mean RPE in all 16
  pilot designs. The paired RPE gains range from 0.004 to 0.226; one small gain
  (`GrowthData`) is not individually precise, so "all 16" is best read as a
  descriptive point-estimate statement.

## Verification performed

The following checks were run against the files in this folder.

- All 19 R scripts parse successfully.
- The main compact output has exactly 72,000 rows = 20 settings x 200
  replicates x 18 methods, with no duplicate `(setting, replicate, method)`
  keys. Every setting-method cell has all 200 replicates.
- Count metrics are nonnegative integers; RPE is finite/nonnegative; the
  saturation fraction is in `[0, 1]`; and the conflict count never exceeds two.
- Recomputing every retained mean and Monte Carlo SE from
  `replicate_metrics.csv` agrees with `summary_long.csv` to at most
  `5.0e-7` for means and `2.7e-8` for SEs, the expected effect of storing
  per-replicate metrics at six significant digits.
- Sign-fate totals balance exactly, and all reported probability/share columns
  lie in `[0, 1]`.
- Endpoint summaries contain 200 replicates per setting and zero recorded solver
  warnings. Every path-oracle risk is no larger than its selected-model risk.
- Follow-up result tables have their expected row counts and unique keys. A
  full-data refit reproduces the stored main-grid RPE grid exactly. Shared-cell
  CV errors are identical outside the rectangular-grid setting; there the
  maximum differences are 0.0018 for the plain fit and 0.0024 for the prior fit,
  consistent with the documented dependence of its tau grid/path traversal on
  the zeta range.
- Semi-synthetic configuration counts reproduce exactly: 74 sources, 562
  coefficient vectors, and 3,372 designs. The pilot has 16 designs x 20
  replicates x 13 retained models = 4,160 rows, with no duplicate keys.
- A fresh in-memory rerun of `mixS_snr5`, replicate 101, on repository commit
  `3afdd73` reproduced representative baseline and suni2D rule metrics in the
  saved CSV to a maximum difference of `4.9e-7`, with no model warning.
- The retained PNG figures were visually inspected. Their patterns agree with
  the tabular results and the selected example is consistent across the main
  and follow-up plots.

The recorded production environment was R 4.2.2, sulnet 0.4.2 at commit
`3afdd73`, glmnet 5.2, and uniLasso 2.11.

## Caveats and improvements

1. **Raw replicate files are not in this folder.** The main, follow-up, screen,
   and pilot per-replicate RDS files remain on Argon. The retained CSV/RDS
   summaries are internally consistent, and the smoke rerun is exact, but a
   complete end-to-end regeneration of every summary cannot be done from this
   folder alone. Archiving a small reproducibility subset plus checksums or a
   manifest for the remote files would strengthen the audit trail.
2. **The designed result is intentionally local.** Reversals were sought in
   `n > p`, rho at least 0.95, unequal-effect settings after exploratory design
   work. That demonstrates existence and mechanism; it does not estimate how
   frequently the issue occurs in general applications.
3. **Oracle and prior results need careful labeling.** The best-sign member
   uses the truth, and the true-sign prior supplies unavailable information.
   The existing READMEs mostly make this distinction well.
4. **Use the longer grid in the identified regime.** The default `1e-4` zeta
   grid is too short for high-SNR `mixD`; `lambda.factor = 1e-6` should be the
   default for similar low-dimensional, near-least-squares problems.
5. **The Q2 denominator is conditional.** Follow-up Q2 tables summarize only
   reversals whose sample univariate slope has the true sign. The prose explains
   this, but headings such as "reversed signals" can be misread as all
   reversals. For example, `mixD_snr5_n200` tracks 236 fixable reversals out of
   265 total. A heading such as "fixable reversed signals" would be clearer.
6. **The semi-synthetic pilot is exploratory.** It uses independent pilot
   replicates, which is good, but the designs were selected from a large screen
   and each pilot estimate has only 20 replicates. A larger confirmatory run on
   a frozen design list would support broader comparative claims.
7. **Endpoint equivalence is numerical, not literal.** The endpoint paths have
   the intended mathematical identities, but solvers, grids, and first-stage CV
   behavior differ. The long grid resolves the material high-SNR discrepancy;
   the remaining differences are small and are reported rather than hidden.
8. **Two reproducibility/presentation details could be tightened.** The stated
   predictor-rescaling invariance check has no retained script/output, and the
   left side of the legend in `followup/results/figures/fig_reversal_paths.png`
   is clipped. Neither affects the numerical conclusions.
9. **Stale-lock takeover is not fully atomic.** Initial task claims use atomic
   lock-directory creation, but two workers could theoretically take over the
   same stale lock simultaneously. The existing run shows no duplicate-key or
   corruption symptom, and writes are atomic, but stale takeover could be
   hardened by renaming/removing and reacquiring the lock atomically.

## Bottom line

The folder provides credible evidence for a sign-Rashomon phenomenon in its
targeted regime and a plausible mechanism for it. The most defensible practical
message is not that suni2D magically recovers reversed effects: it is that the
two-dimensional path can expose alternative models with similar predictive
risk and cleaner sign behavior, and in some designs it does so more selectively
than increasing the ordinary shrinkage penalty. The cost, false-positive
tradeoff, grid-length sensitivity, and dependence on prior information are all
visible in the saved outputs and should remain part of any presentation of the
result.
