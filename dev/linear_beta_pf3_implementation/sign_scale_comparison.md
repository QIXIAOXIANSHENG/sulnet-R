# Tuning prior magnitude and sign confidence using signs and CV only

**Tuning effective prior magnitude improved prediction substantially relative to the default calibration, and modestly outperformed `adalasso_uni` in this setting. Tuning relative sign confidence did not add a clear benefit, and the proposed `pf3` scaling still did not outperform the current penalty.** On 200 new paired datasets, tuning both controls gave mean exact test MSE 0.06305073 for the current penalty, 0.06305491 for the proposal, and 0.06313358 for adaptive lasso. The proposed-minus-current difference was +0.00000418, with a paired 95% interval [-0.00000146, +0.00000982].

## What this experiment knows

The fitting code receives X, Y, balanced ten-fold assignments, and the fixed external input `c(1, -1, rep(0, 18))`. This means a supplied positive direction for X1, a supplied negative direction for X2, and no supplied direction for the other 18 predictors. Zero inputs use marginal slopes; they do not exclude variables or tell the estimator that a coefficient is truly zero. No true coefficient magnitudes are supplied.

"Current" refers to the installed, SD-corrected Gaussian penalty. The proposal uses the same SD correction and first-stage weights, changing the interpretation of the disagreement factors.

The data-generating regime is unchanged: n=500, p=20, independent standard normal X1, Z, X3 through X20; X2=X1+Z; Y=X1-0.3 X2+epsilon, with independent Gaussian epsilon of SD 0.25. The simulation generator necessarily uses these coefficients. Fitting and model selection do not. They appear again only when evaluating already selected models.

This retains the earlier experiment's prior-information advantage: the two supplied signs happen to cover all true signals. Adaptive lasso does not receive these external signs. A gain over adaptive lasso therefore measures the performance of a procedure with that extra information. It would not establish the same gain when important signals have no supplied signs or supplied signs are wrong.

## Two scalar changes that cannot change the model family

Multiplying all nonzero input `beta` values by a positive number k does **not** change the current first stage:

```text
(k * beta_j) / median(abs(k * beta_supplied))
    = beta_j / median(abs(beta_supplied)).
```

Likewise, uniformly replacing `pf3` by h times `pf3` and tau by tau/h leaves the objective unchanged. When tau is tuned over the corresponding range, a common pf3 multiplier is redundant. Both identities were checked numerically for the current and proposed implementations; coefficient differences were at most 2.78e-17.

The earlier `pf3=1` comparison already had nonuniform *effective* factors under the proposal, because those factors were multiplied by the variable-specific standardized magnitudes. Nevertheless, it did not test different relative confidence inputs. This experiment does.

## The two meaningful controls

An experimental [wrapper](suniZTpath_scaled.r), with a [diff against the original](suniZTpath_scaled.patch), adds **prior.scale=k after median normalization and the SD-ratio conversion**. It multiplies only supplied-prior weights, then recomputes their offsets and transformed design. It does not change the original package or installed DLL. This additional control is necessary to vary the common effective magnitude; simply passing `beta=k*signs` cannot do so.

The confidence input is 1 for supplied signs and h for univariate fallback signs. Thus h varies *relative* confidence, including h=0, which removes the disagreement penalty for univariate signs. These are relative penalty weights, not calibrated probabilities.

Writing m=median(abs(sample correlations)), the standardized magnitudes are

```text
a_j(k) = k*m                for supplied unit signs
a_j(k) = abs(cor(X_j,Y))    for univariate fallback signs.
c_j(h) = 1                 for supplied signs
c_j(h) = h                 for univariate fallback signs.
```

All these quantities are recomputed on each training fold. Let b_j denote a standardized final coefficient and s_j the supplied or univariate direction. Both procedures use the same first-stage weights and L1 penalty. Their objectives are:

```text
Current:   loss + zeta*sum(|b_j|/a_j) + tau*sum(c_j/a_j * (-s_j*b_j)_+)
Proposed:  loss + zeta*sum(|b_j|/a_j) + tau*sum(c_j     * (-s_j*b_j)_+).
```

The proposal separates disagreement confidence from magnitude. It does not introduce a fundamentally new optimizer: the current solver can represent the proposed penalty by receiving `pf3=a*c`. The practical question is which restricted input rule and tuning procedure predicts better.

Example use of the experimental copy:

```r
source("dev/linear_beta_pf3_implementation/suniZTpath_scaled.r")
signs <- c(1, -1, rep(0, 18))
fit_fun <- make_scaled_fitter(prior_scale = k, confidence_mode = "proposed")
fit <- fit_fun(x, y, beta = signs,
              pf3 = ifelse(signs != 0, 1, h),
              zeta = zeta_grid, tau = tau_grid,
              method = "zeta_tau", standardize = FALSE)
```

k and h in this example must be chosen using the training/CV procedure, not the true coefficients. Large k is a relative regularization weight; it is not an estimated true coefficient magnitude.

There is also an equivalent implementation using the existing penalty-factor inputs. With `lambda2=0`, `standardize=FALSE`, an intercept, and the same absolute zeta/tau values, keep the original first-stage weights and use:

```r
supplied <- signs != 0
confidence <- ifelse(supplied, 1, h)
pf1_scaled <- ifelse(supplied, 1/k, 1)

# Current installed penalty: adjust both factors on supplied variables.
fit_current <- sulnet::suni2D(
  x, y, beta = signs, pf1 = pf1_scaled,
  pf3 = confidence * pf1_scaled,
  zeta = zeta_grid, tau = tau_grid, standardize = FALSE)

# Proposed confidence interpretation: adjust L1 factors only.
fit_proposed <- make_scaled_fitter(1, "proposed")(
  x, y, beta = signs, pf1 = pf1_scaled, pf3 = confidence,
  zeta = zeta_grid, tau = tau_grid, standardize = FALSE)
```

These produce the same reconstructed coefficients as multiplying supplied first-stage weights by k. The largest audited discrepancy was 4.17e-16. Thus an extra public `beta.scale` argument is optional; existing `pf1` can express the effective magnitude change. The explicit wrapper makes the changed weights visible and keeps the experimental controls easy to inspect.

## CV selection and independent confirmation

The primary candidates are k in {0.25, 1, 4, 16, 64, 256, 1024} and h in {0, 0.1, 1, 10}. For every k/h combination, both penalties receive a 62-by-28 zeta/tau grid. Positive zeta coordinates span the zero-model KKT bound down to 1e-6 of that bound in 61 logarithmic steps, plus exact zero. Positive tau coordinates span 10 times the factor-aware saturation bound down to 1e-6 of that bound in 27 logarithmic steps, plus exact zero. Absolute endpoints account for the actual transformed design and solver factors. The same relative grid rule is used for both penalties.

For each dataset, the minimum mean CV MSE selects among the candidates. All ties use deterministic enumeration order, with k=1 and h=1 listed first. We separately report:

- Default: k=1, h=1, tune zeta/tau.
- Confidence only: k=1, tune h and zeta/tau.
- Magnitude only: h=1, tune k and zeta/tau.
- Both: tune k, h, and zeta/tau.

No recovery metric or population prediction error enters selection. The truth-free fitting function is `fit_sign_policy(x, y, foldid, signs, config)` in [tune_sign_scales.R](tune_sign_scales.R). [summarize_sign_scales.R](summarize_sign_scales.R) evaluates its already saved selections afterward.

Fifty pilot datasets use seeds 180001-180050. The first three are also checked with 122-by-54 grids. Pilot inspection uses CV and coefficient stability, not prediction risk computed from truth. The primary grid and selection rule were frozen before evaluating **200 new datasets, seeds 930001-930200**. The final refinement and range-extension checks ran separately as numerical sensitivities; they did not change the frozen rule after confirmation began. Fold seed is data seed plus 10,000,000, and `sample(rep(1:10, each=50))` uses the Mersenne-Twister/Inversion/Rejection RNG settings. The fitting source and DLL hashes are saved in [source_hashes.csv](scale_results/source_hashes.csv).

First-stage quantities are recomputed in every training fold. Numerical absolute grids are derived on the full dataset and reused across folds, matching the preceding comparisons. Consequently, selected CV scores are not unbiased outer test-error estimates. The primary prediction assessment is exact population test MSE after fitting, including noise variance 0.0625:

```text
0.0625 + intercept^2 + (delta_1+delta_2)^2
       + delta_2^2 + sum(delta_3:20^2),
```

where delta is estimated minus true coefficients. Paired Monte Carlo SEs and 95% t intervals use independent datasets, not folds as independent simulation replicates.

## Results

| Procedure selected by CV | Mean CV MSE | Mean exact test MSE | Mean FP | Exact signed support |
|---|---:|---:|---:|---:|
| `adalasso_uni` | 0.06306942 | 0.06313358 | 1.375 | 113/200 (56.5%) |
| Current, default k=1/h=1 | 0.06402860 | 0.06415034 | 7.370 | 0/200 |
| Current, tune confidence only | 0.06402775 | 0.06415020 | 7.365 | 0/200 |
| Current, tune magnitude only | 0.06296754 | 0.06305019 | 0.970 | 143/200 (71.5%) |
| Current, tune both | 0.06296751 | 0.06305073 | 0.970 | 143/200 (71.5%) |
| Proposed, default k=1/h=1 | 0.06403055 | 0.06416298 | 7.420 | 0/200 |
| Proposed, tune confidence only | 0.06402987 | 0.06416499 | 7.395 | 0/200 |
| Proposed, tune magnitude only | 0.06296739 | 0.06305488 | 0.990 | 143/200 (71.5%) |
| Proposed, tune both | 0.06296736 | 0.06305491 | 0.990 | 143/200 (71.5%) |

All nine procedures selected both true signals with correct signs on all 200 datasets: TP=SC=2 and FN=WS=0. Their support errors were false positives. These rows use the same new datasets and folds, so they should be compared within this table rather than against the averages from the earlier 500-dataset batch.

| Paired test-MSE comparison | Mean difference | Paired 95% Monte Carlo interval |
|---|---:|---:|
| Current: confidence tuning minus default | -0.00000014 | [-0.00000194, +0.00000167] |
| Proposed: confidence tuning minus default | +0.00000201 | [-0.00001210, +0.00001612] |
| Current: magnitude tuning minus default | -0.00110015 | [-0.00119791, -0.00100239] |
| Proposed: magnitude tuning minus default | -0.00110810 | [-0.00120634, -0.00100985] |
| Current, both tuned, minus `adalasso_uni` | -0.00008285 | [-0.00013072, -0.00003498] |
| Proposed, both tuned, minus `adalasso_uni` | -0.00007867 | [-0.00012684, -0.00003050] |
| Proposed minus current, both tuned | +0.00000418 | [-0.00000146, +0.00000982] |

The fully tuned current penalty improved on adaptive lasso in 135/200 datasets; the proposal did so in 134/200. Their average advantages over adaptive lasso are small in total-MSE terms, approximately 0.13% and 0.12%, respectively. Adding confidence tuning to magnitude tuning changed test MSE by +0.000000537 for the current penalty and +0.000000032 for the proposal; neither interval excluded zero. The full paired table is in [paired_summary.csv](scale_results/summary/paired_summary.csv).

![Paired prediction differences](scale_results/summary/paired_prediction.png)

The [PDF version](scale_results/summary/paired_prediction.pdf) is available for export. Intervals are per-comparison Monte Carlo intervals, without adjustment for multiple comparisons.

The magnitude issue was consequential: every fully tuned fit chose k greater than one. Larger weights on supplied-sign variables reduce their relative L1 shrinkage, allowing CV to penalize the other predictors more strongly. This addresses the earlier median-magnitude bottleneck without supplying true coefficient sizes. The gain is already present with h fixed at one, under both definitions of the sign penalty.

The current and proposed fully tuned procedures returned coefficient vectors agreeing within 1e-6 on **192/200 datasets**. A tau=0 candidate attained their global minimum CV score within 1e-8 on 166/200 and 169/200 datasets, respectively. Thus most datasets did not require an active sign-disagreement penalty to achieve the selected CV minimum. The strongest positive tau is often the first member of a tied set; its selection alone does not establish a benefit from that penalty.

With both controls free, h=1 was selected in 195/200 current fits and 196/200 proposed fits. This is not evidence that h=1 is uniquely optimal: at the selected magnitude, all four h choices had minimum CV scores within 1e-8 in 166 and 169 datasets, respectively. At least two confidence choices were tied to that tolerance in 192 and 197 datasets. See [method agreement](scale_results/summary/method_agreement.csv) and [confidence ties](scale_results/summary/confidence_ties.csv).

The practical recommendation is to make the supplied-prior magnitude/L1 weighting tunable, using an explicit post-normalization scale or its equivalent `pf1` implementation. Keep confidence conceptually separate if that is the intended meaning of `pf3`, but this experiment does not justify claiming that the proposed scaling itself improves prediction. Do not replace CV with a fixed large k selected from these aggregate simulation results.

## Numerical checks and range sensitivity

At k=1 the new wrapper exactly reproduces both preceding implementations on the numerical audit. The post-normalization scale changes supplied weights by the requested factor. The maximum audited KKT violation was 1.12e-8. Joint predictor/response unit changes agreed to machine precision, and the proposed effective factors divided by standardized magnitudes reproduced the confidence inputs to 1.39e-17. See [numerical_audit.csv](scale_results/numerical_audit.csv).

Selected fits at k=1024 and 16384 were also refitted from a cold start with solver tolerance tightened from 1e-12 to 1e-14. Across three pilot datasets and both penalties, the largest coefficient change was 1.67e-7 and the largest fitted-value change was 3.35e-7; see [large_scale_tolerance.csv](scale_results/large_scale_tolerance.csv).

All 200 primary datasets completed all 56 magnitude/confidence/method configurations and ten-fold refits, with **zero fitting warnings, convergence failures, or incomplete grids**. Frozen fitting-source and DLL hashes matched at evaluation. Startup locale and package-build-version warnings were separate from fitting diagnostics. One refinement process reported a script-reading error after all three results had already been saved, following a metadata-only script update; the saved results were validated, and rerunning the pilot/refinement commands completed successfully. The confirmation fitting code remained frozen throughout.

None of the 200 adaptive-lasso CV minima reached either end of its 201-point lambda path; see [adaptive path boundaries](scale_results/summary/adaptive_path_boundaries.csv). The new zeta/tau grids include exact zero, so there is no omitted weaker positive endpoint beyond a selected zero penalty.

The finite primary magnitude range is supplemented by CV-only checks at k=4096 and 16384 wherever either tuned procedure reaches k=1024. These sensitivity fits are saved separately and do not replace the frozen primary selections. The endpoint procedure considers the same four h values under both penalties and never uses true coefficients to choose a model.

In the 50 pilots, the selected magnitude reached 1024 in 34 current fits and 35 proposed fits. Extending the magnitude range on the 35 affected datasets changed CV MSE by at most 0.00000253 and any coefficient by at most 0.000516. The denser zeta/tau grids on the first three pilots changed the fully tuned CV minima by at most 0.000000699 and their coefficients by at most 0.001135, preserving their selected k and h values. Large magnitude values are weakly identified on this flat part of the path; the experiment does not claim 1024 is a unique or globally optimal value.

The confirmation range checks covered **136 datasets**. Incorporating their CV-selected extensions changes the fully tuned mean test MSE to 0.06305066 for the current penalty and 0.06305491 for the proposal. The corresponding changes from the primary means are -7.33e-8 and -4.11e-9. An individual fit's test MSE changed by as much as 0.00009691, but all false-positive and exact-support outcomes were unchanged. The extended proposed-minus-current mean difference is +0.00000425, with interval [-0.00000149, +0.00000999]. Both advantages over adaptive lasso retain intervals below zero. The main conclusions therefore survive this wider range. See the [evaluated sensitivity](scale_results/confirmation_scale_boundary/evaluated_sensitivity.csv), [mean metrics](scale_results/confirmation_scale_boundary/mean_metrics.csv), and [paired intervals](scale_results/confirmation_scale_boundary/paired_summary.csv).

This experiment changes a common supplied-prior magnitude and a supplied-versus-univariate confidence ratio. It does not evaluate arbitrary per-variable confidence vectors, confidence estimated from external data, incorrect domain signs, or other simulation regimes. The wrapper supports only Gaussian zeta-tau fits with `standardize=FALSE` and explicit grids.

## Files and reproduction

All experimental files are under `dev/linear_beta_pf3_implementation`; original R/Fortran sources and the installed package are unchanged. Commands from the repository root:

```powershell
Rscript dev/linear_beta_pf3_implementation/audit_sign_scales.R
Rscript dev/linear_beta_pf3_implementation/tune_sign_scales.R pilot 1 50
Rscript dev/linear_beta_pf3_implementation/tune_sign_scales.R refine 1 3
Rscript dev/linear_beta_pf3_implementation/inspect_scale_pilot.R
Rscript dev/linear_beta_pf3_implementation/audit_scale_boundaries.R pilot
Rscript dev/linear_beta_pf3_implementation/audit_scale_tolerance.R
Rscript dev/linear_beta_pf3_implementation/tune_sign_scales.R freeze
Rscript dev/linear_beta_pf3_implementation/tune_sign_scales.R confirm 1 200
Rscript dev/linear_beta_pf3_implementation/summarize_sign_scales.R
Rscript dev/linear_beta_pf3_implementation/check_scale_baseline_bounds.R
Rscript dev/linear_beta_pf3_implementation/audit_scale_boundaries.R confirmation
Rscript dev/linear_beta_pf3_implementation/summarize_scale_boundaries.R
Rscript dev/linear_beta_pf3_implementation/plot_sign_scales.R
```

Disjoint ranges can run in separate R processes. Existing replicate files are reused. Results include [mean metrics](scale_results/summary/mean_metrics.csv), [paired differences](scale_results/summary/paired_summary.csv), [individual results](scale_results/summary/replicate_metrics.csv), [parameter selections](scale_results/summary/selection_frequencies.csv), [diagnostics](scale_results/summary/diagnostics.csv), and [representative coefficients](scale_results/summary/representative_coefficients.csv).
