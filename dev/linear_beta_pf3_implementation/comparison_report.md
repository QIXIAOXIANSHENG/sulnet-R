# Testing magnitude-scaled sign confidence against the SD-corrected baseline

**The proposed `pf3` scaling works as intended, but it did not clearly outperform your SD-corrected implementation in this regime.** Across 500 new paired datasets, the mean exact test-MSE difference (proposed minus corrected) was **+0.00000101**, with a 95% Monte Carlo interval **[−0.00000980, +0.00001182]**. The mean FP difference was **−0.062**, with interval **[−0.137, +0.013]**. Both methods had exactly the same oracle qualifying events. This supports the proposal's confidence interpretation, not an empirical accuracy or recovery improvement here.

The candidate is saved as [suniZTpath.r](suniZTpath.r), with a directly reviewable [diff](suniZTpath.patch) against [the original wrapper](../../R/suniZTpath.r). The original files, installed package, and relocated earlier experiment were not edited. This is an experimental Gaussian `zeta_tau` wrapper for `standardize = FALSE`, not a package-wide replacement.

A subsequent [sign-only scale-tuning experiment](sign_scale_comparison.md) lets CV choose the effective supplied-prior magnitude and the relative confidence in univariate signs. On 200 new datasets, tuning magnitude improved both penalties and gave a modest advantage over `adalasso_uni`; relative confidence tuning did not add a clear benefit. The proposed penalty still did not outperform the current penalty. That follow-up includes a separate experimental wrapper and an equivalent implementation using existing penalty factors.

## Exactly what was compared

Both methods use your installed `sulnet` **0.4.1**, including the added SD-ratio multiplier in `betaFIT.f90`. A numerical assertion verifies the installed native routine returns the expected corrected slopes. Both receive `beta = c(1, -1, rep(0, 18))` and `pf3 = rep(1, 20)`; their first-stage weights are identical.

Let wj be the corrected first-stage slope, aj=|wj| sd(Xj)/sd(Y) its dimensionless magnitude, sj its sign, and bj=gamma_j sd(Xj)/sd(Y) the standardized final coefficient. The only substantive fitting change is:

```r
# Corrected baseline: current installed wrapper
pf3_solver <- pf3_input

# Proposed wrapper
magnitude <- abs(betaFIT$beta) * sd_x / sd_y
pf3_solver <- magnitude * pf3_input
```

With unit `pf1` and no quadratic penalty, the objectives on the standardized coefficient scale are respectively

\[
\mathcal L(\gamma)+\zeta\sum_j\frac{|b_j|}{a_j}
+\tau\sum_j\frac{c_j}{a_j}(-s_jb_j)_+
\]

and

\[
\mathcal L(\gamma)+\zeta\sum_j\frac{|b_j|}{a_j}
+\tau\sum_jc_j(-s_jb_j)_+.
\]

Here cj is the same user-supplied `pf3_input` in both fits. The proposal removes adaptive magnitude from the coefficient-scale disagreement penalty; it does not change the L1 penalty. Confidence is fixed at one for every variable in the primary experiment. This isolates the proposed scaling rather than simultaneously changing which variables are trusted. Mixed confidence and non-unit beta magnitudes are checked algebraically and numerically, but are not a second replicated performance study.

The candidate is loaded into a private R function environment whose parent is the installed sulnet namespace. A private copy of `suni2D` resolves `suniZTpath` to the candidate. It uses the same native DLL and other functions as the corrected baseline. No namespace replacement, recompilation, or installation is performed.

## Data, selection rules, and prediction assessment

The data-generating regime is exactly the one identified previously:

\[
n=500,\ p=20,\quad X_1,Z,X_3,\ldots,X_{20}\overset{ind}{\sim}N(0,1),
\quad X_2=X_1+Z,
\]
\[
\beta^*=(1,-0.3,0,\ldots,0),\quad
Y=X\beta^*+\epsilon,\quad\epsilon\sim N(0,0.25^2).
\]

The noise is independent of all predictors, and observations are independent. X2 has population marginal slope +0.2 but conditional coefficient −0.3. This is a persistent omission setting for sign-constrained UniLasso. It is not a setting in which adaptive lasso reliably misses a signal.

The primary performance comparison uses each method's **ordinary minimum-CV-error pair**. Both methods use identical balanced 10-fold assignments. First-stage weights and the proposed effective factors are recomputed within every training fold. CV loss is held-out MSE; CV SE is the SD of ten fold losses divided by sqrt(10). Every dataset also stores the paired fold-level difference between the two selected models and its SE.

Selected CV scores are subject to tuning optimism. Therefore the main prediction assessment also uses **exact population test MSE**, calculated after fitting, without a finite random test sample. For an estimated coefficient error delta=gamma_hat−beta*,

\[
\operatorname{MSE}_{test}=0.25^2+\widehat\gamma_0^2+
(\delta_1+\delta_2)^2+\delta_2^2+\sum_{j=3}^{20}\delta_j^2.
\]

Truth is used here only for evaluation, not for CV selection. Across-replicate paired differences and Monte Carlo SEs measure variability across independently generated datasets, separately from within-dataset CV SEs.

The secondary analysis repeats the earlier **oracle existence criterion**: a failing baseline must admit a `suni2D` pair with CV MSE no larger than baseline minimum plus its fold-level SE, improved TP or SC without worsening the other, and either no FP increase or a strictly smaller Hamming error. TP, FN, FP, SC, WS, TPR, H, exact signed support, and the relative 1e−8 coefficient threshold are unchanged. The truth-selected pair and ordinary CV minimizer are reported separately. Neither method is given true coefficient magnitudes or told to exclude null variables; supplying signs only at the active locations is still oracle information.

The comparison additionally refits adaptive lasso with univariate weights, UniLasso with its default LOO first stage, and non-LOO UniLasso. Each complete estimator is refitted in each outer training fold. Their 201-point lambda paths and tolerances follow the earlier protocol.

## Pilot, grid calibration, and independent confirmation

Fifty pilot datasets reuse discovery seeds **160001–160050**. They are development checks, not new confirmation evidence. On this pilot, both corrected and proposed methods had **45/50 qualifying events** against either UniLasso variant. Their mean exact population MSEs at ordinary CV selection were 0.06435325 and 0.06435701. The paired difference was +0.00000377, with 95% Monte Carlo interval [−0.00000933, +0.00001686]. There was no clear pilot prediction advantage.

The rectangular grid retains the earlier frozen relative coordinates: **85 zeta values by 87 tau values**, including exact tau=0. All values are supplied explicitly. Zeta uses the same full-data zero-model KKT bound for both methods:

\[
\zeta_{max}=(1+10^{-9})\max_j|F_{cj}^Ty_c/n|.
\]

The tau endpoint must account for the actual solver factors. For each method, the rule is

\[
\tau_B=(1+10^{-6})\max_{j:q_j>0}
\frac{\sqrt{\overline{F_{cj}^2}}\sqrt{\overline{y_c^2}}}{q_j},
\]

where qj is its effective factor: cj for the baseline and aj cj for the proposal. The common dimensionless tau grid is multiplied by the appropriate tauB. It includes values through 10tauB and weak positive penalties, as well as zero. Using the same unexplained absolute tau range for the two methods would be unfair because their factor scales differ. For the proposal with all cj=1, tauB is simply the centered response mean square, up to the numerical margin.

Full-data numerical grids are reused in each fold, matching the earlier study's convention. Grid scaling is derived from observed data, not support-recovery outcomes. The ordinary CV mean is not an outer nested estimate of the entire grid-selection procedure; the analytic population MSE provides a separate evaluation of the final fit.

Three pilot datasets, the first three by seed, were checked on the earlier denser **145-by-147** refinement grid. The largest absolute change in selected CV MSE was **2.08e−9**, the largest coefficient change was **5.48e−8**, and all selected FP counts and oracle event indicators were unchanged. See [refinement_audit.csv](results/refinement_audit.csv). Both original and refined relative sequences are listed in [relative_grid_values.csv](results/relative_grid_values.csv).

The design, confidence vector, grid rule, method files, and **500 fresh confirmation seeds, 920001–920500**, were frozen before opening their outcomes. These seeds differ from both the original study's confirmation seeds and the pilot seeds. Fold seeds are data seeds plus 10,000,000; balanced folds use `sample(rep(1:10, each=50))` with explicit Mersenne-Twister/Inversion/Rejection RNG settings.

## Confirmation results

At ordinary minimum-CV selection:

| Method | Mean CV MSE | Mean exact test MSE | Mean TP / SC | Mean FP / H | Exact signed support |
|---|---:|---:|---:|---:|---:|
| Corrected beta, original pf3 | 0.06364060 | **0.06407864** | 2 / 2 | **7.234 / 7.234** | **0/500** |
| Corrected beta, proposed pf3 | 0.06364131 | **0.06407965** | 2 / 2 | **7.172 / 7.172** | **0/500** |
| Adaptive lasso, univariate weights | 0.06264805 | 0.06311928 | 2 / 2 | 1.214 / 1.214 | 301/500 |
| UniLasso LOO | 0.15337655 | 0.15352055 | 1 / 1 | 0.656 / 1.656 | 0/500 |
| UniLasso non-LOO | 0.15336033 | 0.15358827 | 1 / 1 | 0.774 / 1.774 | 0/500 |

Both `suni2D` versions selected both true signals with correct signs in every dataset (FN=WS=0, TPR=1), but their CV minimizers included many null variables. The proposed change did not solve that sparsity problem. Adaptive lasso did not meet the prompt's failure criterion in any confirmation dataset; that criterion does not count false positives alone as failure.

The paired differences, proposed minus corrected, were:

| Metric | Mean difference | Monte Carlo SE | 95% interval |
|---|---:|---:|---:|
| Exact population test MSE | +0.00000101 | 0.00000550 | [−0.00000980, +0.00001182] |
| Selected CV MSE | +0.00000071 | 0.00000201 | [−0.00000324, +0.00000467] |
| FP and signed-support Hamming error | −0.062 | 0.03794 | [−0.13654, +0.01254] |
| TP, FN, SC, WS, TPR, exact support | 0 | 0 | No differences |

FP decreased in 56 datasets, increased in 38, and was unchanged in 406. The selected coefficient vectors agreed within 1e−6 in **333/500** datasets. These results do not establish equivalence in every regime, but do not support a performance upgrade in this one.

The first confirmation dataset, seed 920001, illustrates why a single example can be misleading. There the proposal reduced FP from 14 to 9 and exact test MSE from 0.06503055 to 0.06412469. Its paired CV difference was −0.00007736 with fold-level SE 0.00052340. The population-level comparison across all 500 datasets is much less favorable than this individual example.

The earlier oracle existence analysis remains persistent under both implementations:

| Failing baseline | Corrected event count | Proposed event count | Wilson 95% CI, each method |
|---|---:|---:|---:|
| UniLasso LOO | **470/500 (94.0%)** | **470/500 (94.0%)** | **91.56%–95.77%** |
| UniLasso non-LOO | **469/500 (93.8%)** | **469/500 (93.8%)** | **91.33%–95.60%** |

The successful dataset identities were exactly the same, not merely the totals. Every event strictly improved both TP and SC and satisfied the stronger no-FP-increase condition. Every successful dataset also had a qualifying **tau=0** pair, so the event did not require a positive sign penalty under either implementation.

Against LOO UniLasso, the preferred oracle pair recovered exact support in 401/470 successful datasets for each implementation. Its average exact test MSE was 0.08428146 for both, and its mean FP count was 0.180851. These conditional, truth-selected summaries must not be interpreted as the behavior of ordinary CV selection. For non-LOO UniLasso, the analogous exact count was 401/469.

The complete tables, including all support metrics and exact-recovery indicators, are in [mean_metrics.csv](results/confirmation_summary/mean_metrics.csv), [replicate_metrics.csv](results/confirmation_summary/replicate_metrics.csv), [paired_summary.csv](results/confirmation_summary/paired_summary.csv), and [event_summary.csv](results/confirmation_summary/event_summary.csv). Event intervals are Wilson intervals; intervals for mean paired metric differences are t intervals across independent datasets.

![Paired CV-selected model comparison](results/confirmation_summary/paired_comparison.png)

Each point is one dataset. Points below the diagonal favor the proposal for prediction error and FP/H counts. The same seeds and folds are used on both axes.

## Why a performance improvement is not guaranteed

The two methods have identical first-stage weights and L1 penalties. Consequently, **tau=0 is exactly the same model path**. With strictly positive confidence, their fully sign-constrained limits are also the same. They differ only in how they move between those endpoints and in the corresponding training-fold penalties.

In this regime, the two strong active predictors have correct supplied signs, while the difficult issue for ordinary CV selection is inclusion of null variables. The proposed scaling does not change the adaptive L1 weights that govern much of this selection. It changes the penalty only for coefficients opposing their first-stage direction; it cannot directly penalize a false positive that agrees with that direction more strongly.

The two tau=0 paths agreed **exactly in coefficients and CV losses on all 500 datasets**. The minimum CV score was already attained on the saturated path, within 1e−8, in 275/500 corrected fits and 293/500 proposed fits. This substantial overlap with a shared endpoint helps explain the small difference between the methods. The grid search still evaluated all intermediate tau values for both methods.

The proposal therefore provides a clearer meaning for confidence per unit of standardized effect. That algebraic property does not by itself imply smaller prediction error, fewer false positives, or more oracle qualifying pairs. A claim about heterogeneous confidence, wrong external priors, or weak/ambiguous active signals would need a separately specified experiment.

The corrected baseline's results also should not be compared directly with the earlier 494/500 number as if they were the same experiment: the weights now include the SD correction, and the new confirmation seeds differ. For context, [calibration_context.csv](results/calibration_context.csv) compares the old and corrected calibrations on the same 50 pilot seeds, but the archived old screen used a coarser grid, so that table is not a clean estimate of the SD correction alone. The corrected-versus-proposed comparison in this report has identical grid construction rules and matched data.

A subsequent [matched before/after SD-ratio comparison](sd_ratio_comparison.md) reran the archived implementation on these same 500 confirmation datasets and fold assignments, using the same grid-construction rule. Mean exact test MSE was 0.06389991 before the correction, 0.06407864 after it, and 0.06311928 for `adalasso_uni`. Thus the SD correction slightly worsened prediction in this regime, although it corrected the interpretation of the supplied weights. The follow-up contains paired uncertainty estimates and reproduction files.

## Numerical checks and prototype limits

The numerical audit verified:

- The installed Gaussian routine applies the SD ratio to supplied priors.
- Effective factors equal standardized magnitude times confidence.
- Maximum candidate-grid KKT violation on the audited pilot was **4.04e−9**.
- The tau=0 and saturated paths match between the two methods on the audited pilot.
- Doubling confidence and halving tau leaves the fit unchanged.
- Predictor and response unit transformations preserve the appropriately transformed fits, with maximum discrepancies at approximately machine precision.
- Non-unit beta magnitudes and mixed confidences retain `pf3_solver / magnitude = confidence` exactly in the audit.
- A zero confidence for one predictor produces a zero disagreement factor for that predictor.
- Tightening the solver tolerance from 1e−12 to 1e−14 changed the audited interior fit by at most **1.79e−7** in coefficients.

See [numerical_audit.csv](results/numerical_audit.csv). Fitting uses `eps=1e-12`, `maxit=10000000`, unit `pf1`, zero quadratic penalty, and `standardize=FALSE` for both variants.

There were **zero fitting warnings, convergence failures, or incomplete grids** in the 500 primary confirmation datasets. R issued startup locale warnings and warnings that glmnet and uniLasso were built with slightly newer R versions; these are distinct from fitting failures.

Additional boundary checks were run without changing the frozen primary analysis. Selected weak-zeta boundaries were extended by four decades and to exact zeta=0 for both methods, keeping the tau grids fixed. The results are in [confirmation_weak_endpoint/summary.csv](results/confirmation_weak_endpoint/summary.csv). Twelve datasets required this check. The largest CV change was **0.00002642**, the largest population-MSE change was **0.00001697**, and the largest coefficient change was **0.000505**; all FP, Hamming, and exact-support outcomes were unchanged. Incorporating those numerical extensions changes the mean paired test-MSE difference only from +0.0000010091 to **+0.0000010083**, leaving the conclusion unchanged.

Twenty-two baseline CV minima lay at the weakest lambda endpoint. Extending those paths by four decades changed CV MSE by at most **6.27e−6** and coefficients by at most **0.000192**. All baseline support metrics and all corrected/proposed oracle event classifications were unchanged; see [baseline_endpoint_audit.csv](results/baseline_endpoint_audit.csv).

The candidate deliberately supports only **Gaussian zeta–tau with `standardize=FALSE`** and rejects other standardization settings. The simulation supplies tau grids calibrated to the new factors; the package's automatic tau-grid construction has not been updated by this one-file prototype. An entirely zero effective-confidence vector is rejected with an explanatory error because the current native solver requires a positive factor; a complete API would dispatch that case to the symmetric tau=0 path. Logistic fits and the lambda-alpha/sum-rate parameterizations are unchanged. Their penalty conventions need separate consideration before extending this interpretation of confidence.

The copied wrapper changes the user-facing meaning of `pf3` and returns `sign.confidence`, `standardized.magnitude`, and `pf3.effective` for inspection. It is not a backward-compatible drop-in replacement for all existing calls. The appropriate production decision remains separate from the performance comparison.

## Files and reproduction

The only candidate method file is [suniZTpath.r](suniZTpath.r). [compare_pf3.R](compare_pf3.R) loads it privately, imports unchanged helper function definitions from the relocated earlier study without running its obsolete bootstrap paths, and runs the matched experiment.

From the repository root:

```powershell
Rscript dev/linear_beta_pf3_implementation/compare_pf3.R pilot
Rscript dev/linear_beta_pf3_implementation/compare_pf3.R refine
Rscript dev/linear_beta_pf3_implementation/audit_candidate.R
Rscript dev/linear_beta_pf3_implementation/export_audits.R
Rscript dev/linear_beta_pf3_implementation/compare_pf3.R freeze
Rscript dev/linear_beta_pf3_implementation/compare_pf3.R confirm 1 500
Rscript dev/linear_beta_pf3_implementation/summarize_pf3.R pilot
Rscript dev/linear_beta_pf3_implementation/summarize_pf3.R confirmation
Rscript dev/linear_beta_pf3_implementation/audit_weak_endpoint.R pilot
Rscript dev/linear_beta_pf3_implementation/audit_weak_endpoint.R confirmation
Rscript dev/linear_beta_pf3_implementation/audit_baseline_paths.R
```

Disjoint confirmation ranges can run in separate R processes. Completed replicate files are reused. For an independent rerun of the same seeds, use an empty results directory in a fresh copy. The frozen configuration records installed DLL and source hashes; subsequent confirmation runs reject changed fitting code.

Every replicate saves its full CV/recovery grid, exact penalty coordinates, factors from the full fit and all ten training folds, baseline paths, selected coefficients and fold losses, and oracle qualifying indices. The first dataset additionally retains every full-data coefficient and fold-loss grid. [Source hashes](results/source_hashes.csv), [session information](results/sessionInfo.txt), [seeds](results/confirmation_summary/seeds.csv), and [fold assignments](results/confirmation_summary/fold_assignments.csv.gz) provide provenance. The first confirmation dataset, seed 920001, supplies the exported [coefficients](results/confirmation_summary/representative_coefficients.csv), [metrics](results/confirmation_summary/representative_metrics.csv), and [paired fold losses](results/confirmation_summary/representative_fold_losses.csv).

**Recommendation:** keep the SD-ratio correction because it makes the Gaussian prior calibration respect units. Do not adopt the additional `pf3` scaling solely on the expectation of better prediction or recovery from this simulation: that gain was not demonstrated. Adopt it only if confidence per unit of standardized coefficient is the intended penalty definition, with the documented API and grid changes. The remaining large false-positive count under ordinary CV points to the first-stage magnitude/L1 weighting and selection rule as unresolved issues; changing the disagreement penalty alone did not address them here.
