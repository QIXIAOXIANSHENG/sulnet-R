# A persistent UniLasso support-recovery counterexample

This study follows [the requested protocol](prompt.txt), using the current working-tree `sulnet` source without changing its statistical methods. A reproducible regime was found for **UniLasso**, including both its default leave-one-out (LOO) first stage and the non-LOO variant. Adaptive lasso with univariate weights did not fail the stipulated criterion in the confirmation experiment. The result establishes the existence of a suitable oracle `suni2D` pair, not that ordinary CV will select that pair, nor that oracle signs outperform adaptive lasso.

The recommended regime is

\[
n=500,\quad p=20,\quad
X_1,Z,X_3,\ldots,X_{20}\overset{\mathrm{ind}}\sim N(0,1),\quad X_2=X_1+Z,
\]
\[
\beta^*=(1,-0.3,0,\ldots,0),\qquad
Y=X\beta^*+\epsilon,\quad \epsilon\sim N(0,0.25^2),
\]

independently across observations, with errors independent of the predictors. The true intercept is zero; every fitted method estimates an intercept. Inputs are used in these original units and `standardize = FALSE` throughout.

Here the population marginal slopes are **0.7 for X1 and +0.2 for X2**, although X2's true conditional coefficient is **−0.3**. The active correlation is \(1/\sqrt2\), signal variance is 0.58, and SNR is 9.28. A sign-constrained UniLasso cannot select a negative X2 coefficient when its sample marginal slope is positive. It generally omits X2 instead. In population, dropping X2 and refitting X1 raises irreducible prediction MSE from 0.0625 to 0.1525, so correcting the support can improve prediction as well.

## Independent confirmation

| Baseline | Baseline failures | Joint events | Frequency | 95% Wilson CI |
|---|---:|---:|---:|---:|
| UniLasso, default LOO | 500/500 | **494/500** | **98.8%** | **97.41%–99.45%** |
| UniLasso, non-LOO | 500/500 | **494/500** | **98.8%** | **97.41%–99.45%** |
| Adaptive lasso, univariate weights | 0/500 | 0/500 | 0% | 0%–0.76% |

Each event means that the baseline fails at its own minimum-CV tuning parameter and at least one point on the frozen `suni2D` grid meets **all** the requested prediction and recovery conditions. The 95% intervals are Wilson intervals for that joint event, not intervals conditional on baseline failure. A separate first-100-replicate check is supplied in [first100.csv](results/first100.csv); all 500 were specified before confirmation.

The first 100 confirmation replicates had **99 events** for each UniLasso variant (95% Wilson CI 94.55%–99.82%), exceeding the prompt's strong-persistence threshold. All 500 datasets had a positive sample marginal slope for X2. Every UniLasso failure was an omission: TP=SC=1, FN=1, WS=0. Every qualifying pair strictly improved **both TP and SC to 2**, without increasing FP. No H-only fallback with an FP increase was needed. The preferred qualifying fits recovered exact signed support in **460 of the 494 successful datasets** (460/500 over all confirmation datasets). They repaired 494 omissions, and zero selected wrong-sign coefficients.

For the 494 qualifying datasets, the mean paired CV difference against LOO UniLasso was **−0.07788265** (Monte Carlo SE across datasets 0.00076822); against non-LOO UniLasso it was **−0.07787044** (Monte Carlo SE 0.00076843). The largest CV increase was only 0.00028018 and 0.00029411, respectively, and passed the relevant baseline-derived SE tolerance. These across-dataset Monte Carlo SEs are separate from the paired fold-level SE reported for each individual dataset.

The distinction from practical CV selection is substantial:

| Selection rule | Datasets | Mean CV MSE | Mean TP / SC | Mean FP / H | Exact signed support |
|---|---:|---:|---:|---:|---:|
| Adaptive lasso, CV minimum | 500 | 0.062715 | 2 / 2 | 1.204 / 1.204 | 297/500 |
| UniLasso LOO, CV minimum | 500 | 0.152719 | 1 / 1 | 0.702 / 1.702 | 0/500 |
| UniLasso non-LOO, CV minimum | 500 | 0.152707 | 1 / 1 | 0.738 / 1.738 | 0/500 |
| Oracle-sign suni2D, **CV minimum** | 500 | 0.063476 | 2 / 2 | 5.992 / 5.992 | **4/500** |
| Oracle-sign suni2D, **truth-selected qualifying pair** | 494 qualifying | 0.074773 | 2 / 2 | 0.073 / 0.073 | **460/494** |

Thus passing the requested oracle existence criterion does not supply a practical way to select the sparse pair. Also, **tau=0 qualified in all 494 successful datasets**. Positive tau was not necessary for the confirmation result.

The selected `suni2D` results use truth to search the prediction-eligible grid. Their recovery rates must therefore be described as **oracle existence results**. [suni_cv_minimum_results.csv](results/suni_cv_minimum_results.csv) separately records the ordinary CV minimizer, and [mean_metrics.csv](results/mean_metrics.csv) distinguishes unconditional method averages from averages over qualifying datasets.

## What was screened

Each row below used 50 datasets and the initial 25-by-26 grid. All settings have p=20 and the same predictor construction. No screening seeds were reused for confirmation.

| n | beta2 | Noise SD | Discovery seeds | UniLasso failures / qualifying events | Non-LOO failures / events |
|---:|---:|---:|---|---:|---:|
| 100 | −0.5 | 0.5 | 110001–110050 | 32 / 14 | 25 / 11 |
| 100 | −0.3 | 0.5 | 120001–120050 | 50 / 12 | 50 / 13 |
| 300 | −0.3 | 0.5 | 130001–130050 | 50 / 26 | 50 / 26 |
| 100 | −0.3 | 0.25 | 140001–140050 | 50 / 24 | 50 / 26 |
| 200 | −0.3 | 0.25 | 150001–150050 | 50 / 43 | 50 / 43 |
| **500** | **−0.3** | **0.25** | **160001–160050** | **50 / 49** | **50 / 49** |
| 200 | −0.3 | 0.1 | 170001–170050 | 50 / 45 | 50 / 45 |

Adaptive lasso had zero failures in all seven screens. Every screening event also satisfied the stronger false-positive condition and strictly improved both TP and SC. The n=500, SD=0.25 setting was chosen for its high screening frequency while retaining moderate noise. The n=200 alternatives were not independently confirmed and should not be presented as established persistent regimes.

The requested starting design comes from the [UniLasso paper's counterexample](https://hdsr.mitpress.mit.edu/pub/3i97j340/release/4). There is a useful mathematical correction: with beta2=−0.5, \(\operatorname{Cov}(X_2,Y)=1-0.5(2)=0\), **not strictly positive**. Positive sample marginal coefficients can occur, but the population sign is at a boundary. Changing beta2 to −0.3 makes the disagreement structural rather than relying on a random marginal sign. The original design did not meet the persistence threshold in this screen.

## Implementation and CV audit

The adaptive-lasso implementation follows [compare_linear.R](../compare_linear.R): use univariate OLS slopes \(b_j\), fit lasso on \(X_j|b_j|\), and reconstruct original-scale coefficients. Its objective is squared-error loss plus \(\lambda\sum_j|\gamma_j|/|b_j|\). The exponent is one; signs are unrestricted. First-stage slopes are recomputed using each training fold.

`uniLasso` 2.11 is fitted through `uniLasso::uniLasso()`. The primary baseline uses its default `loo = TRUE`; the sensitivity baseline uses `loo = FALSE`. Both constrain second-stage coefficients to be nonnegative. With LOO enabled, its training features use leave-one-out univariate predictions, while final predictions on genuinely held-out rows use the reconstructed coefficients from the training data.

**CV required a different wrapper, not a different statistical estimator.** The installed `cv.uniLasso()` constructs its transformed design before passing it to `cv.glmnet()`. Consequently, other observations in a held-out fold can influence first-stage features, even with pointwise LOO. This experiment instead calls the unchanged estimator separately on each training set. Baselines and `suni2D` therefore receive the same honest outer 10 folds. Ordinary univariate weights, prior rescaling, and LOO features are all recomputed inside those training sets. Only the fixed oracle sign information is supplied externally.

Every fold has n/10 observations. The loss is held-out MSE; CV mean is the average of the ten fold losses, and its SE is `sd(fold_MSE)/sqrt(10)`. The paired difference uses `sd(suni_fold_MSE - baseline_fold_MSE)/sqrt(10)`. These are descriptive CV SEs; overlapping training sets and selection of a favorable oracle point mean they are not independent-test-set inferential guarantees.

The acceptance threshold is **baseline minimum CV mean + that baseline's fold-level SE**. It is not `lambda.1se` within either method. Full-data coefficients are scored using exactly the prompt's relative nonzero threshold; TP, FN, FP, SC, WS, TPR, H and exact recovery are saved for every grid cell.

The native `cv.suni2D()` reports an observation-level SE, documented in [cv.suni2D.r](../../../R/cv.suni2D.r), which is different from this fold-level SE. A representative audit gives 0.00835619 versus 0.02036527. Its CV **mean** agrees with the experiment's mean within 1.03e−8. We use the same fold-level convention for all methods.

Each baseline uses 201 explicit log-spaced lambdas from its transformed-design zero-model KKT bound down to one millionth of that bound. The same absolute lambda sequence is reused in all its folds. Early glmnet path truncation is disabled (`fdev=0`, `devmax=1`). Solver thresholds are 1e−12 with pass limits of 10 million. The final checks also inspect whether a selected baseline lambda lies on a path endpoint.

## What beta, zeta and tau actually mean

The Gaussian implementation in [suni2D.r](../../../R/suni2D.r), [suniZTpath.r](../../../R/suniZTpath.r), and [betaFIT.f90](../../../src/betaFIT.f90) gives the first-stage weights

\[
w_j=\begin{cases}
p_j\,m/\operatorname{median}_{k\in K}|p_k|,&j\in K,\\
\operatorname{Cor}(X_j,Y)s_Y/s_{X_j},&j\notin K,
\end{cases}
\qquad m=\operatorname{median}_{j:\,s_{X_j}>0}|\operatorname{Cor}(X_j,Y)|.
\]

Here K contains nonzero supplied priors. For the main experiment, `beta = c(1, -1, rep(0, 18))`. Thus w1=m, w2=−m, and the other variables use their fitted marginal slopes. No true coefficient magnitudes are supplied. **Zero priors mean fallback to a marginal fit, not exclusion.** Nevertheless, deciding which variables receive oracle signs uses knowledge of their active locations; this is a support-targeted oracle intervention, not information available to an ordinary user. The 18 null variables remain eligible for selection.

The transformed predictors are \(F_{ij}=X_{ij}w_j+w_{0j}\), with \(w_{0j}=\bar Y-\bar X_jw_j\). The final coefficients are \(\gamma_j=w_j\theta_j\), and the intercept includes the first-stage offsets. With unit penalty factors, no quadratic penalty, and no standardization, the actual native coordinate updates minimize

\[
\frac{1}{2n}\|Y-\theta_0-F\theta\|^2+
\zeta\sum_j|\theta_j|+\tau\sum_j(-\theta_j)_+.
\]

The thresholds are zeta for positive theta and zeta+tau for negative theta. There is no hidden multiplication of these supplied penalties by n. In original coefficient units this is

\[
\frac{1}{2n}\|Y-\gamma_0-X\gamma\|^2+
\sum_j\frac{\zeta}{|w_j|}|\gamma_j|+
\sum_j\frac{\tau}{|w_j|}(-\operatorname{sign}(w_j)\gamma_j)_+.
\]

Consequently, beta affects **adaptive shrinkage and orientation**, not just sign. Tau=0 gives a weighted lasso, and sufficiently large tau gives the corresponding sign-constrained fit. With the supplied oracle weights, these are not the original univariate-weight adaptive-lasso and UniLasso baselines. With no priors, tau=0 corresponds to adaptive lasso, and the large-tau limit corresponds to non-LOO UniLasso, subject to the same preprocessing and numerical grids.

## Grid construction and refinement

Let Fc and yc be the centered transformed design and response on the full data. The endpoints are computed from the actual implementation's returned weights:

\[
z_{\max}=(1+10^{-9})\max_j|F_{cj}^{T}y_c/n|,
\qquad
t_B=(1+10^{-6})\max_j\sqrt{\overline{F_{cj}^2}}\sqrt{\overline{y_c^2}}.
\]

The first is the common zero-model KKT bound. The second is a conservative saturation bound: the nonnegative-lasso residual norm is at most the null residual norm, and Cauchy–Schwarz bounds every residual correlation by tB. Thus tau≥tB already reaches the sign-constrained solution for every zeta≥0 on the full data. This gives an explained, solution-based upper endpoint without needing true coefficients. As in the package CV wrapper, numerical grids are derived from full data and reused inside folds; this is standard path construction, not an outer nested estimate of the full tuning procedure.

The initial relative grids were

\[
\zeta/z_{\max}\in\{10^{-5k/24}:k=0,\ldots,24\},\quad
\tau/t_B\in\{10^{-5k/24}:k=0,\ldots,24\}\cup\{0\}.
\]

They contain 25 log-spaced positive values on each axis, plus the symmetric tau=0 endpoint, and range from the zero model to weak regularization. The saturated upper tau boundary was expanded to 10tB; additional low endpoints 10−6tB and 10−7tB were included. The exact tau=0 boundary cannot be extended toward negative tau. Expanding above saturation did not change coefficients; a numerical check gives maximum difference 4.16e−17. No preferred zeta lay on the global zeta boundary.

Using only the 50 discovery datasets for the selected regime, the ranges of their best qualifying positive coordinates were enlarged by one initial log step. The fixed local relative intervals are

\[
\zeta/z_{\max}\in[0.00825404185,0.237137371],\quad
\tau/t_B\in[0.0000161559810,0.618965819].
\]

Each was filled with 31, then 61, then 121 log-spaced values and combined with the broad expanded grid. The resulting complete grids have dimensions 55×57, 85×87, and 145×147. All refinements used discovery seed 160001, the first dataset in that screen, not a cherry-picked confirmation dataset.

| Discovery grid | CV MSE at preferred qualifying pair | TP / SC / FP / H |
|---|---:|---|
| Initial 25×26 | 0.06612579 | 2 / 2 / 0 / 0 |
| Expanded 25×29 | 0.06612579 | 2 / 2 / 0 / 0 |
| Local 31 union, 55×57 | 0.06592445 | 2 / 2 / 0 / 0 |
| Local 61 union, 85×87 | 0.06589440 | 2 / 2 / 0 / 0 |
| Local 121 union, 145×147 | 0.06589440 | 2 / 2 / 0 / 0 |

The last two best fits differ by 2.21e−10 in CV MSE and 6.11e−9 in coefficients. Tau itself is not uniquely determined on a plateau of equivalent solutions. The **85×87 rule was frozen before any confirmation seeds were evaluated**, including the relative endpoints, scaling formula and tie-break rule. No confirmation grid was redesigned using true coefficients. Grid adaptation during confirmation consists only of multiplying these fixed relative values by the observed KKT scales.

All original and refined numerical values are in [grid_values.csv](results/grid_values.csv); [frozen_grid_relative.csv](results/frozen_grid_relative.csv) lists every final relative value. Every replicate's exact absolute grid, all grid-cell losses and recovery metrics, baseline paths, and qualifying cell indices are retained in its RDS file. [stability.csv](results/refinement/stability.csv) records the refinement comparison. The preferred pair minimizes H among qualifying models after preferring no FP increase, then maximizes SC and TP, then minimizes CV; the remaining tie-break favors an interior tau on a plateau.

## A representative dataset, chosen without searching confirmation seeds

This is **the first confirmation replicate**, data seed 910001 and fold seed 10910001. Its sample marginal slopes are +0.715665 and +0.204929. The supplied oracle weights become +0.0285784 and −0.0285784. Its grid scales are zmax=0.02205621 and tB=0.06382682.

| Model | CV mean | CV SE | TP | FN | FP | SC | WS | TPR | H | Exact |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Adaptive lasso, CV minimum | 0.0660310 | 0.0044830 | 2 | 0 | 0 | 2 | 0 | 1 | 0 | Yes |
| UniLasso LOO, CV minimum | 0.1654330 | 0.0102319 | 1 | 1 | 1 | 1 | 0 | 0.5 | 2 | No |
| UniLasso non-LOO, CV minimum | 0.1655244 | 0.0102626 | 1 | 1 | 1 | 1 | 0 | 0.5 | 2 | No |
| Oracle suni2D qualifying pair | 0.1125394 | 0.0203653 | 2 | 0 | 0 | 2 | 0 | 1 | 0 | Yes |

The qualifying pair is **zeta=0.002672171, tau=0.001375107**. The LOO baseline tolerance is 0.17566494, so the pair clears it comfortably. The paired fold difference is **−0.05289365**, SE **0.01593528**, against LOO UniLasso. Against non-LOO UniLasso it is **−0.05298506**, SE **0.01590784**. Lower values favor `suni2D`. At the same zeta, tau=0 and tau=0.06382682 also qualify with the same recovery and CV MSE to seven decimal places; the reported pair is not an isolated favorable cell.

The oracle fit's intercept is −0.0114830 and its slopes are **(0.7564029, −0.1343794, 0, …, 0)**. It changes the omitted X2 into a selected negative signal and removes a false positive. It does not correct an already selected wrong-sign signal in this example. Coefficients remain biased by regularization even though signed support is exact. [representative_coefficients.csv](results/representative_coefficients.csv) contains all coefficients for every baseline and this pair; [representative_fold_losses.csv](results/representative_fold_losses.csv) contains the ten paired losses.

![CV loss and recovery heatmaps](results/representative_heatmaps.png)

These panels zoom into the relevant part of the **fixed** grid; blue boundaries show qualifying regions against LOO UniLasso, and the cross marks the reported pair. Tau=0 is omitted from logarithmic axes but included in the numerical search. The [PDF](results/representative_heatmaps.pdf) is available for export. [representative_grid.csv](results/representative_grid.csv) gives all 7,395 cells, including separate qualifying flags for each baseline.

## What this says about the median-correlation rescaling

**The idea of a soft univariate sign preference is reasonable; the current Gaussian calibration mixes units.** For an unspecified variable, wj has slope units (response/predictor), while a supplied unit sign receives the dimensionless number m. This is not a numerical solver error, but it makes an ostensibly sign-based intervention depend on measurement units and also changes how heavily the variable is penalized.

The unit audit in [first_stage_unit_sensitivity.csv](results/first_stage_unit_sensitivity.csv) makes this concrete. Multiplying Y by 10 leaves supplied sign weights unchanged while multiplying unspecified slopes by 10. Multiplying X2 by 10 leaves its supplied weight unchanged rather than dividing it by 10. There is generally no single rescaling of zeta and tau that compensates for these different changes across supplied and unspecified variables.

A minimally coherent calibration for standardized prior values would be

\[
w_j=\frac{s_Y}{s_{X_j}}\,
\frac{m\,p_j}{\operatorname{median}_{k\in K}|p_k|},\qquad j\in K,
\]

while retaining the current marginal slope for unspecified variables. This puts both groups on slope units and makes transformations of predictor/response units coherent. It is a recommendation, **not a change used in these results**. It does not resolve every issue with using a median correlation as a prior-strength scale.

Three further distinctions matter for your proposed use:

1. **Sign, magnitude, and confidence should be separable.** Replacing a marginal slope by a common small weight can greatly increase the L1 penalty on a strongly associated variable. In the representative data, X1's weight changes from 0.715665 to 0.0285784, increasing its coefficient-scale L1 penalty about 25-fold at a fixed zeta. This explains why the oracle fit can have correct support but worse prediction than adaptive lasso. A clearer future API would separate sign priors, adaptive magnitude weights, and sign-penalty confidence. Keeping marginal magnitude while replacing only direction isolates a sign intervention, but near-zero marginal slopes then need a deliberate floor or alternative magnitude rule to rescue suppressor variables.
2. **The median depends on the predictor collection and sampling noise.** With a majority of population-null marginal correlations, the population median is zero and the sample median is typically of order n−1/2. Adding null predictors, changing folds, or increasing n changes the calibration. With partial priors, supplied weights can shrink relative to unspecified variables with nonzero population marginal slopes. A positive, documented magnitude scale and treatment of near-zero medians deserve explicit design decisions.
3. **An ambiguous marginal sign should have a weak penalty, not be treated as established conditional knowledge.** Your soft tau mechanism accommodates this in principle. Per-variable `pf3` can reduce or remove the disagreement penalty for uncertain signs while allowing stronger guidance for trusted domain signs. Univariate signs can be useful defaults, but suppression means they cannot generally be read as conditional or causal signs.

The representative ablations reinforce these distinctions. Without supplied priors, a qualifying tau=0 fit has CV MSE **0.0660406** and exact support. Supplying a negative prior only for X2, retaining the default marginal treatment elsewhere, admits an exact-support pair with CV MSE **0.0702880**. Supplying priors for both active variables gives the reported **0.1125394**. These are single-dataset existence comparisons, not independently confirmed rankings of prior strategies. All were fitted with the unchanged implementation.

Thus this experiment supports allowing an escape from a wrong marginal sign constraint. It does **not** establish that adding oracle priors improves over unconstrained adaptive lasso, or that an interior tau is necessary. Even with the main oracle weights, tau=0 qualifies on the representative dataset. Any claim specifically about the value of positive tau would need a different experiment comparing the same first-stage weights at tau=0, finite tau and saturation.

## Numerical limitations and reproducibility

There were **zero fitting warnings or convergence failures in the 500 confirmation replicates**, and all requested grid cells were computed. Six datasets had no qualifying pair under the frozen rule and remain counted as failures of the joint event; they were not replaced or retuned.

Sixteen of the 1,500 baseline CV minima lay at the weakest lambda endpoint (14 LOO UniLasso, 2 adaptive lasso). A separate post-confirmation numerical audit extended those paths by four more decades, without modifying the frozen primary analysis. The largest CV change was 7.76e−6 and the largest coefficient change 0.000315. **Every support metric and every joint-event classification was unchanged.** See [baseline_endpoint_audit.csv](results/baseline_endpoint_audit.csv); this checks that path truncation did not manufacture the result.

The numerical audit found maximum full-grid KKT violation **3.95e−9**, tau=0 disagreement with independently fitted glmnet coefficients **6.57e−7**, and a tighter-tolerance change of **7.07e−9** in selected CV MSE. The detailed checks are in [numerical_audit.csv](results/numerical_audit.csv).

A small input-handling defect was also reproduced: vector NA priors fall back to data-derived slopes, but a list prior containing NA reaches the native routine and fails with `NA/NaN/Inf in foreign function call (arg 6)`. This contradicts the general documented NA fallback. The experiment uses finite vector priors, so it is unaffected; no core code was changed. R also issued startup locale warnings and warnings that glmnet/uniLasso were built under slightly newer R versions. These are distinct from convergence warnings. Rtools compilation required running outside the process sandbox because its signal pipes were blocked; compilation was isolated from the repository's source artifacts and installed user packages.

Run these commands from the repository root:

```powershell
Rscript inst/simulation/linear_rashomon_setting/bootstrap.R
Rscript inst/simulation/linear_rashomon_setting/rashomon.R screen
Rscript inst/simulation/linear_rashomon_setting/rashomon.R screen_more
Rscript inst/simulation/linear_rashomon_setting/rashomon.R screen_final
Rscript inst/simulation/linear_rashomon_setting/rashomon.R refine
Rscript inst/simulation/linear_rashomon_setting/rashomon.R confirm 1 500
Rscript inst/simulation/linear_rashomon_setting/audit.R
Rscript inst/simulation/linear_rashomon_setting/audit_baseline_endpoints.R
Rscript inst/simulation/linear_rashomon_setting/export_results.R
```

Scripts resume completed RDS files. To recompute everything, use a fresh checkout/copy with an empty study `results` directory. Runtime dependencies are R, Rtools on Windows, glmnet, uniLasso and the dependencies in the package DESCRIPTION. [bootstrap.R](bootstrap.R) builds the exact working-tree sulnet methods into an ignored local `.runtime` directory. [method_source_hashes.csv](results/method_source_hashes.csv) and [sessionInfo.txt](results/sessionInfo.txt) record source and environment provenance.

Confirmation data seeds are **910001–910500**. Every fold seed is its data seed plus 10,000,000; folds are generated once with `sample(rep(1:10, each=n/10))` and reused for every method and grid point. The generator explicitly sets Mersenne-Twister, Inversion and Rejection RNG algorithms. The pilot reuses discovery seed 110001; it is not an extra independent replicate. All discovery and confirmation seeds and design parameters are in [seed_manifest.csv](results/seed_manifest.csv), and exact assignments are in [fold_assignments.csv.gz](results/fold_assignments.csv.gz).

The report's conclusion is specific: a reproducible **UniLasso omission** regime exists, and the frozen oracle `suni2D` grid repeatedly repairs that omission while satisfying the baseline-derived prediction tolerance and controlling false positives. The current beta rescaling is adequate to demonstrate this existence result, but separating sign guidance from magnitude weighting and making the Gaussian prior calibration respect units would make the implementation easier to interpret and use.
