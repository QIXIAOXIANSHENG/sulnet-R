# Sign priors in sparse regression: prediction, coefficient error, and sign recovery

2 December 2026

When two models predict about equally well, do they give equally credible coefficient signs? In the main Gaussian experiment, suni2D supplied with the true directions retained both negative effects that appeared positive marginally. It reversed no signals and had lower mean prediction and coefficient error than the adaptive lasso. When a quarter of the supplied directions were flipped in the m6 experiment, choosing a suni2D fit for agreement with those labels still recovered all 12 true directions inside the matched baseline cutoff in 61 of 200 replicates. On observed outcomes, where only subject-matter directions are available, the clearest example is cigarette demand. The theory-guided 1-SE fit retained a positive neighboring-state price effect on all 100 splits and matched lasso's prediction error within one paired SE. The simulated outcomes let us score signs against truth. For the observed outcomes, we can check agreement with economic expectations and measure held-out error.

| Study | What comes from observations? | What can be checked? |
|---|---|---|
| [1. Fully synthetic simulation](#fully-synthetic-simulation) | Nothing. The predictor distribution, coefficients and noise are specified. | Exact population prediction risk, coefficient error and recovery of positive, negative and zero effects. |
| [2. Semi-synthetic simulations](#semi-synthetic-simulations) | An empirical correlation matrix in the pilot (a small exploratory simulation), or the actual predictor rows and outcome-calibrated coefficients in the 22-dataset study. New responses are drawn. | Sign recovery and prediction against a known mean or probability under the chosen generating model. |
| [3. Sensitivity to incorrect prior signs](#sensitivity-to-incorrect-prior-signs) | Two synthetic designs and two observed predictor matrices. In each, the experimenter controls which supplied signs are wrong. | Frequency of meeting the baseline CV cutoff, correctly recovered signals and the cost of enforcing wrong directions. |
| [4. Observed-outcome comparison](#observed-outcome-comparison) | Both predictors and outcomes are observed. | Held-out prediction, agreement with the stated prior and frequency of retaining a coefficient across splits. |

For each dataset and experiment, the companion inventory lists which baselines were fitted, which 1-SE selections were saved, and which comparisons required replaying the original replicates. [Baseline comparison coverage](sign_prior_comparison_coverage.md)

Throughout, $\gamma$ denotes the **true conditional slopes**, $\hat\gamma$ the fitted slopes, and $\beta$ the **prior vector passed to suni2D**. The simulation scripts store the generating truth in a field called `beta`. A prior direction $s_j=0$ means “no direction supplied.” A true coefficient $\gamma_j=0$ means the predictor is a null. Those two zeros have different implications.

## Fully synthetic simulation

### Building the predictors, coefficients and response

The main example, `mixD_snr5`, has $n=500$ independent training observations and $p=60$ predictors. Each row has distribution $N(0,\Sigma)$. Within a block of correlation $\rho$, draw a common $F_i$ and independent $Z_{ij}$, all standard normal, and set $X_{ij}=\sqrt{\rho}\,F_i+\sqrt{1-\rho}\,Z_{ij}$. Blocks are independent and each column has population variance one. The table specifies all 60 coordinates in their generation order. [Design definitions](../linear_sign_rashomon/sign_rashomon_settings.R) · [Generator](../linear_sign_rashomon/sign_rashomon_lib.R)

| Columns | Block construction | Raw coefficient pattern $c$ | What the block tests |
|---|---|---|---|
| 1–8 | Two independent groups of 4, $\rho=0.50$ | $(2,2,2,-2)$ in each | Each negative conditional effect has a positive population marginal slope. |
| 9–23 | Three independent groups of 5, $\rho=0.95$ | $(1,0.5,0.5,0.5,0.5)$ in each | Weak positive effects can change sign while a correlated neighbor absorbs much of the change in prediction. |
| 24–38 | 15 independent predictors | $0.4$ each | Increasing shrinkage to remove reversals can also delete genuine weak effects elsewhere. |
| 39–60 | 22 independent predictors | $0$ each | Selecting one is a false positive, in either direction. |

Set $\gamma=c/\sqrt{c^\top\Sigma c}$, so $\operatorname{Var}(X_i^\top\gamma)=1$. Here the divisor is 7.7685. The two negative slopes are each −0.25745, yet their population marginal slopes are +0.12872. Of the other slopes, 36 are positive and 22 are zero. Independently draw $\epsilon_i\sim N(0,1)$ and set $y_i=X_i^\top\gamma+\sigma\epsilon_i$ with intercept zero and $\sigma=1/\sqrt{\mathrm{SNR}}$. At SNR 5, $\sigma=0.44721$ and $\sigma^2=0.2$. An estimator may still fit a nonzero intercept.

The three design families share the two conflict blocks. Each setting uses 200 evaluation replicates (101–300), with shared ten-fold cross-validation (CV) across methods. Replicates 1–24 informed the design choice and were excluded from evaluation. Within a family's SNR sweep the predictors, standard-normal errors and folds are paired. [Settings and seeds](../linear_sign_rashomon/sign_rashomon_settings.R) · [Full results for 20 settings](../linear_sign_rashomon/results/tables.md)

| Family | Base $n,p$ | Raw pattern in each five-variable block | Other signals | SNR sweep |
|---|---|---|---|---|
| mixS | 200, 50 | $(1,.5,.5,.5,.5)$ | None | 1, 2, 5, 10, 20 |
| mixN | 200, 50 | $(1,.5,.5,0,0)$ | None | 2, 5, 10 |
| mixD | 500, 60 | $(1,.5,.5,.5,.5)$ | 15 independent weak effects | 2, 5, 10, 20 |

Additional settings vary $n$, $p$, the penalty grid, and the five-variable blocks (equal coefficients and $\rho=0.98$). The larger conflict coefficients in the main design serve a purpose. Forcing one weak five-variable-block slope to zero costs only 0.0013 RPE after reoptimizing all remaining slopes. Forcing one negative conflict slope to zero costs 0.207. The population omission cost is $\gamma_j^2/\{\sigma^2(\Sigma^{-1})_{jj}\}$. [Design](../linear_sign_rashomon/sign_rashomon_settings.R) · [Risk calculation](../linear_sign_rashomon/sign_rashomon_lib.R)

### How each fit gets its signs and how CV selects it

Let $b_j=\widehat{\operatorname{Cov}}(X_j,y)/\widehat{\operatorname{Var}}(X_j)$ be the training-set univariate slope and $r_j=\widehat{\operatorname{Cor}}(X_j,y)$. A marginal slope measures an association using one predictor. Its population value here is $(\Sigma\gamma)_j/\Sigma_{jj}$. A conditional slope holds the others fixed. In columns 4 and 8, the contributions from three positively correlated neighbors outweigh the predictor's own negative slope, so the two signs differ.

| Fit | Direction and shrinkage information |
|---|---|
| Univariate-weighted adaptive lasso (`adalasso_uni`) | Fits a lasso to $X_j\lvert b_j\rvert$. The magnitude controls shrinkage and the fitted slope may have either sign. The standalone fit uses 200 penalty values down to $10^{-6}$ of the maximum. |
| uniLasso | Each selected slope must follow its sample univariate direction. The main comparison uses the version without leave-one-out first-stage predictions. The study also ran the leave-one-out version. |
| Plain suni2D | Uses the signed univariate slopes as anchors. $\zeta$ controls ordinary shrinkage and $\tau$ penalizes departures from the anchor direction. At $\tau=0$ it gives a matched adaptive-lasso path. At $\tau=\infty$ it enforces the anchor directions. |
| suni2D with true signs | For a signal take $s_j=\operatorname{sign}(\gamma_j)$, and for a null take $s_j=\operatorname{sign}(r_j)$. Pass $\beta_j=s_j\lvert r_j\rvert$ on **every** predictor with `prior.anchor = "median"`. The effective first-stage slope is $s_j\lvert b_j\rvert$. The procedure is given oracle directions while shrinkage magnitudes still come from the training data. |

The adaptive-lasso and suni2D fits recompute the data-derived first-stage quantities inside each training fold. Standalone uniLasso without leave-one-out first computes its univariate scores on the training sample and runs CV on that transformed design. The main suni2D fit uses 100 $\zeta$ values down to $10^{-4}$ of the maximum, 20 sign-penalty positions and `standardize = FALSE`. Endpoint models use the grid's own penalties, so the matched $\tau=0$ fit can differ slightly from standalone `adalasso_uni`. [Fit and prior implementation](../linear_sign_rashomon/sign_rashomon_lib.R) · [Endpoint checks](../linear_sign_rashomon/results/endpoint_check.csv)

**Within one SE in this experiment** has a replicate-specific meaning. First minimize mean CV loss along each endpoint of the *plain* suni2D grid: the matched adalasso_uni path ($\tau=0$) and the matched uniLasso path (hard sign constraint). Choose the endpoint with the lower minimum and add **its SE at that minimum**. Every cell at or below that cutoff belongs to the baseline Rashomon set. Use the same cutoff for the plain and true-sign grids. In mixD at SNR 5 the adalasso_uni endpoint supplied the reference in all 200 replicates. [Saved set summaries](../linear_sign_rashomon/results/rashomon_set.csv)

| Selection | Which fit can be chosen? | How the eligible candidates are ranked |
|---|---|---|
| Matched adalasso_uni, 1-SE | Only the plain $\tau=0$ path | Largest eligible shrinkage penalty $\zeta$. |
| Plain suni2D or true-sign suni2D, anchored 1-SE | The corresponding two-dimensional grid, subject to the anchor's ordinary and negative-direction shrinkage thresholds | Strongest fraction of sign enforcement, then smallest $\zeta$ and largest $\tau$. Only the true-sign grid receives true directions in fitting. This selection uses CV loss and penalty coordinates. |
| Best-sign oracle | Run **separately on each grid** inside the common cutoff | Fewest historical “bad twists,” then most good twists, then lowest population RPE. The simulation uses truth to score candidate cells, even on the plain grid. |
| Fewest-reversals oracle | Also available separately on each grid | Fewest opposite-sign estimates on true signals, then lowest population RPE. This oracle directly targets the truth-based sign error used below. |

For an **own 1-SE** suni2D fit, the same penalty ranking starts at the grid’s own CV minimum and uses its SE. The **anchored 1-SE** fit uses the common endpoint cutoff. On the plain grid its penalty thresholds start at the better endpoint, and on the true-sign grid they start at its adaptive-lasso endpoint. An analyst can use either rule with supplied directions. The two oracles use the generating coefficients to score eligible cells.

The **prior-agreement** rule restricts the true-sign grid to the common cutoff, minimizes the number of nonzero slopes opposing their supplied anchors, and breaks ties by lowest CV loss then grid order. In this experiment every predictor has an anchor, including the empirical marginal directions assigned to nulls. The ranking reads only the supplied anchors and CV losses. In the [wrong-prior experiment](#selecting-for-agreement-with-the-supplied-prior-inside-the-baseline-set), only externally labeled predictors count toward prior disagreement. [Original selection code and tie-breaks](../linear_sign_rashomon/sign_rashomon_lib.R)

### Prediction and coefficient estimation in the main design

Write $d=\hat\gamma-\gamma$ and let $\hat a$ be the fitted intercept. **Population RPE** is $(\hat a^2+d^\top\Sigma d)/\sigma^2$. A value of 0.123 means that prediction adds 12.3% of the noise variance above the irreducible MSE, so total MSE is $1.123\,\sigma^2$. **Coefficient SSE** is $\sum_{j=1}^{60}(\hat\gamma_j-\gamma_j)^2$ on the generating predictor scale, excluding the intercept. It counts errors on individual slopes even when they cancel in prediction. Both measures are smaller for better fits.

**Bold RPE entries identify fits whose CV loss passed the baseline cutoff in every replicate.** The membership column counts actual passes. The reported RPE and its MCSE are evaluated separately from training CV.

| Fit on `mixD_snr5` | Population RPE (MCSE) | Coefficient SSE (MCSE) | Within baseline CV cutoff |
|---|---:|---:|---:|
| adalasso_uni, CV min | **0.1338 (0.0019)** | 0.1110 (0.0027) | 200 / 200 |
| uniLasso, CV min | 0.5730 (0.0027) | 0.2656 (0.0020) | 0 / 200 |
| uniLasso (leave-one-out), CV min | 0.6090 (0.0026) | 0.2778 (0.0020) | 0 / 200 |
| Matched adalasso_uni, CV min | **0.1341 (0.0019)** | 0.1113 (0.0027) | 200 / 200 |
| Matched adalasso_uni, 1-SE | **0.1957 (0.0032)** | 0.1079 (0.0018) | 200 / 200 |
| Matched uniLasso endpoint, CV min | 0.5803 (0.0030) | 0.2675 (0.0021) | 0 / 200 |
| Plain suni2D, CV min | **0.1343 (0.0019)** | 0.1087 (0.0027) | 200 / 200 |
| Plain suni2D, own 1-SE | **0.1975 (0.0030)** | 0.1146 (0.0018) | 200 / 200 |
| Plain suni2D, anchored 1-SE | **0.1989 (0.0030)** | 0.1150 (0.0018) | 200 / 200 |
| True-sign suni2D, CV min | **0.1178 (0.0017)** | 0.0891 (0.0019) | 200 / 200 |
| True-sign suni2D, own 1-SE | **0.1164 (0.0017)** | 0.0852 (0.0016) | 200 / 200 |
| True-sign suni2D, anchored 1-SE | **0.1231 (0.0018)** | 0.0866 (0.0016) | 200 / 200 |
| Prior-agreement selection, true-sign grid | **0.1163 (0.0017)** | 0.0851 (0.0016) | 200 / 200 |
| Best-sign oracle, plain grid | **0.1340 (0.0024)** | 0.0905 (0.0017) | 200 / 200 |
| Best-sign oracle, true-sign grid | **0.1074 (0.0015)** | 0.0827 (0.0016) | 200 / 200 |
| Fewest-reversals oracle, plain grid | **0.1287 (0.0021)** | 0.0889 (0.0017) | 200 / 200 |
| Fewest-reversals oracle, true-sign grid | **0.1067 (0.0015)** | 0.0826 (0.0016) | 200 / 200 |

Each entry is a mean over the same 200 replicates. Parentheses give the Monte Carlo standard error (MCSE), the across-replicate SD divided by $\sqrt{200}$. RPE comes from the archived grids or baseline fits. For the added prior-agreement selection we also checked the computed RPE against its archived grid cell. SSE uses slopes on the generating scale. The archived coefficient matrices supplied the added oracle and pilot rows. For the standalone baselines, the CV losses for the membership check were replayed with the original folds. [Archived replicate metrics](../linear_sign_rashomon/results/replicate_metrics.csv) · [Coefficient replay and calculation](#reproducing-the-coefficient-table)

The prior-agreement selection on the true-sign grid averaged RPE 0.1163, 34.02 correctly retained signals, zero reversals and 10.90 false positives. True-sign suni2D, anchored 1-SE, kept 33.04 correctly signed signals and 8.58 false positives at RPE 0.1231.

True-sign suni2D, anchored 1-SE, lowered RPE by **0.0107** against standalone `adalasso_uni` at its CV minimum (paired MCSE 0.0009). Without supplied signs, the full-grid and matched-path CV minima differed by only **+0.00018** (paired MCSE 0.00054). At the matched 1-SE rules, plain suni2D had RPE 0.1989 versus 0.1957 and slightly higher coefficient SSE. The two fits spent the CV allowance differently, which is visible in their coefficients. [Paired RPE and support differences](../linear_sign_rashomon/results/paired_vs_adalasso_path.csv) · [CV-minimum results](../linear_sign_rashomon/results/summary_long.csv)

### Where positive, negative and null coefficients went

A **reversed signal** has $\gamma_j\ne0$ and $\operatorname{sign}(\hat\gamma_j)=-\operatorname{sign}(\gamma_j)$. It counts whether or not the univariate slope agrees. A zero estimate on a signal is an **omission**. A nonzero estimate on a null is a **false positive**. Each triple gives the mean numbers correct / omitted / reversed. The last column adds the two reversal counts.

| Fit | Positive truths, correct / zero / reversed (of 36) | Negative truths, correct / zero / reversed (of 2) | False positives (of 22) | Reversed signals |
|---|---:|---:|---:|---:|
| adalasso_uni, CV min | 31.315 / 2.945 / 1.740 | 2.000 / 0.000 / 0.000 | 12.055 | 1.740 |
| uniLasso, CV min | 28.215 / 7.755 / 0.030 | 0.015 / 1.985 / 0.000 | 7.775 | 0.030 |
| uniLasso (leave-one-out), CV min | 23.325 / 12.665 / 0.010 | 0.010 / 1.990 / 0.000 | 1.675 | 0.010 |
| Matched adalasso_uni, CV min | 31.215 / 3.085 / 1.700 | 2.000 / 0.000 / 0.000 | 11.805 | 1.700 |
| Matched adalasso_uni, 1-SE | 25.140 / 10.740 / 0.120 | 1.995 / 0.005 / 0.000 | 2.105 | 0.120 |
| Matched uniLasso endpoint, CV min | 27.840 / 8.110 / 0.050 | 0.015 / 1.985 / 0.000 | 7.870 | 0.050 |
| Plain suni2D, CV min | 31.125 / 3.410 / 1.465 | 2.000 / 0.000 / 0.000 | 11.380 | 1.465 |
| Plain suni2D, own 1-SE | 29.360 / 6.570 / 0.070 | 1.990 / 0.010 / 0.000 | 8.495 | 0.070 |
| Plain suni2D, anchored 1-SE | 29.210 / 6.720 / 0.070 | 1.990 / 0.010 / 0.000 | 8.030 | 0.070 |
| True-sign suni2D, CV min | 32.020 / 3.840 / 0.140 | 2.000 / 0.000 / 0.000 | 11.040 | 0.140 |
| True-sign suni2D, own 1-SE | 32.010 / 3.990 / 0.000 | 2.000 / 0.000 / 0.000 | 10.865 | 0.000 |
| **True-sign suni2D, anchored 1-SE** | 31.040 / 4.960 / 0.000 | 2.000 / 0.000 / 0.000 | 8.580 | 0.000 |
| Prior-agreement selection, true-sign grid | 32.020 / 3.980 / 0.000 | 2.000 / 0.000 / 0.000 | 10.900 | 0.000 |
| Best-sign oracle, plain grid | 30.455 / 5.495 / 0.050 | 1.995 / 0.005 / 0.000 | 8.660 | 0.050 |
| Best-sign oracle, true-sign grid | 32.570 / 3.430 / 0.000 | 2.000 / 0.000 / 0.000 | 11.350 | 0.000 |
| Fewest-reversals oracle, plain grid | 30.685 / 5.270 / 0.045 | 2.000 / 0.000 / 0.000 | 9.660 | 0.045 |
| Fewest-reversals oracle, true-sign grid | 32.495 / 3.505 / 0.000 | 2.000 / 0.000 / 0.000 | 11.210 | 0.000 |

Plain suni2D, anchored 1-SE, omitted about **four fewer true signals** than the matched adaptive-lasso 1-SE rule (6.73 versus 10.75) and selected about **six more nulls** (8.03 versus 2.11). uniLasso made almost no reversals but usually omitted the two negative effects. True-sign suni2D, anchored 1-SE, retained both and made no reversals, while still omitting 4.96 genuine signals on average. [Main summaries](../linear_sign_rashomon/results/readme_tables.md)

**How the historical “bad twist” count was calculated.** The original best-sign oracle counts a nonzero estimate opposite to its sample marginal slope if the estimate also disagrees with truth. A signal contributes only when its marginal sign was correct and its fitted sign was wrong. A selected null contributes only when its fitted sign opposes its marginal sign. Omitting a signal contributes zero. The oracle breaks ties using “good twists,” cases where a departure from the marginal sign restores a signal's true direction.

| Fit | Reversed signals with correct marginal sign | Selected nulls opposing marginal sign | Historical bad twists (sum) | All reversed signals |
|---|---:|---:|---:|---:|
| Matched adalasso_uni, CV min | 1.690 | 3.265 | 4.955 | 1.700 |
| True-sign suni2D, anchored 1-SE | 0.000 | 0.000 | 0.000 | 0.000 |
| Best-sign oracle, plain grid | 0.040 | 0.035 | 0.075 | 0.050 |
| Best-sign oracle, true-sign grid | 0.000 | 0.000 | 0.000 | 0.000 |

For matched adalasso_uni, the sample marginal sign agreed with truth on 1.690 of its 1.700 reversals per replicate. The 3.265 selected nulls opposing their marginal direction bring the historical total to 4.955. True-sign suni2D, anchored 1-SE, selected 8.580 nulls, all in their marginal direction. That is how its historical count reached zero. The best-sign oracle on the plain grid minimized the same score among a different set of eligible cells and reached 0.075. The best-sign oracle on the true-sign grid reached zero. Use **all reversed signals** to count wrong directions on true effects, and the omission and false-positive columns to assess variable selection. [Sign metric implementation](../linear_sign_rashomon/sign_rashomon_lib.R) · [Replicate counts for this calculation](controlled_sign_checks.csv.gz)


![Distributions of population RPE, coefficient SSE, correctly retained signals and false positives across the 200 mixD SNR 5 replicates](mixD_snr5_boxplots.png)

*Figure 1.* Each panel uses the same 200 replicates at SNR 5. Matched AU denotes matched adalasso_uni. “Anchored” uses the anchored 1-SE rule, “agreement” uses supplied signs to select a cell, and “oracle” uses the historical best-sign rule on the plain grid. Boxes show the median and interquartile range. Whiskers reach the most extreme observations within 1.5 interquartile ranges of the box. [Boxplot code](plot_mixD_boxplots.R)

## Semi-synthetic simulations

Real predictors can be used in a simulation because we choose the law of $y\mid X$. Knowing the coefficients that generated the new responses lets us distinguish a wrong sign from an omitted signal. Using an empirical correlation matrix preserves linear dependence. Using the original rows also preserves skew, binary indicators and identities such as experience squared. Fitting a generating model to the original outcomes makes signal and noise levels plausible for that dataset. The resulting truth is a scenario conditional on those observations. Wang et al. used real covariates with simulated outcomes to compare penalized regression methods. Franklin et al. describe how empirical covariates and outcome-model calibration can be combined in a simulation. [Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7026376/) · [Franklin et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3935334/)

### Exploratory pilot using real correlations and new Gaussian rows

The pilot asked whether the sign conflicts seen in artificial blocks could also arise under observed predictor correlations. It screened many covariance and coefficient combinations cheaply, then used new replicates for a smaller comparison. This is a bridge to the next experiment: the pilot generates new Gaussian predictors and usually chooses slopes independently of observed outcomes. The 22-dataset study keeps individual observed rows and calibrates slopes to observed outcomes. Computers appears in both, with a different generating truth.

The pilot estimated correlation matrices from observed predictors, removed constant or nearly duplicate columns and retained 74 matrices. For each matrix it generated new rows $X_i\sim N(0,\hat\Sigma)$. Raw coefficients came from one of five constructions: dense independent standard normals, normal or randomly signed uniform magnitudes on a random 20% of predictors (at least three), a ridge fit to observed outcomes, or theory-signed uniform magnitudes on the signed predictors with the rest zero. The nonzero uniform magnitudes were drawn from $U(0.25,1)$. Each coefficient vector was normalized to unit signal variance, with $\sigma=1/\sqrt{\mathrm{SNR}}$ and a fresh Gaussian response as in the main experiment. The screen crossed 562 vectors with $n=\max(100,2p)$ or $\max(250,5p)$ and SNR 1, 5 or 20. After screening 3,372 designs with 20 replicates each, the study evaluated 16 selected designs with 20 **fresh** replicates each. [Pilot design and selection](../linear_sign_rashomon/semisynth/README.md) · [Generator](../linear_sign_rashomon/semisynth/semisynth_lib.R)

**Computers** used a dense normal draw on all nine predictors, $n=250$, SNR 1 and maximum absolute correlation 0.81. True-sign suni2D used the simulated coefficient signs with marginal weights. The PC-price subject-matter prior played no role in that draw. [Screen designs](../linear_sign_rashomon/semisynth/results/screen_designs.csv)

| Computers pilot fit | RPE (MCSE) | Coefficient SSE (MCSE) | Correct / omitted / reversed (of 9) | Within better endpoint cutoff (of 20) | Within adalasso_uni endpoint cutoff (of 20) |
|---|---:|---:|---:|---:|---:|
| adalasso_uni, CV min | **0.0462 (0.0048)** | 0.0669 (0.0060) | 7.60 / 0.35 / 1.05 | 20 | 20 |
| uniLasso, CV min | **0.0624 (0.0049)** | 0.0934 (0.0066) | 6.30 / 2.65 / 0.05 | 20 | 20 |
| uniLasso (leave-one-out), CV min | 0.0788 (0.0076) | 0.1206 (0.0088) | 5.85 / 3.15 / 0.00 | 10 | 11 |
| Matched adalasso_uni, CV min | **0.0461 (0.0048)** | 0.0668 (0.0060) | 7.60 / 0.35 / 1.05 | 20 | 20 |
| Matched adalasso_uni, 1-SE | **0.1198 (0.0071)** | 0.1810 (0.0082) | 5.10 / 3.85 / 0.05 | 20 | 20 |
| Matched uniLasso endpoint, CV min | **0.0670 (0.0056)** | 0.0995 (0.0071) | 6.20 / 2.70 / 0.10 | 20 | 20 |
| Plain suni2D, CV min | **0.0495 (0.0047)** | 0.0703 (0.0055) | 7.20 / 1.00 / 0.80 | 20 | 20 |
| Plain suni2D, own 1-SE | **0.0627 (0.0051)** | 0.0924 (0.0066) | 6.45 / 2.45 / 0.10 | 20 | 20 |
| Plain suni2D, anchored 1-SE | **0.0627 (0.0051)** | 0.0923 (0.0066) | 6.45 / 2.45 / 0.10 | 20 | 20 |
| True-sign suni2D, CV min | **0.0425 (0.0048)** | 0.0523 (0.0061) | 7.60 / 1.35 / 0.05 | 20 | 20 |
| True-sign suni2D, own 1-SE | **0.0424 (0.0048)** | 0.0521 (0.0061) | 7.60 / 1.40 / 0.00 | 20 | 20 |
| True-sign suni2D, anchored 1-SE | **0.0421 (0.0047)** | 0.0521 (0.0061) | 7.60 / 1.40 / 0.00 | 20 | 20 |
| Prior-agreement selection, true-sign grid | **0.0424 (0.0048)** | 0.0521 (0.0061) | 7.60 / 1.40 / 0.00 | 20 | 20 |
| Best-sign oracle, plain grid | **0.0558 (0.0056)** | 0.0816 (0.0079) | 7.15 / 1.80 / 0.05 | 20 | 20 |
| Best-sign oracle, true-sign grid | **0.0398 (0.0044)** | 0.0494 (0.0061) | 7.75 / 1.25 / 0.00 | 20 | 20 |
| Fewest-reversals oracle, plain grid | **0.0569 (0.0064)** | 0.0821 (0.0089) | 7.00 / 2.00 / 0.00 | 20 | 20 |
| Fewest-reversals oracle, true-sign grid | **0.0398 (0.0044)** | 0.0494 (0.0061) | 7.75 / 1.25 / 0.00 | 20 | 20 |

All nine predictors have nonzero generating effects. Bold RPEs mark fits inside the better-endpoint cutoff on all 20 replicates. The matched adalasso_uni 1-SE row increases ordinary shrinkage on its path under the better-endpoint budget. The last column instead checks the matched adalasso_uni endpoint's **own** minimum plus its SE. Both plain and true-sign suni2D, at their CV minima and anchored 1-SE selections, met both cutoffs on all 20 replicates. A separate replay of the standalone adalasso_uni and uniLasso paths also put all four suni2D selections within each standalone baseline’s minimum plus its own SE on all 20 replicates. The two endpoints gave different reference minima on this design (adalasso_uni won in 12 of 20 replicates). The matched adalasso_uni minimum reached the end of the shrinkage grid in nine replicates. Treat this selected design as exploratory. [Pilot results and endpoint checks](../linear_sign_rashomon/semisynth/results/pilot_tables.md)

### Simulation on the actual rows of 22 datasets

**Where the prior comes from.** The study records an expected *conditional* direction $s_j\in\{-1,0,+1\}$ and a written rationale for each predictor. Textbook arguments, domain knowledge or the original study motivate the directions. Uncertain effects and controls can receive 0. For cigarette sales, home price and calendar year receive −1, neighboring-state price receives +1, and income and the two population variables receive 0. For housing, rooms receive +1 and distance to employment centers receives −1. One prior was revised after inspection: the Computers brand indicator `premium` was changed from +1 to 0 after both marginal and adjusted slopes were negative. These recorded directions are used both here and in the observed-outcome comparison. [All predictor-level rationales](../../sign_prior_data/sign_priors.csv) · [Dataset sources and versions](../../sign_prior_data/datasets.csv) · [Preparation decisions](../../sign_prior_data/README.md)

**How the fitting methods use that information.** For the sign-only fit (`suni2D_sign`), compute $m_j$ on the training data: the correlation with $y$ in regression, or the univariate logistic slope times the sample SD of $X_j$ in classification. Use the supplied direction where available and $\operatorname{sign}(m_j)$ elsewhere. Pass the resulting direction times $\lvert m_j\rvert$ as $\beta_j$ with median anchoring, recomputing it inside every CV training fold. In regression this preserves the univariate weight magnitudes exactly. In classification the weights can differ by a common rescaling. For `suni2D_sign_max`, pass the recorded vector itself as $\beta$ with max anchoring. Signed predictors then also receive the largest standardized univariate weight. The `true` variants substitute $\operatorname{sign}(\gamma)$ for the domain labels and are simulation oracles. In a sparse truth, nonzero labels in the max-weight oracle also identify the true support. [Prior implementation](../../sign_prior_data/sign_data_lib.R) · [Oracle and signed-predictors-only variants](../../sign_prior_data/simulation/sim_lib.R)

**How the true coefficients are built.** For each of the 17 regression and five binary datasets, the simulation fixes the observed $X$ and uses the original $y$ once to calibrate three generating vectors on the original predictor scales. These vectors are held fixed across replicates. [Truth construction](../../sign_prior_data/simulation/make_sim_designs.R) · [Inventory with signal counts and prior conflicts](../../sign_prior_data/simulation/results/sim_designs.csv)

| Truth | Construction of $\gamma$ | Relationship to the supplied signs |
|---|---|---|
| Fitted | Full-data OLS for regression, or ridge at the ten-fold CV minimum when $n<3p$ (GrowthData). For binary data use logistic slopes, with ridge logistic for nonconvergence, undefined coefficients or extreme fitted logits (CreditCard). | Conditional slopes can disagree with theory. At least one supplied direction is wrong on nine datasets. |
| Sparse | Select the nonzero support of a ten-fold CV lasso at `lambda.1se`. If empty, try `lambda.min`. The Gaussian fallback for an empty minimum is the strongest marginal predictor. Refit OLS or logistic regression on that support and put zeros elsewhere. | A supplied sign can belong to a true signal, a null, or a signal pointing the other way. The construction favors supports that lasso can select. |
| Theory-aligned | Start with the fitted vector. Set $\tilde\gamma_j=s_j\lvert\gamma_j^{\rm fit}\rvert$ where a sign is supplied and keep the fitted slope elsewhere. Multiply the whole vector by $\operatorname{sd}(X\gamma^{\rm fit})/\operatorname{sd}(X\tilde\gamma)$ when the denominator is positive. | Every specified direction agrees by construction. The normalization preserves variance of the linear predictor. The theory and fitted vectors coincide on 13 datasets, which use separate Monte Carlo draws. |

For Gaussian outcomes, set $a=\bar y-\bar X^\top\gamma$ and draw $y_i^*=a+X_i^\top\gamma+\sigma\epsilon_i$. At the **realistic** level, $\sigma$ is the residual SD of the relevant OLS fit or refit, or the square root of minimum CV MSE for the ridge-calibrated fit. The theory scenario uses the fitted scenario's noise SD. The **strong** level halves $\sigma$, quadrupling SNR. For binary outcomes draw $y_i^*\sim\operatorname{Bernoulli}(p_i)$ with $p_i=\operatorname{logit}^{-1}(a+X_i^\top\gamma)$. The strong level doubles the slopes, and each intercept is chosen so that mean $p_i$ equals observed prevalence. Bernoulli variance is $p_i(1-p_i)$.

This gives **132 designs** (22 datasets × three truths × two signal levels), each with 100 replicates. In each replicate the methods share a random training half, newly generated training responses and ten CV folds (stratified by generated class for binary outcomes). Predictions on the remaining rows are scored against the known means. Gaussian RPE is mean squared prediction error against those means divided by $\sigma^2$. For binary data the primary error is twice the mean Bernoulli KL divergence from the true probabilities to the fitted probabilities. Excess expected misclassification over the Bayes rule is also recorded. Signs are scored against $\gamma$. [Replicate and scoring code](../../sign_prior_data/simulation/sim_lib.R)

**BostonHousing2 gives a concrete sparse truth.** There are 506 observed rows, 12 predictors and eight nonzero refitted slopes. The generating intercept is 4.0335 and realistic $\sigma=0.19446$. For example, `rm` has coefficient +0.10228 and `dis` has coefficient −0.04478 despite a positive marginal association with the generating mean. The other nonzeros are `crim`, `chas`, `nox`, `tax`, `ptratio` and `lstat`. The theory prior covers all eight signals correctly and labels two nulls. The table gives means over 100 replicates. [Calibrated coefficients](../sign_prior_robustness/real_designs.rds) · [Design-level results](../../sign_prior_data/simulation/results/sim_by_design.csv)

**Four baseline CV cutoffs.** Within each replicate, compute each baseline's minimum CV loss plus its own SE there: L = lasso, AU = adalasso_uni (univariate weights), AL = adalasso_lasso (lasso-estimated weights), U = uniLasso (hard marginal-sign constraint). “Best” uses the cutoff of the baseline with the lowest CV minimum. The CV losses use the common standardized training response. The held-out predictions and coefficient SSE return to the original outcome units. Each row tests the selected fit's CV loss against these thresholds on common training folds. A model's own 1-SE choice can pass one baseline and miss another. Each continuous result and sign count is a replicate mean with MCSE in parentheses. The replay reproduced the archived sign counts for all 2,400 shared fit–replicate selections across these two designs. The largest absolute RPE difference was 0.000006. [Replicate CV losses, cutoffs and scores for both examples](empirical_cv_checks.csv.gz)

**BostonHousing2, sparse truth and realistic noise**

| Fit | RPE | Coefficient SSE | Correct (of 8) | Omitted | Reversed | False positives | Within L / AU / AL / U (of 100) | Within best (of 100) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0553 (0.0026) | 0.079 (0.009) | 7.43 (0.06) | 0.47 (0.06) | 0.10 (0.03) | 2.48 (0.12) | 100 / 100 / 100 / 100 | 100 |
| Lasso, 1-SE | 0.1404 (0.0062) | 0.410 (0.017) | 6.64 (0.12) | 1.36 (0.12) | 0.00 (0.00) | 0.60 (0.07) | 100 / 96 / 70 / 100 | 69 |
| adalasso_uni, CV min | 0.0597 (0.0030) | 0.081 (0.011) | 7.33 (0.07) | 0.53 (0.07) | 0.14 (0.03) | 2.66 (0.12) | 100 / 100 / 100 / 100 | 100 |
| adalasso_uni, 1-SE | 0.1459 (0.0065) | 0.430 (0.018) | 6.11 (0.13) | 1.89 (0.13) | 0.00 (0.00) | 0.51 (0.07) | 62 / 100 / 50 / 99 | 38 |
| adalasso_lasso, CV min | 0.0591 (0.0032) | 0.077 (0.012) | 7.13 (0.06) | 0.80 (0.07) | 0.07 (0.03) | 1.55 (0.15) | 100 / 100 / 100 / 100 | 100 |
| adalasso_lasso, 1-SE | 0.1385 (0.0074) | 0.326 (0.021) | 5.96 (0.12) | 2.04 (0.12) | 0.00 (0.00) | 0.17 (0.04) | 76 / 83 / 100 / 96 | 76 |
| uniLasso, CV min | 0.1341 (0.0025) | 0.421 (0.015) | 6.04 (0.08) | 1.96 (0.08) | 0.00 (0.00) | 0.57 (0.06) | 57 / 60 / 50 / 100 | 50 |
| uniLasso, 1-SE | 0.2229 (0.0061) | 0.555 (0.005) | 4.78 (0.08) | 3.22 (0.08) | 0.00 (0.00) | 0.18 (0.04) | 4 / 6 / 6 / 100 | 3 |
| Plain suni2D, CV min | 0.0583 (0.0029) | 0.082 (0.011) | 7.35 (0.06) | 0.53 (0.07) | 0.12 (0.03) | 2.52 (0.12) | 100 / 100 / 100 / 100 | 100 |
| Plain suni2D, 1-SE | 0.1201 (0.0030) | 0.381 (0.017) | 6.52 (0.10) | 1.48 (0.10) | 0.00 (0.00) | 0.66 (0.06) | 68 / 72 / 62 / 100 | 59 |
| Theory signs, marginal weights, CV min | 0.0542 (0.0029) | 0.073 (0.010) | 7.50 (0.06) | 0.46 (0.06) | 0.04 (0.02) | 1.67 (0.13) | 100 / 100 / 100 / 100 | 100 |
| Theory signs, marginal weights, 1-SE | 0.0502 (0.0027) | 0.071 (0.010) | 7.54 (0.06) | 0.46 (0.06) | 0.00 (0.00) | 1.30 (0.11) | 100 / 100 / 100 / 100 | 100 |
| Theory signs, max weights, CV min | 0.0501 (0.0024) | 0.069 (0.009) | 7.59 (0.05) | 0.38 (0.05) | 0.03 (0.02) | 1.39 (0.12) | 100 / 100 / 100 / 100 | 100 |
| Theory signs, max weights, 1-SE | 0.0468 (0.0023) | 0.067 (0.009) | 7.67 (0.05) | 0.33 (0.05) | 0.00 (0.00) | 1.06 (0.10) | 100 / 100 / 100 / 100 | 100 |

Both theory-guided 1-SE fits passed **all four** cutoffs in all 100 replicates. The max-weight fit recovered 7.67 of eight true directions, with 1.06 false positives. Plain suni2D at 1-SE recovered 6.52 and met the best baseline cutoff in 59 replicates. All three fits had zero reversals. The differences are in omissions, false positives and coefficient magnitudes.

**Auto, fitted truth and strong signal**

Here the fitted conditional slope for displacement disagrees with the domain label. All eight predictors are signals. This case tests the cost of enforcing that direction on real predictor rows. [Prior and adjusted sign](../../sign_prior_data/sign_check.csv)

| Fit | RPE | Coefficient SSE | Correct (of 8) | Omitted | Reversed | False positives | Within L / AU / AL / U (of 100) | Within best (of 100) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0539 (0.0030) | 0.440 (0.046) | 7.72 (0.05) | 0.15 (0.05) | 0.13 (0.03) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| Lasso, 1-SE | 0.1608 (0.0073) | 2.915 (0.249) | 6.10 (0.11) | 1.86 (0.11) | 0.04 (0.02) | 0.00 (0.00) | 100 / 94 / 79 / 100 | 77 |
| adalasso_uni, CV min | 0.0536 (0.0030) | 0.442 (0.050) | 7.77 (0.04) | 0.10 (0.03) | 0.13 (0.03) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| adalasso_uni, 1-SE | 0.1650 (0.0082) | 3.791 (0.314) | 6.21 (0.11) | 1.74 (0.11) | 0.05 (0.02) | 0.00 (0.00) | 95 / 100 / 78 / 99 | 79 |
| adalasso_lasso, CV min | 0.0567 (0.0034) | 0.507 (0.061) | 7.40 (0.08) | 0.55 (0.08) | 0.05 (0.02) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| adalasso_lasso, 1-SE | 0.1590 (0.0077) | 3.860 (0.336) | 5.19 (0.13) | 2.81 (0.13) | 0.00 (0.00) | 0.00 (0.00) | 87 / 87 / 100 / 98 | 87 |
| uniLasso, CV min | 0.1519 (0.0027) | 1.523 (0.102) | 5.47 (0.07) | 2.53 (0.07) | 0.00 (0.00) | 0.00 (0.00) | 60 / 60 / 59 / 100 | 59 |
| uniLasso, 1-SE | 0.2680 (0.0079) | 8.013 (0.313) | 5.12 (0.09) | 2.87 (0.09) | 0.01 (0.01) | 0.00 (0.00) | 1 / 1 / 3 / 100 | 1 |
| Plain suni2D, CV min | 0.0547 (0.0031) | 0.441 (0.044) | 7.69 (0.06) | 0.21 (0.05) | 0.10 (0.03) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| Plain suni2D, 1-SE | 0.1335 (0.0040) | 1.292 (0.094) | 6.09 (0.11) | 1.91 (0.11) | 0.00 (0.00) | 0.00 (0.00) | 79 / 79 / 76 / 100 | 76 |
| Theory signs, marginal weights, CV min | 0.0547 (0.0031) | 0.441 (0.044) | 7.69 (0.06) | 0.21 (0.05) | 0.10 (0.03) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| Theory signs, marginal weights, 1-SE | 0.1335 (0.0040) | 1.292 (0.094) | 6.09 (0.11) | 1.91 (0.11) | 0.00 (0.00) | 0.00 (0.00) | 79 / 79 / 76 / 100 | 76 |
| Theory signs, max weights, CV min | 0.0544 (0.0030) | 0.439 (0.045) | 7.70 (0.05) | 0.20 (0.05) | 0.10 (0.03) | 0.00 (0.00) | 100 / 100 / 100 / 100 | 100 |
| Theory signs, max weights, 1-SE | 0.1334 (0.0040) | 1.295 (0.094) | 6.08 (0.11) | 1.92 (0.11) | 0.00 (0.00) | 0.00 (0.00) | 78 / 78 / 76 / 100 | 76 |

True direction recovery fell from 7.70 signals at the max-weight CV minimum to 6.08 at its 1-SE choice. The latter omitted 1.92 and passed the best baseline cutoff in 76 of 100 replicates. It still had lower mean RPE than the four baseline 1-SE fits. For displacement itself, max-weight theory suni2D recovered the true sign on 99 splits at CV min. At 1-SE it recovered the sign on 36 splits and omitted the predictor on 64. At the same 1-SE convention, lasso recovered that sign on 40 splits and adalasso_uni on 53. [Displacement sign counts](../../sign_prior_data/simulation/results/sim_by_design.csv)

**Like-for-like tuning across all 132 designs.** Both methods in every comparison below use their own 1-SE choice. For each design, form replicate-paired differences in held-out Gaussian RPE or binary excess deviance. Count “lower / within / higher” using one MCSE of the paired difference. The last two columns give the mean change in correctly retained signals and reversed signals per replicate, weighting each design equally. This uses held-out risk. Direct training-CV membership for the two examples is reported above. [Archived replicate scores](../../sign_prior_data/simulation/results/sim_replicates.csv.gz) · [Comparison coverage](sign_prior_comparison_coverage.md)

| Max-weight theory suni2D, 1-SE vs baseline 1-SE | Family and truth | Lower / within / higher | Change in correct signs | Change in reversals |
|---|---|---:|---:|---:|
| Lasso | Gaussian, fitted | 32 / 0 / 2 | +1.64 | +0.20 |
| Lasso | Gaussian, sparse | 29 / 0 / 5 | +0.86 | +0.18 |
| Lasso | Gaussian, theory-aligned | 34 / 0 / 0 | +1.84 | +0.08 |
| adalasso_uni | Gaussian, fitted | 33 / 0 / 1 | +2.01 | +0.16 |
| adalasso_uni | Gaussian, sparse | 29 / 0 / 5 | +1.12 | +0.21 |
| adalasso_uni | Gaussian, theory-aligned | 34 / 0 / 0 | +2.28 | +0.05 |
| Lasso | Binary, fitted | 10 / 0 / 0 | +1.19 | +0.13 |
| Lasso | Binary, sparse | 10 / 0 / 0 | +0.34 | 0.00 |
| Lasso | Binary, theory-aligned | 10 / 0 / 0 | +1.29 | +0.05 |

The fitted Gaussian exceptions against lasso at 1-SE were GrowthData and pension401k at realistic noise. Their mean RPEs were 0.466 versus 0.348 and 0.0216 versus 0.0201, respectively. GrowthData's ratio is 1.34 even though the theory-guided fit kept 4.24 more correctly signed signals. Across the fitted Gaussian designs the guided fit recovered more signals on average and also made slightly more reversals. [Per-design estimates](../../sign_prior_data/simulation/results/sim_by_design.csv)

## Sensitivity to incorrect prior signs

How much incorrect sign information can suni2D tolerate while still recovering signals inside a baseline prediction budget? This experiment changes the supplied signs on the **same** predictors, responses and ten CV folds within each replicate. The two synthetic designs and the two observed-row designs below each have 200 replicates. The reported comparisons use m1 at **SNR 1** and m6 at **SNR 3**. [Settings](../sign_prior_robustness/robust_settings.R) · [Data and randomized prior generation](../sign_prior_robustness/robust_lib.R)

| Design | How $X$ and the true slopes are built | Response and noise |
|---|---|---|
| m1, 100 rows, 200 predictors, 15 signals | Two independent Gaussian AR(1) blocks, one of 15 signals and one of 185 nulls; correlation at lag $h$ is $0.5^h$. The first five slopes are 2.5, the next five 1.5 and the next five 0.5. | Zero intercept, $y=X\gamma+\sigma\epsilon$ with independent standard-normal errors and $\sigma^2=\gamma^\top\Sigma\gamma$ (SNR 1). |
| m6, 200 rows, 500 predictors, 12 signals | Three independent equicorrelated Gaussian blocks with $\rho=0.5$ and slopes $(1,1,1,-1)$; 488 independent null predictors. | Same Gaussian model, zero intercept, $\sigma=2$ (SNR 3). Each negative slope has a positive population marginal association. |
| CPS1985, 267 training rows, 15 predictors, nine signals | Random half of the actual rows and a lasso-selected, OLS-refitted sparse truth. All nine signals have the correct marginal sign on the full design. | Gaussian response from the calibrated intercept and slopes, $\sigma=0.43009$ (SNR 0.52). |
| BostonHousing2, 253 training rows, 12 predictors, eight signals | Random half of the actual rows and the sparse truth described above. Distance has the wrong marginal sign. | Same calibrated Gaussian design, $\sigma=0.19446$ (SNR 3.42). |

The imposed priors start from the known signal signs. The “flipped” scenarios sign all signals and randomly reverse the specified share (rounded to a whole count). Thus 25% means four of 15 in m1, three of 12 in m6 and two in each observed-row design. “Half correct” signs a random half, rounded up. “Mixed” signs half the signals, flips about a third of those labels, and randomly signs as many nulls as there are signals, subject to availability. The other scenarios test random signs, null-only labels, and labeling nulls alongside correct or flipped signals. The original subject-matter priors on CPS and Boston cover six and eight signals correctly, respectively, plus two nulls in each. The deliberate flips are a separate experiment. [Prior generator](../sign_prior_robustness/robust_lib.R)

**Three ways of supplying the same directions.** The *marginal-weight* option replaces the first-stage directions and keeps the univariate magnitudes, recalculated in every training fold. *Max* assigns unit signs to the labeled predictors and gives them the largest standardized univariate weight. *Max_sp* uses the same max weights and applies the sign penalty only to labeled predictors. Supplied signs on signals alone convey support information to the max variants. Plain suni2D supplies no external signs. In the tables, **CV min** and **1-SE** are the method's full-grid CV minimum and its own 1-SE choice. The latter uses the penalty thresholds at the grid’s own minimum, then favors stronger sign enforcement within one SE. [Implementation](../sign_prior_robustness/robust_lib.R) · [suni2D 1-SE selection](../../../R/utilities.R)

**Two baseline cutoffs reveal a consequential difference in this experiment.** The *matched* cutoff uses the better of the two endpoints on the plain suni2D grid, exactly as in mixD. The *standalone* cutoff uses the lower CV minimum of separately fitted adalasso_uni and uniLasso and adds that fit's SE. Each cutoff is recomputed per replicate. Standalone uniLasso without leave-one-out constructs its first-stage predictors before CV; plain suni2D recomputes its univariate fit inside each training fold. The penalty grids and SE calculations can also differ. On m1, uniLasso supplied the lower minimum in 200 of 200 standalone comparisons and in 114 of 200 matched-endpoint comparisons. On m6 these counts were 121 and six. This difference matters when interpreting a pass rate. The final column of each method table reports the two pass counts in matched / standalone order. [Archived standalone baselines](../sign_prior_robustness/results/summary/base.csv.gz) · [Selection and grid summary](prior_sensitivity_summary.csv)

### Synthetic designs with partially or completely wrong directions

For the three standalone baselines, the sign counts and eligibility refer to **CV min** (the saved baseline selection). For every suni2D row, they refer to **1-SE**. A dash marks an unreported baseline 1-SE fit. RPE and SSE show both selections wherever available. All means in these tables use all 200 replicates. Prediction and sign summaries come from the original Argon outputs; SSE uses full-data refits at the saved CV-selected grid positions (or the standalone CV minimum). Across the 47,200 fit–replicate selections, reconstructed RPE differed from the archived value by at most 0.000016. SSE is the sum of squared slope errors on all predictors, excluding the intercept. Smaller SSE is better **within a design**. In both m1 and m6 the signal signs and magnitudes are known exactly.

**m1, SNR 1.** All 15 true signals are positive. Opposite-sign estimates are infrequent, so the number of positive signals retained is more informative than the reversal count alone.

| Fit or supplied directions | RPE, CV min / 1-SE | Coefficient SSE, CV min / 1-SE | Correct / reversed / false positives | Within matched / standalone (of 200) |
|---|---:|---:|---:|---:|
| Lasso | 0.3419 / — | 31.514 / — | 8.29 / 0.04 / 15.52 | 199 / 24 |
| adalasso_uni | 0.2935 / — | 30.828 / — | 7.88 / 0.00 / 7.39 | 199 / 49 |
| uniLasso | 0.4474 / — | 49.775 / — | 9.08 / 0.03 / 20.92 | 200 / 200 |
| Plain suni2D | 0.3050 / 0.3040 | 32.344 / 32.090 | 7.88 / 0.00 / 8.20 | 200 / 49 |
| All signals correct, marginal weights | 0.3051 / 0.3041 | 32.352 / 32.098 | 7.88 / 0.00 / 8.21 | 200 / 49 |
| Half the signals correct, marginal weights | 0.3051 / 0.3041 | 32.352 / 32.098 | 7.88 / 0.00 / 8.21 | 200 / 49 |
| 25% flipped, marginal weights | 0.3055 / 0.3557 | 32.509 / 36.510 | 6.42 / 0.01 / 7.72 | 196 / 29 |
| 50% flipped, marginal weights | 0.3089 / 0.4026 | 32.625 / 37.071 | 5.44 / 0.00 / 6.05 | 194 / 13 |
| All flipped, marginal weights | 0.2950 / 0.4557 | 30.961 / 33.991 | 5.54 / 0.00 / 5.75 | 194 / 0 |
| Mixed coverage and errors, marginal weights | 0.3139 / 0.3393 | 33.755 / 35.793 | 6.69 / 0.00 / 7.15 | 197 / 38 |
| All signals correct, max | 0.2245 / 0.2231 | 25.667 / 25.361 | 10.12 / 0.00 / 5.32 | 200 / 111 |
| 25% flipped, max | 0.2300 / 0.2741 | 26.375 / 30.676 | 8.15 / 0.04 / 4.41 | 197 / 61 |
| 25% flipped, max_sp | 0.2199 / 0.2714 | 25.162 / 30.348 | 8.15 / 0.04 / 4.20 | 197 / 61 |
| All flipped, max | 0.2097 / 0.3577 | 23.633 / 26.250 | 7.50 / 0.04 / 3.50 | 188 / 11 |
| All flipped, max_sp | 0.2061 / 0.3565 | 23.233 / 26.166 | 7.50 / 0.04 / 3.47 | 188 / 11 |
| Correct signals + signed nulls, max | 0.3392 / 0.3029 | 34.746 / 31.023 | 8.99 / 0.00 / 13.41 | 193 / 49 |
| Only nulls signed, marginal weights | 0.2759 / 0.2588 | 30.430 / 28.917 | 8.30 / 0.00 / 5.48 | 199 / 75 |
| Random signs on all, marginal weights | 0.3076 / 0.3744 | 33.242 / 37.620 | 5.70 / 0.01 / 4.86 | 193 / 22 |
| Flipped signals + signed nulls, marginal weights | 0.3013 / 0.4408 | 31.504 / 32.273 | 5.40 / 0.00 / 3.88 | 190 / 1 |
| Correct signals + signed nulls, marginal weights | 0.2764 / 0.2593 | 30.504 / 28.990 | 8.31 / 0.00 / 5.56 | 199 / 75 |

In m1, with marginal weights, flipping 25% of signal labels reduced correctly signed signals at the method’s own 1-SE choice from 7.88 to 6.42. Its RPE rose from 0.3041 to 0.3557. With all labels flipped, it recovered 5.54 signals at RPE 0.4557. Almost all the missing signals were omitted.

**m6, SNR 3.** Nine true slopes are positive and three are negative. A prior confined to the 12 signals also identifies the support. Compare max with max_sp on the same signed subset, and with the rows that label nulls as well.

| Fit or supplied directions | RPE, CV min / 1-SE | Coefficient SSE, CV min / 1-SE | Correct / reversed / false positives | Within matched / standalone (of 200) |
|---|---:|---:|---:|---:|
| Lasso | 0.6409 / — | 4.081 / — | 11.03 / 0.00 / 51.89 | 89 / 39 |
| adalasso_uni | 0.4658 / — | 3.033 / — | 11.29 / 0.00 / 24.82 | 200 / 156 |
| uniLasso | 0.9066 / — | 5.809 / — | 9.01 / 0.00 / 40.66 | 170 / 168 |
| Plain suni2D | 0.4655 / 0.5995 | 3.030 / 4.211 | 10.09 / 0.00 / 16.68 | 200 / 64 |
| All signals correct, marginal weights | 0.4662 / 0.4665 | 3.030 / 3.031 | 11.29 / 0.00 / 24.80 | 200 / 156 |
| Half the signals correct, marginal weights | 0.4654 / 0.5576 | 3.030 / 3.815 | 10.55 / 0.00 / 20.57 | 200 / 94 |
| 25% flipped, marginal weights | 0.4663 / 0.6197 | 3.037 / 4.262 | 10.16 / 0.00 / 17.61 | 200 / 54 |
| 50% flipped, marginal weights | 0.4655 / 0.6189 | 3.030 / 4.267 | 10.23 / 0.00 / 16.40 | 200 / 50 |
| All flipped, marginal weights | 0.4653 / 0.6198 | 3.030 / 4.279 | 10.24 / 0.00 / 15.45 | 200 / 54 |
| Mixed coverage and errors, marginal weights | 0.4656 / 0.6156 | 3.031 / 4.290 | 9.99 / 0.00 / 16.52 | 200 / 55 |
| All signals correct, max | 0.1792 / 0.1792 | 1.057 / 1.058 | 12.00 / 0.00 / 9.66 | 200 / 199 |
| 25% flipped, max | 0.1790 / 0.2814 | 1.057 / 1.846 | 11.90 / 0.00 / 7.92 | 200 / 195 |
| 25% flipped, max_sp | 0.1790 / 0.2856 | 1.057 / 1.862 | 11.89 / 0.00 / 8.41 | 200 / 195 |
| All flipped, max | 0.1790 / 0.2761 | 1.057 / 1.793 | 11.95 / 0.00 / 8.38 | 200 / 195 |
| All flipped, max_sp | 0.1790 / 0.2770 | 1.057 / 1.797 | 11.95 / 0.00 / 8.44 | 200 / 195 |
| Correct signals + signed nulls, max | 0.5111 / 0.4906 | 3.107 / 2.996 | 11.65 / 0.00 / 47.47 | 152 / 116 |
| Only nulls signed, marginal weights | 0.4742 / 0.5786 | 3.088 / 4.120 | 9.98 / 0.00 / 13.79 | 200 / 77 |
| Random signs on all, marginal weights | 0.4644 / 0.6042 | 2.984 / 4.195 | 10.21 / 0.00 / 14.08 | 199 / 66 |
| Flipped signals + signed nulls, marginal weights | 0.4658 / 0.6185 | 3.032 / 4.302 | 10.17 / 0.00 / 13.48 | 200 / 51 |
| Correct signals + signed nulls, marginal weights | 0.3641 / 0.3476 | 2.246 / 2.167 | 11.69 / 0.00 / 22.62 | 200 / 186 |

In m6, max-weight suni2D at its own 1-SE choice retained 11.95 of 12 directions even with all signal labels flipped. Its mean RPE rose from 0.1792 with correct labels to 0.2761, and 195 of 200 fits still met the standalone cutoff. In both cases the labeled subset revealed exactly which variables were signals. Giving random labels and the same maximum weight to every null, alongside correct signal signs, produced 47.47 false positives and RPE 0.4906.

### Observed predictor rows under the same imposed errors

CPS and Boston are the **only** empirical-row designs in the randomized damage experiment. The Boston table here uses 200 fresh sensitivity replicates and artificial sign labels; the earlier Boston table uses 100 replicates and domain labels. The 22-dataset experiment tests the recorded priors, including naturally occurring disagreements. Its realistic-noise counterexamples include GrowthData and pension401k. The table of all nine datasets with conflicting recorded signs follows the randomized experiment.

**CPS1985, nine true signals**

| Fit or supplied directions | RPE, CV min / 1-SE | Coefficient SSE, CV min / 1-SE | Correct / reversed / false positives | Within matched / standalone (of 200) |
|---|---:|---:|---:|---:|
| Lasso | 0.0539 / — | 0.077 / — | 8.65 / 0.03 / 3.34 | 200 / 200 |
| adalasso_uni | 0.0571 / — | 0.081 / — | 8.57 / 0.04 / 2.66 | 200 / 200 |
| uniLasso | 0.0553 / — | 0.070 / — | 8.54 / 0.00 / 1.74 | 200 / 200 |
| Plain suni2D | 0.0573 / 0.0565 | 0.082 / 0.079 | 8.62 / 0.00 / 2.32 | 200 / 200 |
| All signals correct, marginal weights | 0.0568 / 0.0559 | 0.082 / 0.079 | 8.64 / 0.00 / 2.36 | 200 / 200 |
| Half the signals correct, marginal weights | 0.0568 / 0.0561 | 0.082 / 0.079 | 8.63 / 0.00 / 2.37 | 200 / 200 |
| 25% flipped, marginal weights | 0.0595 / 0.1096 | 0.088 / 0.132 | 7.06 / 0.01 / 2.34 | 186 / 131 |
| Mixed coverage and errors, marginal weights | 0.0582 / 0.1055 | 0.083 / 0.122 | 7.10 / 0.00 / 1.74 | 185 / 125 |
| 25% flipped, max | 0.0488 / 0.1004 | 0.062 / 0.106 | 7.21 / 0.01 / 1.01 | 198 / 155 |
| 25% flipped, max_sp | 0.0487 / 0.1009 | 0.062 / 0.108 | 7.21 / 0.01 / 1.12 | 198 / 154 |

**BostonHousing2, eight true signals**

| Fit or supplied directions | RPE, CV min / 1-SE | Coefficient SSE, CV min / 1-SE | Correct / reversed / false positives | Within matched / standalone (of 200) |
|---|---:|---:|---:|---:|
| Lasso | 0.0536 / — | 0.063 / — | 7.49 / 0.06 / 2.60 | 200 / 200 |
| adalasso_uni | 0.0575 / — | 0.066 / — | 7.45 / 0.15 / 2.83 | 200 / 200 |
| uniLasso | 0.1314 / — | 0.420 / — | 6.08 / 0.00 / 0.55 | 130 / 121 |
| Plain suni2D | 0.0558 / 0.1187 | 0.067 / 0.373 | 6.60 / 0.00 / 0.61 | 197 / 148 |
| All signals correct, marginal weights | 0.0504 / 0.0466 | 0.058 / 0.060 | 7.41 / 0.00 / 1.68 | 200 / 200 |
| Half the signals correct, marginal weights | 0.0527 / 0.0840 | 0.061 / 0.226 | 6.97 / 0.00 / 1.08 | 198 / 173 |
| 25% flipped, marginal weights | 0.0575 / 0.1282 | 0.067 / 0.272 | 6.56 / 0.04 / 1.83 | 199 / 126 |
| Mixed coverage and errors, marginal weights | 0.0575 / 0.1226 | 0.063 / 0.223 | 6.69 / 0.02 / 1.63 | 199 / 145 |
| 25% flipped, max | 0.0513 / 0.1247 | 0.065 / 0.253 | 6.81 / 0.03 / 1.42 | 197 / 142 |
| 25% flipped, max_sp | 0.0510 / 0.1270 | 0.062 / 0.237 | 6.79 / 0.01 / 2.11 | 196 / 143 |

For the two-flip case the table below follows **only the two deliberately mislabeled signals**. The triples are average counts per replicate, ordered **correct / omitted / follows the incorrect sign**, and sum to two before rounding. The last column recomputes the averages among fits inside the matched cutoff. “Within” therefore has an explicit denominator even when the selected fit misses the budget.

| Design | Marginal-weight suni2D rule | All 200 replicates | Within matched (of 200) | Within standalone (of 200) | Among matched-eligible replicates |
|---|---|---:|---:|---:|---:|
| CPS | CV min | 1.665 / 0.325 / 0.010 | 200 | 200 | 1.665 / 0.325 / 0.010 |
| CPS | 1-SE | 0.390 / 1.595 / 0.015 | 186 | 131 | 0.328 / 1.656 / 0.016 |
| Boston | CV min | 1.705 / 0.250 / 0.045 | 200 | 200 | 1.705 / 0.250 / 0.045 |
| Boston | 1-SE | 0.935 / 1.020 / 0.045 | 199 | 126 | 0.935 / 1.025 / 0.040 |

On CPS, the marginal-weight 1-SE fit with two flips omitted 1.595 of those two signals per replicate. Its mean RPE rose from 0.0565 (plain suni2D, 1-SE) to 0.1096. On Boston, the corresponding RPEs were 0.1187 and 0.1282. **RPE is excess prediction MSE divided by the noise variance.** Expected total prediction MSE is $\sigma^2(1+\mathrm{RPE})$, so those changes imply approximately 5.0% and 0.85% increases in *total* MSE. For observed rows, the expectation here averages over fresh noise on the held-out rows.

### Selecting for agreement with the supplied prior inside the baseline set

For each sign-prior grid, first discard cells above the baseline cutoff. Of the eligible cells choose the one with the fewest **nonzero estimates opposite to a supplied direction**, breaking ties by lowest CV loss and then grid order. This additional analysis uses only supplied labels and training CV to choose a cell. Truth is used **after selection** to count correct and reversed signals. A zero estimate satisfies either direction, so a gain in prior agreement can coexist with signal loss. When no cell qualifies, that replicate counts against the eligible total and contributes no selected score. The two reference columns can therefore average over different replicates. The downloadable summary gives the number recovering every signal under each cutoff, along with conditional SSE for the original selections. [Complete results, including max and max_sp](prior_sensitivity_summary.csv)

| Design | Directions on true signals, marginal weights | Eligible, matched (of 200) | Matched: RPE / correct / reversed | Eligible, standalone (of 200) | Standalone: RPE / correct / reversed |
|---|---|---:|---:|---:|---:|
| m1 | All signals correct | 200 | 0.304 / 7.87 / 0.00 | 49 | 0.274 / 6.84 / 0.00 |
| m1 | 25% flipped | 199 | 0.353 / 6.29 / 0.01 | 53 | 0.298 / 6.21 / 0.00 |
| m1 | 50% flipped | 199 | 0.385 / 5.34 / 0.01 | 49 | 0.324 / 5.45 / 0.00 |
| m1 | All flipped | 199 | 0.399 / 5.07 / 0.00 | 49 | 0.320 / 5.59 / 0.00 |
| m6 | All signals correct | 200 | 0.466 / 11.29 / 0.00 | 156 | 0.416 / 11.46 / 0.00 |
| m6 | 25% flipped | 200 | 0.555 / 10.24 / 0.00 | 156 | 0.467 / 10.92 / 0.00 |
| m6 | 50% flipped | 200 | 0.551 / 10.21 / 0.00 | 156 | 0.459 / 10.90 / 0.00 |
| m6 | All flipped | 200 | 0.562 / 9.94 / 0.00 | 156 | 0.480 / 10.60 / 0.00 |
| Boston | All signals correct | 200 | 0.050 / 7.42 / 0.00 | 200 | 0.050 / 7.42 / 0.00 |
| Boston | 25% flipped | 200 | 0.099 / 6.46 / 0.06 | 200 | 0.097 / 6.48 / 0.06 |
| Boston | All flipped | 200 | 0.122 / 5.50 / 0.06 | 200 | 0.122 / 5.55 / 0.05 |
| CPS | All signals correct | 200 | 0.057 / 8.63 / 0.00 | 200 | 0.057 / 8.63 / 0.00 |
| CPS | 25% flipped | 200 | 0.098 / 7.05 / 0.02 | 200 | 0.093 / 7.21 / 0.02 |
| CPS | All flipped | 200 | 0.122 / 6.47 / 0.00 | 200 | 0.108 / 6.80 / 0.01 |

![Eligibility under each baseline cutoff and mean number of correctly signed signals as more labels are flipped in m1 and m6](prior_damage.png)

*Figure 2.* Marginal-weight suni2D selected for agreement with the supplied labels. The top panels count replicates with at least one eligible cell. The bottom panels average correctly signed signals over those replicates. The matched and standalone curves can therefore summarize different subsets of the 200 replicates. [Figure code](plot_prior_damage.R) · [Underlying scores](prior_sensitivity_summary.csv)

There is no common percentage of wrong labels at which prediction or sign recovery suddenly fails. In m1 the first four flipped directions reduced correct recovery from 7.87 to 6.29 of 15 under the matched cutoff; complete reversal reduced it to 5.07, although 199 of 200 replicates still had an eligible cell. Under the standalone cutoff a fully flipped marginal-weight grid had a qualifying cell in only 49 of 200. Its own 1-SE fit qualified in **zero**. In m6, complete reversal left 9.94 of 12 correct under the matched cutoff, versus 11.29 with correct labels. For m6, the selected fit both passed the matched cutoff and retained **all 12** true directions in 113 of 200 replicates with correct labels, 61 with 25% flipped, 55 with 50% flipped, and 42 with every signal label flipped. These counts require correct nonzero estimates on all signals and allow false positives. For m1 the corresponding count was zero at all four levels. On the observed rows, two flipped labels reduced this joint count from 91 to 23 of 200 in Boston and from 138 to 12 in CPS. Passing a prediction cutoff and recovering each important coefficient are separate empirical outcomes.

The accompanying summary also gives a **truth-based upper bound** within each eligible grid: maximize the number of correctly signed signals, then minimize reversals, false positives and CV loss. This distinguishes an eligible cell's existence from what an analyst can select using a damaged prior. [All scenarios, both cutoffs and selection rules](prior_sensitivity_summary.csv)

<details>
<summary>Reproduce the matched-cutoff, prior-agreement choice for one original robustness replicate</summary>

Run from the Argon `sign_robustness` study directory. Changing the fit name changes the supplied directions and interface. A replicate can have an empty eligible set.

```r
r <- readRDS("results/reps/m6_r001.rds")
plain <- r$fits[["none"]]
endpoints <- c(1L, ncol(plain$cvm))
min_rows <- vapply(endpoints, function(a) which.min(plain$cvm[, a]), integer(1))
end_cells <- cbind(min_rows, endpoints)
best <- which.min(plain$cvm[end_cells])
cutoff <- (plain$cvm + plain$cvsd)[end_cells][best]

grid <- r$fits[["flip25:sign"]]
eligible <- which(is.finite(grid$cvm) & grid$cvm <= cutoff)
if (length(eligible)) {
  rank <- order(grid$counts$viol[eligible], grid$cvm[eligible], eligible)
  chosen <- eligible[rank[1L]]
  c(cv_loss = grid$cvm[chosen], cutoff = cutoff, RPE = grid$rpe[chosen],
    correct = grid$counts$true[chosen], reversed = grid$counts$wrong[chosen],
    prior_violations = grid$counts$viol[chosen])
}
```

</details>

### Where the recorded domain signs disagree with the fitted truth

The 22-dataset study gives another check on how far the CPS and Boston findings extend. Nine datasets have at least one signed signal pointing the other way under the fitted truth. The table includes **all nine** at realistic noise. It follows just those mislabeled signals under theory suni2D with max weights at 1-SE, using 100 replicates per design. The final column is a ratio of mean held-out losses to **lasso at 1-SE** (RPE for regression, excess deviance for classification). These priors are the recorded domain beliefs; the number and identity of errors were fixed by the calibrated truth. [Design inventory](../../sign_prior_data/simulation/results/sim_designs.csv) · [Per-design sign fates and loss](../../sign_prior_data/simulation/results/sim_by_design.csv)

| Dataset | Mislabeled signals | Estimated with true sign | Omitted | Follows incorrect prior | Loss / lasso 1-SE |
|---|---:|---:|---:|---:|---:|
| Auto | 1 | 0.00 | 0.99 | 0.01 | 0.426 |
| GrowthData | 7 | 0.04 | 6.64 | 0.32 | 1.340 |
| HMDA | 1 | 0.00 | 0.63 | 0.37 | 0.341 |
| Pima | 1 | 0.00 | 0.77 | 0.23 | 0.340 |
| equity_premium_macro | 3 | 0.00 | 2.88 | 0.12 | 0.787 |
| equity_premium_macro_tech | 12 | 0.00 | 10.53 | 1.47 | 0.749 |
| pension401k | 1 | 0.49 | 0.47 | 0.04 | 1.077 |
| prostate | 2 | 0.01 | 1.70 | 0.29 | 0.470 |
| winequality_red | 1 | 0.00 | 0.79 | 0.21 | 0.315 |

Omission was the most frequent outcome for the mislabeled signals in eight of the nine datasets. In pension401k, recovery of the true sign was slightly more frequent. The equity macro-plus-technical fit beat lasso on prediction while omitting 10.53 of its 12 mislabeled effects. In GrowthData, sign recovery and prediction both suffered.

## Observed-outcome comparison

Here the 17 regression and five binary datasets retain their **original responses**. Each method trains on the same 100 random half-samples and uses the same ten inner CV folds per split. Binary splits and folds are stratified. The regression score is held-out MSE. The classification scores are misclassification rate (used below) and deviance. Signs come from the same domain rationales and training-fold calculations described above. A **violation** is a selected predictor whose coefficient opposes its supplied direction. Reporting how many signed predictors were retained prevents a model that drops a variable from receiving credit for recovering its direction. The true conditional coefficients are unknown. [Split generation](../../sign_prior_data/prepare_sign_data.R) · [Fitting and scoring](../../sign_prior_data/sign_data_lib.R) · [All models and classification deviance](../../sign_prior_data/results/tables.md)

### Is prediction within one SE of competing methods?

The 1-SE in a model's name describes how its **training CV** selected tuning parameters. To answer a second question about **held-out prediction**, pair the two models on each split $k$ and compute $d_k=L_{\mathrm{prior},k}-L_{\mathrm{reference},k}$. The entries below count datasets for which $\bar d$ is below $-\mathrm{SE}$, within $\pm\mathrm{SE}$, or above $+\mathrm{SE}$, where $\mathrm{SE}=\operatorname{sd}(d_k)/\sqrt K$ and $K$ is the number of common successful splits. This describes variation across repeated splits of the same observations. An equivalence claim would additionally require a prespecified margin and an inferential design appropriate to the target population. [Split-level losses and violations](../../sign_prior_data/results/raw.csv)

The observed-outcome archive includes 1-SE selections for adalasso_uni on the Gaussian datasets and for plain suni2D on all 22 datasets. The remaining reference rows use the available CV minima. [Baseline comparison coverage](sign_prior_comparison_coverage.md)

| Held-out reference | Theory signs, marginal weights, 1-SE (lower / within / higher) | Theory signs, max weights, 1-SE (lower / within / higher) |
|---|---:|---:|
| adalasso_uni, 1-SE (17 Gaussian datasets) | 14 / 0 / 3 | 14 / 0 / 3 |
| Plain suni2D, 1-SE | 8 / 7 / 7 | 16 / 4 / 2 |
| Lasso, CV min | 10 / 4 / 8 | 14 / 5 / 3 |
| adalasso_uni, CV min | 14 / 2 / 6 | 19 / 1 / 2 |
| adalasso_lasso, CV min | 11 / 4 / 7 | 16 / 2 / 4 |
| uniLasso, CV min | 11 / 5 / 6 | 18 / 2 / 2 |

Among the 17 Gaussian datasets, the max-weight theory fit had lower held-out MSE than adalasso_uni at 1-SE by more than one paired SE on 14, and higher MSE on three. Across both outcome types, the max-weight theory fit had held-out error **lower than or within one paired SE of lasso on 19 of 22 datasets**, and of the adaptive lasso on 20. Both theory-guided 1-SE fits had zero prior violations across all splits on 21 datasets. On GrowthData their mean violation counts were 0.16 (marginal weights) and 0.09 (max weights). For the adaptive-lasso comparison, only 73 HMDA splits had successful fits for both methods. All lasso comparisons used 100 splits. On **18 of 22 datasets**, the max-weight fit met both criteria together: held-out loss no more than one paired SE above lasso and zero opposing signs across the 100 splits. [Per-dataset results](../../sign_prior_data/results/summary.csv) · [Fit failures](../../sign_prior_data/AUDIT.md)

![Held-out error differences from lasso and mean sign-prior violations across all 22 observed datasets](observed_signs.png)

*Figure 3.* Each point on the left is $100\bar d/\bar L_{\rm lasso}$. Bars span one paired split SE on that scale. A bar crossing zero is a “within” result; a bar entirely to the left favors the prior fit. On the right, open circles show lasso violations. Stars mark the five binary datasets. A precise difference can still be small in practical units: on Computers the max-weight excess over lasso was 0.0021% (SE 0.0012%). [Figure code](plot_observed_signs.R) · [Underlying split data](../../sign_prior_data/results/raw.csv)

In each cell the methods are ordered **adalasso_uni at CV min / plain suni2D at 1-SE / theory signs with marginal weights at 1-SE**. Signed predictors retained and violations are mean counts per split. The denominator for the error ratios is lasso at CV min.

| Dataset | Held-out error / lasso | Signed predictors retained | Mean prior violations |
|---|---:|---:|---:|
| BostonHousing2 | 1.000 / 1.103 / 0.992 | 9.94 / 6.99 / 9.95 | 0.00 / 0.00 / 0.00 |
| Cigar | 1.000 / 1.037 / 1.000 | 3.00 / 2.00 / 3.00 | 0.00 / 0.00 / 0.00 |
| SwissLabor | 1.000 / 1.033 / 0.997 | 6.91 / 4.39 / 6.82 | 0.17 / 0.26 / 0.00 |
| smoke | 1.000 / 1.025 / 0.999 | 4.82 / 3.78 / 4.45 | 0.37 / 0.32 / 0.00 |
| pension401k | 1.000 / 1.020 / 1.020 | 5.90 / 4.28 / 4.28 | 1.08 / 0.00 / 0.00 |
| GrowthData | 1.018 / 1.056 / 1.056 | 3.17 / 3.32 / 4.37 | 0.80 / 0.59 / 0.16 |

These examples were chosen after inspection. On housing and cigarette demand, the sign-only fit improved prediction while retaining predictors that plain suni2D often omitted. On SwissLabor and smoke it also removed disagreements. On pension401k, both 1-SE fits avoided violations at a cost of about 2% in MSE relative to lasso, which averaged 0.94 violations. Thus agreement can accompany a predictive gain, a tie, or a cost. The random splits assess performance under this sampling scheme; equity forecasting and prediction in new states would require chronological or state-held-out validation. [Dataset-level comparison](../../sign_prior_data/results/tables.md) · [Validation scope](../../sign_prior_data/AUDIT.md)

### Cigar: which sign did the model keep?

Cigar was selected after inspection because a named price variable has a clear economic direction, an opposing marginal association on every split, and a predictive consequence that can be isolated by refitting one restriction. It illustrates the mechanism; the 22-dataset summary supplies the frequency comparison. The response is log cigarette sales per person in a state. Holding the home price fixed, a rise in the neighboring-state price reduces the incentive to buy cigarettes across the border, giving a positive prior for `log_real_pimin`. Its marginal slope was negative in **all 100 training splits**. In the original split replay, the CV-minimum adaptive lasso estimated a positive adjusted slope in every split. The contrast below isolates the role of the anchor: plain suni2D at 1-SE omitted this price in every split, whereas the theory-guided fit retained the positive effect every time. [Sign rationale](../../sign_prior_data/sign_priors.csv) · [Full-data marginal and adjusted signs](../../sign_prior_data/sign_check.csv) · [Baltagi and Levin on cross-border cigarette demand](https://www.sciencedirect.com/science/article/abs/pii/0954349X92900104)

| Method | Held-out MSE | Neighboring price positive / zero / negative (100 splits) | Signed predictors retained (of 3) | Violations |
|---|---:|---:|---:|---:|
| Lasso, CV min | 0.02697 | 100 / 0 / 0 | 3 | 0 |
| adalasso_uni, CV min | 0.02697 | 100 / 0 / 0 | 3 | 0 |
| adalasso_uni, 1-SE | 0.02867 | 100 / 0 / 0 | 3 | 0 |
| adalasso_lasso, CV min | 0.02697 | 100 / 0 / 0 | 3 | 0 |
| uniLasso, CV min | 0.02796 | 0 / 100 / 0 | 2 | 0 |
| Plain suni2D, 1-SE | 0.02796 | 0 / 100 / 0 | 2 | 0 |
| Theory signs, marginal weights, 1-SE | 0.02697 | 100 / 0 / 0 | 3 | 0 |
| Theory signs, max weights, 1-SE | 0.02697 | 100 / 0 / 0 | 3 | 0 |

At the same 1-SE tuning convention, adalasso_uni also retained the positive price effect on all 100 splits. The marginal-weight theory fit had 5.92% lower mean MSE (paired SE 0.35 percentage points). Its mean MSE was **0.0004% above lasso at CV min** (paired SE **0.0030%**), well within one SE. Its advantage over the plain 1-SE fit is visible in both the retained direction and the held-out loss. A separate OLS check on the identical splits restricted only the neighboring-price coefficient to be nonpositive. The restricted fit set it to zero each time and refitted the other five slopes. Mean test MSE rose from 0.02697 to 0.02796 (+3.68%), with higher error on 99 of 100 splits. This supports allowing a positive conditional association under this specification. [Observed Cigar data](../../sign_prior_data/data/gaussian/Cigar.csv) · [Saved benchmark scores](../../sign_prior_data/results/summary.csv)

<details>
<summary>Reproduce the single-coefficient Cigar check from the package root</summary>

```r
source("inst/true_data_argon/real_data_lib.R")
cigar <- read.csv("inst/sign_prior_data/data/gaussian/Cigar.csv")
set.seed(sum(utf8ToInt("Cigar")))
splits <- draw_splits(cigar$target, "gaussian", nsplit = 100)
loss <- vapply(splits, function(split) {
  train <- cigar[split$train, ]
  test <- cigar[-split$train, ]
  free <- lm(target ~ ., data = train)
  stopifnot(cor(train$target, train$log_real_pimin) < 0,
            coef(free)[["log_real_pimin"]] > 0)
  constrained <- update(free, . ~ . - log_real_pimin)
  mse <- function(fit) mean((test$target - predict(fit, test))^2)
  c(free = mse(free), constrained = mse(constrained))
}, numeric(2))
rowMeans(loss)
mean(loss["constrained", ]) / mean(loss["free", ]) - 1
sum(loss["constrained", ] > loss["free", ])
```

</details>

## Reproducing the coefficient table

The coefficient-error file contains one row per replicate for each of the nine fits in the original replay for `mixD_snr5`. The `pos_` and `neg_` columns give fates within the positive and negative truths, and `null_pos` and `null_neg` split false positives by fitted direction. All 1,800 replayed fit–replicate pairs matched the archived reversed-signal, omitted-signal, correct-conflict and false-positive counts. The added CV membership counts, oracle scores and Computers coefficient errors were checked from the Argon replicate archives. The separate coverage note identifies additional selections calculated in this revision. [Comparison coverage](sign_prior_comparison_coverage.md) · [All reported mixD and Computers selections](controlled_sign_checks.csv.gz) · [Original nine-fit coefficient errors and sign counts](mixD_snr5_coefficient_errors.csv) · [Archived prediction and sign metrics](../linear_sign_rashomon/results/replicate_metrics.csv)

<details>
<summary>Calculate SSE from a refitted model or summarize all 200 replicates in R</summary>

Run from the package root with the study's sulnet 0.4.2 (commit `3afdd73`) and uniLasso 2.11. The local replay used R 4.5.0. The first calculation fits one replicate using the original selection code. The second reads the 200-replicate file behind the table.

```r
study <- "inst/simulation/linear_sign_rashomon"
source(file.path(study, "sign_rashomon_lib.R"))
source(file.path(study, "sign_rashomon_settings.R"))
des <- designs$mixD_snr5
r <- run_rep(des, 101L, seed_base = des$seed, prior = TRUE, keep_grid = FALSE)
rule <- sub("[.]col$", "", rownames(r$prior$rules))
slopes <- r$prior$rule_coef[-1L, match("anch1", rule)]
sum((slopes - r$beta)^2)

scores <- read.csv("inst/simulation/paper_notes/mixD_snr5_coefficient_errors.csv")
aggregate(sse ~ method, scores, function(v) c(mean = mean(v), mcse = sd(v) / sqrt(length(v))))
```

</details>
