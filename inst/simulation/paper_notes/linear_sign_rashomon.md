# Sign priors in suni2D: prediction, coefficient error and sign recovery

4 December 2026

suni2D can be told the expected direction of each effect. This note measures what that information buys, and what it costs when it is wrong.

Four studies compare suni2D with the lasso, two adaptive lassos and uniLasso. In every replicate all methods use the same ten cross-validation (CV) folds. Every method is reported at its CV minimum and at its own one-standard-error (1-SE) choice.

| Study | Predictors | Outcome | Signs given to suni2D | Scored against |
|---|---|---|---|---|
| [1. Designed sign conflicts](#2-study-1-designed-sign-conflicts) | Synthetic Gaussian, 17 settings | Simulated | The true signs (an oracle) | Known coefficients |
| [2. Real predictors, simulated outcomes](#3-study-2-real-predictors-simulated-outcomes) | Actual rows of 22 datasets | Simulated from coefficients calibrated on the real outcome | Signs written from subject-matter theory | Known coefficients |
| [3. Deliberately wrong signs](#4-study-3-deliberately-wrong-signs) | Synthetic (m6), and the rows of two of the datasets | Simulated | True signs with 0–100% flipped, or random signs | Known coefficients |
| [4. Observed outcomes](#5-study-4-observed-outcomes) | Actual rows of the 22 datasets | Observed | The theory signs of Study 2 | Held-out data, and the stated signs |

[Section 6](#6-priors-estimated-from-the-data) reruns suni2D on every replicate of the four studies with $\beta$ estimated from the data instead of supplied signs.

The notation follows the package:

- $\gamma$: the true conditional slopes;
- $\hat\gamma$: the fitted slopes;
- $\beta$: the vector passed to suni2D;
- $s_j\in\{-1,0,+1\}$: a supplied direction, where 0 means none.

## Summary

**Correct signs remove the usual price of the 1-SE rule (Study 1).** The study has 17 synthetic settings with 200 replicates each. In every setting some true effects have the opposite sign to their marginal association. Given the true signs, suni2D at its 1-SE choice:

- reversed no true signal in any setting;
- had lower prediction error than the CV-minimum fit of the lasso in 12 settings (higher in 3), of adalasso_uni in 14 (higher in 1) and of adalasso_lasso in 13 (higher in 2);
- had lower coefficient error than both adaptive lassos in all 17 settings, and never higher than the lasso's;
- had lower prediction error than every baseline's own 1-SE fit in all 17 settings (geometric-mean error ratios 0.59–0.65, and 0.22 against uniLasso).

**Subject-matter signs on real predictors (Study 2).** The predictors are the actual rows of 22 datasets, and the responses are simulated at realistic noise. Given signs written from subject-matter theory, suni2D at its 1-SE choice:

- had lower error than each baseline's own 1-SE fit in 46–47 of the 51 Gaussian designs and in all 15 binary designs;
- had lower error than the baselines' CV minima in 30–40 of the 51 Gaussian designs (against the lasso: 30 lower, 15 higher) and in 10–15 of the 15 binary designs;
- almost never contradicted a supplied sign: 0.023 violations per replicate in the Gaussian designs and none in the binary ones, against 0.408 and 0.305 for the lasso's CV minimum.

Among the 16 fits that do not use the true signs, a theory-sign suni2D fit had the lowest mean error in 34 of the 51 Gaussian designs and in 12 of the 15 binary designs.

**Wrong signs are caught at the CV minimum and almost never followed at the 1-SE choice (Study 3).**

- At the CV minimum, flipping a quarter, half or all of the supplied signal signs raised suni2D's RPE by at most 0.0022 (under 4%) in the three main designs, relative to suni2D without a prior.
- At the 1-SE choice, wrong signs raised the error to about the level of the baselines' own 1-SE fits. A mislabeled signal was almost always kept with its correct sign or set to zero. Per replicate, at most 0.05 of the 2–6 mislabeled signals followed the wrong label when a quarter or half of the signs were flipped, and at most 0.12 of the 8–12 when all were.
- The harmful case is a prior that labels many irrelevant predictors as important.

**Observed outcomes (Study 4).** The 22 datasets keep their real responses, with 100 random half-splits each. With the theory signs, suni2D at its 1-SE choice:

- had no prior violation on any split in 21 datasets, where the lasso's CV minimum had none in 5;
- kept 79% of the signed predictors, where the baselines' 1-SE fits kept 40–50%;
- had lower held-out error than the lasso's CV minimum in 14 datasets, was within one paired SE in 5, and was higher in 3 (by 0.002%, 0.14% and 2.0%).

On cigarette demand it kept the positive cross-border price effect on all 100 splits, at the lasso's CV-minimum error. uniLasso, and suni2D without a prior at its 1-SE choice, dropped it.

**Priors estimated from the data (Section 6).** With $\beta$ taken from a cross-validated lasso instead of supplied signs (package defaults), suni2D at its CV minimum:

- in Study 1 had the mean RPE of the true-sign 1-SE fit (0.177 each) and lower RPE than the lasso's CV minimum in 11 of 17 settings (higher in 6), but higher coefficient error than the lasso in 16;
- on real predictor rows did not improve on suni2D without a prior (lower / within / higher in 14 / 17 / 20 Gaussian and 1 / 7 / 7 binary designs of Study 2, and in 8 / 4 / 10 datasets of Study 4) and was worse than the lasso's CV minimum (3 / 14 / 34, 1 / 1 / 13 and 3 / 5 / 14);
- had higher error than the theory-sign 1-SE fit in 35 of 51 Gaussian designs, all 15 binary designs and 16 of 22 observed datasets.

Relaxed-lasso and elastic-net priors gave similar results; the ridge prior gained less in Study 1. A predictor the lasso drops falls back to its univariate slope. In Study 1 this brought back signals with the right marginal sign; in m6 it brought back mostly nulls and conflict effects with the wrong sign (Table 21).

**Where suni2D does not win.**

- Against the single best baseline per design, chosen after seeing the results, the Study 2 theory-sign 1-SE fit was lower / within / higher in 24 / 8 / 19 Gaussian designs and in 9 / 4 / 2 binary designs.
- With half the noise, the CV minima of the lasso and the two adaptive lassos beat it in more Gaussian designs than they lose ([Appendix C](#c-study-2-at-strong-signal)).
- In Study 1, adalasso_lasso is better when $p\ge100$, and the lasso is 2–3% better in three dense settings.

## 1. Methods common to all studies

### 1.1 How a sign prior enters suni2D

The fitted model is

$$\frac{1}{2n}\lVert y-F\theta\rVert_2^2+\zeta\sum_j\lvert\theta_j\rvert+\tau\sum_j(\theta_j)_-,\qquad F_{ij}=X_{ij}\beta_j+\beta_{0j},\qquad \hat\gamma_j=\beta_j\hat\theta_j,$$

with the logistic loss for binary outcomes. Substituting $\theta_j=\gamma_j/\beta_j$ shows the two roles of $\beta_j$:

- **The lasso term** becomes $\zeta\lvert\gamma_j\rvert/\lvert\beta_j\rvert$. So $\lvert\beta_j\rvert$ is an adaptive-lasso weight: a larger $\lvert\beta_j\rvert$ means less shrinkage.
- **The sign term** becomes $\tau(\gamma_j/\beta_j)_-$. It charges an estimate only when $\operatorname{sign}(\hat\gamma_j)\ne\operatorname{sign}(\beta_j)$.
  - $\tau=0$ gives the adaptive lasso with weights $1/\lvert\beta_j\rvert$.
  - $\tau\ge\tau_{\mathrm{sat}}(\zeta)$ forces every nonzero $\hat\gamma_j$ to take the sign of $\beta_j$. Here $\tau_{\mathrm{sat}}(\zeta)$ is the smallest $\tau$ that does so.

By default, $\beta_j$ is the univariate slope $b_j$ of $y$ on $X_j$, so the default "prior" is the marginal direction. A supplied sign changes $\operatorname{sign}(\beta_j)$, and, depending on the interface, also $\lvert\beta_j\rvert$.

The settings common to every fit:

- penalty factors equal to 1, with no ridge term;
- `standardize = FALSE`;
- $\beta$ recomputed from the training data inside every CV fold.

**Table 1. Two ways of supplying signs**

| Interface (code name) | $\beta_j$ for a predictor given sign $s_j$ | Predictor without a sign | What the prior conveys |
|---|---|---|---|
| Marginal weights (`suni2D_sign`) | $s_j\lvert b_j\rvert$: the univariate slope's magnitude with the supplied sign | $b_j$ | Direction only. The weights are those of the univariate adaptive lasso. |
| Max weights (`suni2D_sign_max`, the package default) | $s_j\max_k\lvert r_k\rvert\cdot\operatorname{sd}(y)/\operatorname{sd}(X_j)$, where $r_k=\operatorname{Cor}(X_k,y)$ | $b_j$ | Direction and importance. On the standardized scale every signed predictor gets the weight of the strongest marginal predictor, that is, the smallest lasso penalty of any predictor. |

How each interface is passed in the code:

- **Marginal weights** pass $\beta_j=s_j\lvert r_j\rvert$ for every predictor, with $s_j=\operatorname{sign}(r_j)$ where no sign is supplied, and set `prior.anchor = "median"`. Because every predictor then carries a value, the package's rescaling gives exactly $s_j\lvert b_j\rvert$.
- **Max weights** pass the sign vector itself, with the default `prior.anchor = "max"`.
- **For binary outcomes**, $b_j$ is the univariate logistic slope. Marginal weights pass $s_j\lvert b_j\rvert\operatorname{sd}(X_j)$, which again becomes exactly $s_j\lvert b_j\rvert$. Max weights use the largest standardized logistic slope $\max_k\lvert b_k\rvert\operatorname{sd}(X_k)$ in place of $\max_k\lvert r_k\rvert\operatorname{sd}(y)$.
- **A third variant** uses max weights with `sign.penalty = "prior"`. It removes the sign penalty from predictors without a supplied sign. It appears only in Table 10.

Section 6 studies a third source of $\beta$, with no supplied signs: the coefficients of a cross-validated multivariate fit (`beta = "lasso"`, `"relaxed"`, `"enet"` or `"ridge"`).

[Prior implementation](../../../R/suni2D.r) · [Study code for the two interfaces](../../sign_prior_data/sign_data_lib.R)

### 1.2 Baselines

**Table 2. The four baselines**

| Method | Model | Tuning path |
|---|---|---|
| Lasso | glmnet on standardized predictors | `cv.glmnet`. Gaussian: 100 $\lambda$ values down to $10^{-4}\lambda_{\max}$. Binary: glmnet's default path. |
| adalasso_uni | Adaptive lasso with weights $1/\lvert b_j\rvert$. This is the model suni2D fits at $\tau=0$ without a prior. | 200 $\lambda$ values down to $10^{-6}\lambda_{\max}$. The weights are recomputed in every training fold. |
| adalasso_lasso | Adaptive lasso with weights $1/\lvert\hat\gamma^{\mathrm{lasso}}_j\rvert$, from the lasso at its own (inner) CV minimum. Predictors the lasso drops are excluded. | Same path as adalasso_uni. The first-stage lasso and its inner CV are refitted in every training fold. |
| uniLasso | Every nonzero coefficient takes the sign of its univariate slope (R package uniLasso 2.11) | `cv.uniLasso(loo = FALSE)`. Gaussian: 100 $\lambda$ values down to $10^{-4}\lambda_{\max}$. Binary: glmnet's default path. As implemented in the package, the univariate first stage is fitted once on the training sample and is not refitted in the folds, so its CV loss is optimistic. |

Gaussian glmnet fits use `glmnet.control(fdev = 0, devmax = 1)`, so that no path stops before its last $\lambda$. The CV loss is the squared error for Gaussian outcomes and the deviance for binary ones. [Baseline code](../sign_baseline_panel/panel_lib.R)

### 1.3 Tuning: the same folds and two rules for every method

**Folds.** Within a replicate, all methods use the same ten folds. For binary outcomes the folds are stratified by class.

**The baselines' 1-SE fit** is the largest $\lambda$ whose CV loss is within one SE of the minimum (glmnet's `lambda.1se`). The same rule is applied to the adaptive lassos.

**suni2D's 1-SE fit** comes from its two-dimensional $(\zeta,\tau)$ grid (`cv.suni2D`).

- *Definitions.* Let $(\zeta_{\min},\tau_{\min})$ be the CV-minimum cell. Let $t=\min\{\tau,\tau_{\mathrm{sat}}(\zeta)\}$ be the effective sign penalty, and $f=t/\tau_{\mathrm{sat}}(\zeta)$ its share of the way to the hard sign constraint.
- *Eligible cells* meet three conditions:
  1. the CV loss is at most the minimum plus its SE;
  2. $\zeta\ge\zeta_{\min}$;
  3. the negative-side threshold $\zeta+t$ is at least that of the minimum cell.

  So the chosen fit is never less penalized than the CV minimum, on either side.

- *Choice.* Among the eligible cells, the rule takes the largest $f$, then the smallest $\zeta$, then the largest $\tau$.

A lasso-type 1-SE rule spends the allowance on more shrinkage. suni2D's rule spends it first on enforcing the signs of $\beta$, at the smallest $\zeta$ that the allowance permits.

- When those signs are right, enforcing them is nearly free.
- When a sign is wrong, the only way to satisfy it within the allowance is to set that coefficient to zero.

[Rule](../../../R/utilities.R) · [CV driver](../../../R/cv.suni2D.r)

**Grids.** In every study, $\zeta$ takes 100 values down to $10^{-4}\zeta_{\max}$. The $\tau$ grid differs by study:

| Study | $\tau$ grid |
|---|---|
| 1 and 3 | 20 positions per $\zeta$, from $\tau=0$ to $\tau=\infty$. The intermediate values make the negative threshold $\zeta+\tau$ run geometrically from $\zeta$ to $\zeta+\tau_{\mathrm{sat}}(\zeta)$ (`tau.grid = "negative_threshold"`). |
| 2 and 4, Gaussian | One sequence for every $\zeta$: $\infty$, then 18 geometric values from $\tau_{\max}$ down to $10^{-4}\tau_{\max}$, then 0 (the rectangular grid). |
| 2 and 4, binary | $\tau=\zeta_{\max}\times\{10^3,1,10^{-0.25},\dots,10^{-3},0\}$, 15 values |

The CV folds refit the full-data grid.

**Standard errors.** The baselines use the fold-level SE: the SD of the ten fold means divided by $\sqrt{10}$. `cv.suni2D` uses the SE of the $n$ per-observation losses. Both estimate the SE of the same CV mean.

A check in Study 1 compared the two directly, at the $\tau=0$ fit, which is the same model as adalasso_uni. The ratio of suni2D's SE to adalasso_uni's:

- had median 1.03, with quartiles 0.89–1.23, over 3,971 replicates;
- had design medians between 1.00 and 1.07.

So suni2D's 1-SE allowance is not systematically wider. [Check](../sign_baseline_panel/se_compare.R)

### 1.4 Metrics, and how comparisons are counted

**Prediction error.**

- RPE is the excess prediction MSE divided by the noise variance, so a fit with RPE 0.10 has expected test MSE $1.10\,\sigma^2$.
  - Synthetic predictors: the population value $(\hat a^2+d^\top\Sigma d)/\sigma^2$, where $d=\hat\gamma-\gamma$ and $\hat a$ is the intercept error.
  - Real predictor rows: the same quantity averaged over the held-out rows.
- Binary outcomes in Study 2: the excess deviance, twice the mean Kullback–Leibler divergence from the true to the fitted probabilities.
- Study 4: test MSE for Gaussian outcomes and the misclassification rate for binary ones.

**Coefficient error.** $\mathrm{SSE}=\sum_j(\hat\gamma_j-\gamma_j)^2$ on the generating scale, where all predictors have unit variance (Study 1 and m6).

On real rows the standardized version is used: $\sum_j\{(\hat\gamma_j-\gamma_j)\operatorname{sd}(X_j)\}^2/\sigma^2$, without the $\sigma^2$ for binary outcomes.

**Sign fates.**

- Each true signal ends up **correct** (nonzero, right sign), **omitted** (zero) or **reversed** (nonzero, wrong sign).
- A **false positive** is a nonzero estimate on a true null.
- A **prior violation** is a nonzero estimate whose sign opposes a supplied sign.

**Lower / within / higher.** Within each design or dataset, take the replicate-paired difference in error between two fits.

- "Lower": the mean difference is below $-1$ SE of that mean, where SE = SD/$\sqrt{\text{pairs}}$.
- "Higher": the mean difference is above $+1$ SE.
- "Within": otherwise.

The tables count designs in each class. This is a description, not a test: with no true difference, about a third of designs would fall outside $\pm1$ SE by chance. For the main comparisons the counts at $\pm2$ SE are also given.

**GM ratio.** The geometric mean, over designs, of the ratio of mean errors.

**Best baseline (post hoc).** In each design, the baseline whose CV-minimum fit had the lowest mean test error. It is chosen with the test results in hand, so this reference favors the baselines.

**Best band.** A per-replicate measure based on CV, not on test data. A selected fit is in the best band when its CV loss is at most the minimum CV loss plus SE of whichever of lasso, adalasso_uni or adalasso_lasso had the lowest CV minimum in that replicate. By the usual 1-SE reasoning, CV cannot distinguish such a fit from the best baseline. uniLasso is left out of the reference because its CV loss is optimistic.

## 2. Study 1: designed sign conflicts

### 2.1 Design

The predictors are Gaussian with unit variances and a block-diagonal correlation matrix (Table 3).

The **conflict blocks** create the situation that motivates sign priors. In each, the effect with raw coefficient −2 has a positive marginal association with $y$, because its three positively correlated neighbors carry +2 each: $0.5\cdot(2+2+2)-2=+1>0$. Its univariate slope therefore points the wrong way.

The **collinear blocks** put weak effects next to a strongly correlated stronger one. Their marginal signs are right, but their estimated signs are unstable.

**Table 3. Blocks of the designed predictors**

| Block | Predictors and correlation | Raw coefficients | Role |
|---|---|---|---|
| Two conflict blocks | 4 each, equicorrelation 0.5 | $2\cdot(1,1,1,-1)$ | The negative effect has a positive marginal slope |
| Three collinear blocks | 5 each, equicorrelation 0.95 | mixS and mixD: $(1,\tfrac12,\tfrac12,\tfrac12,\tfrac12)$. mixN: $(1,\tfrac12,\tfrac12,0,0)$ | Weak effects next to a strong correlated one |
| Diffuse block (mixD only) | 15, independent | 0.4 each | More shrinkage now deletes real effects |
| All other predictors | Independent | 0 | Nulls |

**Scaling and noise.** The coefficients are rescaled so that $\operatorname{Var}(x^\top\gamma)=1$. The noise is $N(0,\sigma^2)$ with $\sigma^2=1/\mathrm{SNR}$, and the intercept is 0. At the base dimensions the designs have:

| Family | $p$ | Signals | Nulls |
|---|---|---|---|
| mixS | 50 | 23 | 27 |
| mixN | 50 | 17 | 33 |
| mixD | 60 | 38 | 22 |

**The 17 settings.**

- mixS ($n=200$, $p=50$): SNR 1, 2, 5, 10 and 20. At SNR 5 also $n=100$, $p=100$ and $p=200$.
- mixN ($n=200$, $p=50$): SNR 2, 5 and 10.
- mixD ($n=500$, $p=60$): SNR 2, 5, 10 and 20. At SNR 5 also $n=200$, and mixD_E98, whose collinear blocks have correlation 0.98 and five equal coefficients.

**Replicates.** Each setting has 200 replicates, numbered 101–300. Replicates 1–24 were used while the designs were being chosen and are not reported. Within a family, the SNR variants share the predictors, the standard-normal errors and the folds, so they are paired. [Settings](../linear_sign_rashomon/sign_rashomon_settings.R) · [Generator](../linear_sign_rashomon/sign_rashomon_lib.R)

**The prior.** suni2D is given, through the marginal-weight interface:

- the true sign for every signal;
- the training sample's marginal sign for every null.

This differs from suni2D's default only where a signal's sample marginal sign is wrong, which essentially means the two conflict effects. It says nothing about which predictors are nulls and changes no weight magnitude. It is still an oracle. Studies 2 and 3 replace it with realistic and with wrong signs.

### 2.2 Results at SNR 5

**Table 4. Population RPE and coefficient SSE at SNR 5 (means over 200 replicates)**

| Fit | RPE, mixS | RPE, mixN | RPE, mixD | SSE, mixS | SSE, mixN | SSE, mixD |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.189 | 0.187 | **0.114** | 0.151 | 0.131 | 0.086 |
| Lasso, 1-SE | 0.285 | 0.274 | 0.176 | 0.181 | 0.159 | 0.103 |
| adalasso_uni, CV min | 0.163 | 0.149 | 0.134 | 0.171 | 0.138 | 0.111 |
| adalasso_uni, 1-SE | 0.263 | 0.237 | 0.194 | 0.198 | 0.164 | 0.108 |
| adalasso_lasso, CV min | 0.166 | 0.147 | 0.127 | 0.238 | 0.179 | 0.113 |
| adalasso_lasso, 1-SE | 0.245 | 0.219 | 0.191 | 0.304 | 0.195 | 0.199 |
| uniLasso, CV min | 0.574 | 0.721 | 0.573 | 0.320 | 0.358 | 0.266 |
| uniLasso, 1-SE | 0.691 | 0.833 | 0.640 | 0.343 | 0.369 | 0.286 |
| suni2D, no prior, CV min | 0.163 | 0.150 | 0.134 | 0.168 | 0.138 | 0.109 |
| suni2D, no prior, 1-SE | 0.274 | 0.256 | 0.197 | 0.199 | 0.172 | 0.115 |
| suni2D, true signs, CV min | 0.155 | 0.147 | 0.118 | 0.155 | 0.127 | 0.089 |
| **suni2D, true signs, 1-SE** | **0.150** | **0.144** | 0.116 | **0.144** | **0.121** | **0.085** |

Bold marks the lowest value in each column. The Monte Carlo SE (MCSE) is at most 0.010 for RPE and 0.005 for SSE.

**Table 5. Signal fates at SNR 5: correct / omitted / reversed per replicate, and false positives**

| Fit | mixS (23 signals) | FP of 27 | mixN (17 signals) | FP of 33 | mixD (38 signals) | FP of 22 |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 17.31 / 5.69 / 0.00 | 13.66 | 13.73 / 3.25 / 0.01 | 16.43 | 34.47 / 3.51 / 0.02 | 14.90 |
| Lasso, 1-SE | 16.96 / 6.04 / 0.00 | 5.32 | 13.47 / 3.53 / 0.00 | 7.76 | 32.70 / 5.30 / 0.00 | 5.35 |
| adalasso_uni, CV min | 17.60 / 4.74 / 0.66 | 6.75 | 13.91 / 2.90 / 0.19 | 9.46 | 33.31 / 2.94 / 1.74 | 12.05 |
| adalasso_uni, 1-SE | 16.82 / 6.14 / 0.04 | 1.76 | 13.34 / 3.65 / 0.01 | 4.19 | 27.27 / 10.62 / 0.12 | 2.18 |
| adalasso_lasso, CV min | 13.84 / 9.15 / 0.00 | 3.63 | 11.54 / 5.46 / 0.00 | 3.56 | 31.57 / 6.40 / 0.04 | 9.13 |
| uniLasso, CV min | 14.80 / 8.20 / 0.00 | 3.77 | 11.16 / 5.83 / 0.00 | 6.20 | 28.23 / 9.74 / 0.03 | 7.78 |
| suni2D, no prior, 1-SE | 17.11 / 5.83 / 0.06 | 5.45 | 13.60 / 3.38 / 0.03 | 8.01 | 31.35 / 6.58 / 0.07 | 8.49 |
| suni2D, true signs, CV min | 17.54 / 5.22 / 0.23 | 7.17 | 13.83 / 3.12 / 0.04 | 9.26 | 34.02 / 3.84 / 0.14 | 11.04 |
| **suni2D, true signs, 1-SE** | 17.50 / 5.50 / 0.00 | 6.85 | 13.82 / 3.17 / 0.00 | 8.76 | 34.01 / 3.99 / 0.00 | 10.87 |

**uniLasso cannot fit the conflict effects.** It forces every coefficient to follow its marginal sign, so it kept only 0.07, 0.08 and 0.01 of the two negative conflict effects. Every other CV-minimum fit kept 1.98–2.00. As a result its RPE is 3–5 times the CV-minimum RPE of the other methods.

**Without a prior, suni2D's CV minimum equals adalasso_uni's.** Its $\tau=0$ column is the same model.

**With the true signs, the 1-SE fit is better than suni2D's own CV minimum.** It spends the allowance on enforcing signs that are correct. In mixS that removes the remaining reversals (0.23 → 0) and lowers the RPE (0.155 → 0.150), at a small cost in omitted signals (5.22 → 5.50).

**The baselines pay for their 1-SE rule.** The 1-SE fits of the lasso and the two adaptive lassos have 45–61% higher RPE than their CV minima; uniLasso's have 12–20% higher.

**Against the lasso's CV minimum**, the true-sign 1-SE fit:

- kept about as many correctly signed signals (17.50 vs 17.31, 13.82 vs 13.73, 34.01 vs 34.47);
- had about half the false positives in mixS and mixN, and three-quarters in mixD;
- had zero reversals, where adalasso_uni's CV minimum reversed 0.66, 0.19 and 1.74 signals per replicate.

**Best band.** The true-sign 1-SE fit's CV loss was in the best band in 195, 194 and 200 of the 200 replicates. For comparison:

- the lasso's 1-SE fit: 18, 15 and 164;
- adalasso_uni's 1-SE fit: 119, 98 and 44.

[All Study 1 tables](../sign_baseline_panel/results/report_tables.md#study-1-designed-sign-conflicts)

### 2.3 All 17 settings

![Ratios of the true-sign suni2D 1-SE fit's mean RPE and SSE to those of lasso, adalasso_uni and adalasso_lasso at their CV minima, in each of the 17 designed settings](designed_ratios.png)

*Figure 1.* Each point is the mean error of suni2D with the true signs, at its 1-SE choice, divided by the mean error of a baseline at its CV minimum, over 200 replicates. Bars span ±1 paired MCSE of the difference, divided by the baseline's mean, so a bar that crosses 1 marks a "within" result. The x axes are logarithmic. [Figure code](plot_designed_ratios.R)

**Table 6. suni2D with the true signs at its 1-SE choice, against every baseline fit, over the 17 settings**

| Reference | RPE: lower / within / higher (±1 SE) | Same at ±2 SE | GM RPE ratio | SSE: lower / within / higher (±1 SE) |
|---|---:|---:|---:|---:|
| Lasso, CV min | 12 / 2 / 3 | 11 / 3 / 3 | 0.87 | 11 / 6 / 0 |
| adalasso_uni, CV min | 14 / 2 / 1 | 13 / 4 / 0 | 0.94 | 17 / 0 / 0 |
| adalasso_lasso, CV min | 13 / 2 / 2 | 12 / 3 / 2 | 0.94 | 17 / 0 / 0 |
| uniLasso, CV min | 17 / 0 / 0 | 17 / 0 / 0 | 0.25 | 17 / 0 / 0 |
| Lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.59 | 17 / 0 / 0 |
| adalasso_uni, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.63 | 17 / 0 / 0 |
| adalasso_lasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.65 | 17 / 0 / 0 |
| uniLasso, 1-SE | 17 / 0 / 0 | 17 / 0 / 0 | 0.22 | 17 / 0 / 0 |

The fit reversed no true signal in any of the 3,400 replicate fits. It is not uniformly best ([Table A1](#a-study-1-details) gives every setting):

- **Many nulls** (mixS at $p=100$ and $p=200$, with 77 and 177 nulls). adalasso_lasso's CV minimum had lower RPE: 0.193 vs 0.222, and 0.263 vs 0.309.
  - Its lasso first stage screens out most nulls: 4.3 and 5.5 false positives, against suni2D's 12.9 and 18.3.
  - The true-sign prior says nothing about nulls.
  - suni2D's coefficient SSE was still 36–38% lower.
- **Dense signal** (mixD at SNR 2 and 5, and mixD_E98). The lasso's CV minimum had 2–3% lower RPE, a difference of 0.0023–0.0030 (2.3–3.3 paired SEs). The coefficient SSEs were equal (ratios 0.99–1.00).
- **Ties with the best baseline**: mixS at SNR 1, mixN at SNR 2, mixD at SNR 20, and mixD with $n=200$.

**Grid sensitivity.** On the same data, two alternative grids gave the following true-sign 1-SE RPEs (Table A2):

| Setting | Alternative grid | RPE, alternative grid | RPE, default grid |
|---|---|---:|---:|
| mixS, SNR 5 | Rectangular $\tau$ grid | 0.150 | 0.150 |
| mixD, SNR 10 | $\zeta$ grid extended to $10^{-6}\zeta_{\max}$ | 0.116 | 0.118 |
| mixD, SNR 20 | $\zeta$ grid extended to $10^{-6}\zeta_{\max}$ | 0.117 | 0.125 |

The lasso's CV minimum has RPE 0.123 at mixD SNR 20. So the tie there is partly due to the default $\zeta$ grid ending early.

## 3. Study 2: real predictors, simulated outcomes

### 3.1 Data, priors and truths

**Datasets.** 22 public datasets from economics, finance and medicine ([Appendix D](#d-the-22-datasets)): 17 with a continuous outcome and 5 binary. Sizes range from $n=90$ to 9,915 and from $p=5$ to 61.

**Theory signs.** Each predictor received a direction $s_j\in\{-1,0,+1\}$ with a written rationale. The rationales come from textbook arguments, domain knowledge or the original study; uncertain effects and controls received 0.

- 190 of the 276 predictors are signed: 128 positive and 62 negative.
- Example, cigarette demand: the home-state price and the year are −1, the neighboring-state price is +1, and income and the two population variables are 0.
- The labels were recorded once and used unchanged in Studies 2 and 4.
- One label was revised after looking at the data. The Computers brand indicator `premium` went from +1 to 0, after both its marginal and its adjusted slope were negative.

[All rationales](../../sign_prior_data/sign_priors.csv) · [Sources](../../sign_prior_data/datasets.csv) · [Preparation](../../sign_prior_data/README.md)

**Why real predictors with simulated outcomes.** We keep the observed predictor rows because they carry what makes sign recovery hard in practice: correlated predictors, skewed distributions, binary indicators, and identities such as experience and its square. We then choose the law of $y\mid X$ ourselves, so $\gamma$ is known. That lets us classify each fitted signal as kept with the right sign, set to zero, or given the opposite sign, which is impossible with the observed outcomes. The original outcomes are used only to calibrate plausible coefficient sizes and noise levels. The conclusions therefore apply to the generating scenarios in Table 7, conditional on the observed rows. This design has two precedents:

- Wang et al. (2020) compared penalized regression methods, including the lasso and adaptive lasso, on real predictor matrices with simulated responses, for both prediction and variable selection. This is the closest precedent.
- Franklin et al. (2014) resampled observed covariates and generated new outcomes from an outcome model fitted to the data, with an effect fixed by the investigators. They call this plasmode simulation.

References: F. Wang, S. Mukherjee, S. Richardson and S. M. Hill (2020), [High-dimensional regression in practice: an empirical study of finite-sample prediction, variable selection and ranking](https://pmc.ncbi.nlm.nih.gov/articles/PMC7026376/), *Statistics and Computing* 30, 697–719. J. M. Franklin, S. Schneeweiss, J. M. Polinski and J. A. Rassen (2014), [Plasmode simulation for the evaluation of pharmacoepidemiologic methods in complex healthcare databases](https://pmc.ncbi.nlm.nih.gov/articles/PMC3935334/), *Computational Statistics & Data Analysis* 72, 219–226.

**Simulated truths.** The observed $X$ is kept. The original $y$ is used once per dataset to calibrate three coefficient vectors on the original predictor scales; these are then held fixed.

**Table 7. The three generating truths**

| Truth | Construction of $\gamma$ | Agreement with the theory signs |
|---|---|---|
| Fitted | Full-data OLS. Ridge at the CV minimum when $n<3p$ (GrowthData). Logistic regression for binary outcomes; ridge logistic where that fit does not converge or separates (CreditCard). | Conditional slopes can disagree with theory. Nine datasets have at least one signed signal pointing the other way (Table 12). |
| Sparse | Support of a ten-fold CV lasso at `lambda.1se`, refitted by OLS or logistic regression; zeros elsewhere | A label can sit on a true signal, on a null, or on a signal pointing the other way |
| Theory-aligned | The fitted vector with every signed coefficient given its theory sign, $\tilde\gamma_j=s_j\lvert\gamma^{\mathrm{fit}}_j\rvert$, rescaled to keep $\operatorname{sd}(X\gamma)$ | All labels agree by construction. On the 13 datasets without conflicts this truth equals the fitted one, with independent draws. |

**Noise.**

- Gaussian: $y^*=a+X\gamma+\sigma\epsilon$, with $a=\bar y-\bar x^\top\gamma$. At the **realistic** level, $\sigma$ is the residual SD of the calibrating fit; for the ridge fit it is the root CV MSE. The **strong** level halves $\sigma$.
- Binary: $y^*\sim\text{Bernoulli}\{\operatorname{logit}^{-1}(a+X\gamma)\}$, with $a$ chosen so that the mean probability equals the observed prevalence. The **strong** level doubles the slopes and re-solves $a$.

**Replicates.** 22 datasets × 3 truths × 2 noise levels give 132 designs, with 100 replicates each. In each replicate all methods share:

- a random training half of the rows;
- a newly drawn training response;
- ten CV folds, stratified for binary outcomes.

Errors are computed on the other half, against the true means. The main text uses the 66 realistic-noise designs; Appendix C has the strong-noise results.

**Failed fits.** adalasso_uni failed in 4–58 of the 100 replicates of each of the six HMDA designs, and adalasso_lasso in 2 replicates of one. Those replicates are dropped from every comparison that involves the failed method.

[Truth construction](../../sign_prior_data/simulation/make_sim_designs.R) · [Design inventory](../../sign_prior_data/simulation/results/sim_designs.csv) · [Replicate code](../../sign_prior_data/simulation/sim_lib.R)

### 3.2 Results at realistic noise

**Table 8. suni2D with theory signs and max weights, against each baseline** (designs lower / within / higher, GM error ratio in brackets)

| Outcome | Reference | CV min vs CV min | 1-SE vs 1-SE | suni2D 1-SE vs baseline CV min | Same, at ±2 SE |
|---|---|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso | 24 / 10 / 17 (0.99) | 46 / 0 / 5 (0.37) | 30 / 6 / 15 (1.05) | 23 / 18 / 10 |
| | adalasso_uni | 33 / 9 / 9 (0.97) | 47 / 0 / 4 (0.37) | 36 / 5 / 10 (1.03) | 28 / 19 / 4 |
| | adalasso_lasso | 36 / 5 / 10 (0.93) | 46 / 0 / 5 (0.37) | 34 / 6 / 11 (0.99) | 30 / 16 / 5 |
| | uniLasso | 31 / 13 / 7 (0.70) | 46 / 1 / 4 (0.33) | 40 / 8 / 3 (0.74) | 29 / 20 / 2 |
| | Best baseline (post hoc) | 14 / 12 / 25 (1.03) | | 24 / 8 / 19 (1.09) | 15 / 23 / 13 |
| Binary (15 designs) | Lasso | 11 / 2 / 2 (0.96) | 15 / 0 / 0 (0.34) | 10 / 3 / 2 (0.94) | 10 / 4 / 1 |
| | adalasso_uni | 14 / 1 / 0 (0.89) | 15 / 0 / 0 (0.33) | 15 / 0 / 0 (0.87) | 12 / 3 / 0 |
| | adalasso_lasso | 15 / 0 / 0 (0.86) | 15 / 0 / 0 (0.33) | 15 / 0 / 0 (0.84) | 15 / 0 / 0 |
| | uniLasso | 13 / 1 / 1 (0.79) | 15 / 0 / 0 (0.31) | 14 / 1 / 0 (0.77) | 13 / 2 / 0 |
| | Best baseline (post hoc) | 9 / 3 / 3 (0.98) | | 9 / 4 / 2 (0.96) | 8 / 6 / 1 |

**Against each baseline's own 1-SE fit**, the theory-sign 1-SE fit had lower error in 46–47 of the 51 Gaussian designs and in all 15 binary designs. The usual price of a 1-SE rule is largely avoided, because suni2D spends the allowance on enforcing the theory signs.

**Against the baselines' CV minima** the picture is favorable but mixed for Gaussian outcomes (against the lasso: 30 lower, 6 within, 15 higher), and clearly favorable for binary ones (lower than both adaptive lassos in all 15). At the stricter ±2 SE threshold (last column), the Gaussian comparison with the lasso becomes 23 lower and 10 higher.

**Which fit had the lowest mean error?** There are 16 practical fits: the 8 baseline fits and the 8 suni2D fits that do not use the true signs.

- Gaussian designs: a theory-sign suni2D fit was lowest in 34 of 51. The max-weight 1-SE fit alone was lowest in 19. A baseline was lowest in 16, the lasso's CV minimum in 8 of them.
- Binary designs: a theory-sign suni2D fit was lowest in 12 of 15, and the lasso's CV minimum in the other 3.

**Best band.** The theory-sign 1-SE fit's CV loss was in the best band in 98.0% of Gaussian replicates and in 99.9% of binary ones. The baselines' 1-SE fits were in it in 71–82% (Gaussian) and 41–78% (binary).

**Table 9. Signs and coefficient error, averaged over designs (per replicate)**

| Fit | Correct | Omitted | Reversed | False pos. | Prior violations | Std. SSE / lasso CV min (GM) |
|---|---:|---:|---:|---:|---:|---:|
| *Gaussian, 51 designs, 11.5 signals on average* | | | | | | |
| Lasso, CV min | 6.45 | 4.56 | 0.47 | 0.45 | 0.408 | 1.00 |
| Lasso, 1-SE | 4.07 | 7.33 | 0.07 | 0.06 | 0.028 | 2.38 |
| adalasso_uni, CV min | 6.21 | 4.80 | 0.46 | 0.34 | 0.422 | 1.04 |
| adalasso_uni, 1-SE | 3.68 | 7.71 | 0.08 | 0.05 | 0.028 | 2.47 |
| adalasso_lasso, CV min | 5.51 | 5.76 | 0.21 | 0.19 | 0.196 | 1.08 |
| adalasso_lasso, 1-SE | 3.33 | 8.12 | 0.01 | 0.01 | 0.008 | 2.45 |
| uniLasso, CV min | 5.50 | 5.73 | 0.24 | 0.25 | 0.165 | 1.56 |
| uniLasso, 1-SE | 3.38 | 8.04 | 0.05 | 0.04 | 0.017 | 2.76 |
| suni2D, no prior, 1-SE | 5.70 | 5.47 | 0.30 | 0.24 | 0.169 | 1.49 |
| suni2D, theory signs, marginal weights, 1-SE | 5.95 | 5.24 | 0.28 | 0.26 | 0.013 | 1.06 |
| suni2D, theory signs, max weights, CV min | 6.36 | 4.74 | 0.37 | 0.36 | 0.292 | 1.01 |
| **suni2D, theory signs, max weights, 1-SE** | 6.05 | 5.16 | 0.26 | 0.29 | 0.023 | 1.03 |
| *Binary, 15 designs, 8.3 signals on average* | | | | | | |
| Lasso, CV min | 7.09 | 0.88 | 0.36 | 0.76 | 0.305 | 1.00 |
| Lasso, 1-SE | 5.19 | 3.08 | 0.06 | 0.17 | 0.086 | 2.77 |
| adalasso_uni, CV min | 6.86 | 1.13 | 0.35 | 0.67 | 0.302 | 1.15 |
| adalasso_uni, 1-SE | 4.38 | 3.90 | 0.05 | 0.16 | 0.087 | 2.64 |
| adalasso_lasso, CV min | 6.13 | 2.07 | 0.14 | 0.34 | 0.149 | 1.20 |
| adalasso_lasso, 1-SE | 3.85 | 4.48 | 0.00 | 0.05 | 0.033 | 2.53 |
| uniLasso, CV min | 5.96 | 2.19 | 0.18 | 0.42 | 0.171 | 1.45 |
| uniLasso, 1-SE | 4.17 | 4.15 | 0.02 | 0.11 | 0.067 | 2.79 |
| suni2D, no prior, 1-SE | 6.20 | 1.88 | 0.25 | 0.49 | 0.206 | 1.51 |
| suni2D, theory signs, marginal weights, 1-SE | 6.76 | 1.38 | 0.19 | 0.42 | 0.000 | 1.08 |
| suni2D, theory signs, max weights, CV min | 6.73 | 1.45 | 0.16 | 0.40 | 0.101 | 0.99 |
| **suni2D, theory signs, max weights, 1-SE** | 6.68 | 1.53 | 0.12 | 0.33 | 0.000 | 0.91 |

**Gaussian designs.** Compared with the lasso's CV minimum, the theory-sign 1-SE fit:

- kept 94% as many correctly signed signals (6.05 vs 6.45 per replicate);
- reversed about half as many (0.26 vs 0.47);
- contradicted a supplied sign 0.02 times instead of 0.41;
- had 3% higher standardized coefficient error.

The baselines' 1-SE fits reach few reversals only by omitting 2–3 more signals per replicate than this fit. That more than doubles their coefficient error, to 2.38–2.76 times the lasso's CV minimum (GM).

**Binary designs.** The theory-sign 1-SE fit had fewer reversals than the lasso's CV minimum (0.12 vs 0.36) and 9% lower coefficient error. It omitted 1.53 signals per replicate: more than the lasso's CV minimum (0.88), but far fewer than the baselines' 1-SE fits (3.08–4.48).

**Table 10. Every suni2D variant at its 1-SE choice** (designs lower / within / higher, GM error ratio)

| Fit | Gaussian, vs lasso CV min | Gaussian, vs best baseline | Binary, vs lasso CV min | Binary, vs best baseline |
|---|---:|---:|---:|---:|
| No prior | 13 / 8 / 30 (1.37) | 5 / 12 / 34 (1.42) | 1 / 4 / 10 (1.22) | 1 / 3 / 11 (1.24) |
| Theory signs, marginal weights | 23 / 6 / 22 (1.08) | 15 / 12 / 24 (1.13) | 5 / 5 / 5 (1.10) | 2 / 7 / 6 (1.12) |
| **Theory signs, max weights** | 30 / 6 / 15 (1.05) | 24 / 8 / 19 (1.09) | 10 / 3 / 2 (0.94) | 9 / 4 / 2 (0.96) |
| Theory signs, max weights, sign penalty on signed predictors only | 27 / 9 / 15 (0.97) | 18 / 13 / 20 (1.01) | 11 / 3 / 1 (0.93) | 10 / 4 / 1 (0.95) |
| True signs, marginal weights (oracle) | 25 / 15 / 11 (0.97) | 17 / 17 / 17 (1.00) | 5 / 6 / 4 (0.98) | 4 / 6 / 5 (1.00) |
| True signs, max weights (oracle) | 42 / 6 / 3 (0.91) | 35 / 10 / 6 (0.94) | 15 / 0 / 0 (0.90) | 15 / 0 / 0 (0.92) |

**The interface matters.**

- **Max weights** are the package default. They tell suni2D both a sign and that the signed predictor is expected to matter.
- **Marginal weights** keep the univariate magnitudes. With them, the theory-sign 1-SE fit only ties the lasso's CV minimum on balance (23 / 6 / 22).
- **Without any prior**, the 1-SE fit enforces the marginal signs, which are wrong for conflict effects. It is clearly worse than the baselines' CV minima.
- **The oracle rows** show the ceiling. In the sparse truths, true labels also mark the support.

**An example: BostonHousing2, sparse truth, realistic noise.**

- 506 rows and 12 predictors. Each replicate trains on 253 rows.
- Eight nonzero refitted slopes. Distance to employment centers (`dis`) has a negative slope but a positive marginal correlation with the response.
- $\sigma=0.194$.
- The theory prior labels all eight signals correctly and also labels two nulls.

**Table 11. BostonHousing2, sparse truth, realistic noise (100 replicates)**

| Fit | RPE (MCSE) | Std. SSE | Correct / omitted / reversed (of 8) | False pos. (of 4) | Prior violations | In best band (of 100) |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0553 (0.0026) | 0.155 | 7.43 / 0.47 / 0.10 | 2.48 | 0.95 | 100 |
| Lasso, 1-SE | 0.1404 (0.0062) | 0.384 | 6.64 / 1.36 / 0.00 | 0.60 | 0.46 | 69 |
| adalasso_uni, CV min | 0.0597 (0.0030) | 0.167 | 7.33 / 0.53 / 0.14 | 2.66 | 0.99 | 100 |
| adalasso_uni, 1-SE | 0.1459 (0.0065) | 0.404 | 6.11 / 1.89 / 0.00 | 0.51 | 0.34 | 38 |
| adalasso_lasso, CV min | 0.0591 (0.0032) | 0.159 | 7.13 / 0.80 / 0.07 | 1.55 | 0.59 | 100 |
| adalasso_lasso, 1-SE | 0.1385 (0.0074) | 0.343 | 5.96 / 2.04 / 0.00 | 0.17 | 0.07 | 76 |
| uniLasso, CV min | 0.1341 (0.0025) | 0.448 | 6.04 / 1.96 / 0.00 | 0.57 | 0.48 | 50 |
| suni2D, no prior, 1-SE | 0.1201 (0.0030) | 0.396 | 6.52 / 1.48 / 0.00 | 0.66 | 0.48 | 59 |
| suni2D, theory signs, marginal weights, 1-SE | 0.0502 (0.0027) | 0.118 | 7.54 / 0.46 / 0.00 | 1.30 | 0.00 | 100 |
| suni2D, theory signs, max weights, CV min | 0.0501 (0.0024) | 0.131 | 7.59 / 0.38 / 0.03 | 1.39 | 0.24 | 100 |
| **suni2D, theory signs, max weights, 1-SE** | **0.0468 (0.0023)** | **0.109** | 7.67 / 0.33 / 0.00 | 1.06 | 0.00 | 100 |

Both theory-sign 1-SE fits:

- had lower RPE and coefficient error than every baseline's CV minimum;
- had no reversal and no prior violation;
- were in the best band in all 100 replicates.

The 1-SE fits of the lasso and the two adaptive lassos had 2.5–2.6 times the lasso's CV-minimum RPE.

**When the theory signs are wrong.** Table 12 follows only the signals whose theory label is wrong under the fitted truth.

**Table 12. Mislabeled signals under the fitted truth, realistic noise** (per replicate: true sign / omitted / follows the wrong label)

| Dataset | Mislabeled signals | Lasso, CV min | Theory max weights, 1-SE | Error ratio, theory 1-SE / lasso CV min | Error ratio, theory CV min / lasso CV min |
|---|---:|---:|---:|---:|---:|
| HMDA (binary) | 1 | 0.14 / 0.56 / 0.30 | 0.00 / 0.63 / 0.37 | 0.98 | 1.00 |
| Pima (binary) | 1 | 0.30 / 0.47 / 0.23 | 0.00 / 0.77 / 0.23 | 0.92 | 0.97 |
| Auto | 1 | 0.67 / 0.32 / 0.01 | 0.00 / 0.99 / 0.01 | 1.22 | 1.02 |
| GrowthData | 7 | 0.47 / 6.36 / 0.17 | 0.04 / 6.64 / 0.32 | 1.14 | 1.29 |
| equity_premium_macro | 3 | 1.01 / 1.76 / 0.23 | 0.00 / 2.88 / 0.12 | 0.91 | 0.97 |
| equity_premium_macro_tech | 12 | 3.23 / 7.38 / 1.39 | 0.00 / 10.53 / 1.47 | 1.03 | 0.99 |
| pension401k | 1 | 0.90 / 0.09 / 0.01 | 0.49 / 0.47 / 0.04 | 8.98 | 1.03 |
| prostate | 2 | 0.64 / 1.11 / 0.25 | 0.01 / 1.70 / 0.29 | 0.87 | 0.97 |
| winequality_red | 1 | 0.45 / 0.42 / 0.13 | 0.00 / 0.79 / 0.21 | 1.13 | 1.10 |

**What happens to the mislabeled signals.** The nine datasets have 29 mislabeled signals in all. Per replicate, the theory-sign 1-SE fit:

- set 25.4 of them to zero;
- kept 0.5 with the true sign;
- followed the wrong label for 3.1.

The lasso's CV minimum, which uses no prior, gave the same wrong sign to 2.7 of them. So the prior added few sign errors beyond those the data already produce. Its cost is in correct signs: the 1-SE fit gave the true sign to 0.5 of these signals per replicate, the lasso's CV minimum to 7.8.

**The largest losses.**

| Dataset | RPE, lasso CV min | RPE, theory 1-SE | Ratio | Change in total test MSE |
|---|---:|---:|---:|---:|
| pension401k | 0.0024 | 0.0216 | 8.98 | +1.9% |
| Auto | 0.0540 | 0.0656 | 1.22 | +1.1% |
| GrowthData | 0.407 | 0.466 | 1.14 | +4.2% |

pension401k's ratio looks large only because the lasso's RPE is tiny. The total test MSE is $\sigma^2(1+\mathrm{RPE})$.

**The theory-sign CV minimum limits the damage.** Its ratio to the lasso's CV minimum was 0.97–1.10 in eight of these nine datasets. The exception is GrowthData (1.29), which trains on 45 rows with 61 predictors; there the 1-SE fit did better (1.14).

[All Study 2 tables](../sign_baseline_panel/results/report_tables.md#study-2-actual-predictor-rows-of-22-datasets)

## 4. Study 3: deliberately wrong signs

### 4.1 Design

**Table 13. Designs of the wrong-sign study** (200 replicates each)

| Design | Training data | True coefficients | Noise |
|---|---|---|---|
| m6 | $n=200$, $p=500$ Gaussian. Three blocks of 4 predictors with equicorrelation 0.5; 488 independent nulls. | $(1,1,1,-1)$ in each block: 12 signals. The three negative ones have positive marginal slopes. | $\sigma=2$ (SNR 3) |
| Boston | A random half (253 rows) of BostonHousing2, 12 predictors | The sparse truth of Table 11: 8 signals, one (`dis`) with a wrong marginal sign | $\sigma=0.194$ (SNR 3.4) |
| CPS | A random half (267 rows) of CPS1985, 15 predictors | Lasso-selected, OLS-refitted: 9 signals, all with the correct marginal sign | $\sigma=0.430$ (SNR 0.52) |

A fourth design, m1 at SNR 1 ($n=100$, $p=200$), is in [Appendix B](#b-study-3-details).

**Priors.** Every prior starts from the true signs of the signals; nulls get no sign unless stated. The scenarios:

- All signal signs correct.
- 25%, 50% or 100% of the signal signs flipped. The flipped signals are drawn anew in each replicate. 25% means 3 of 12 signals in m6, 2 of 8 in Boston and 2 of 9 in CPS; 50% means 6, 4 and 4.
- Random ±1 signs on every null, with the signals unsigned.
- Correct signal signs plus random signs on every null.

Each prior is supplied through both interfaces of Table 1:

- With **marginal weights**, a sign changes only the direction of $\beta_j$.
- With **max weights**, a signed predictor also gets the largest weight. Signing the 12 signals of m6 therefore also tells suni2D which 12 of the 500 predictors matter.

[Settings](../sign_prior_robustness/robust_settings.R) · [Data and priors](../sign_prior_robustness/robust_lib.R)

### 4.2 Results

![Mean RPE at the CV minimum and at the 1-SE choice for the four baselines, suni2D without a prior, and suni2D given marginal-weight sign priors with 0, 25, 50 or 100 percent of the signal signs flipped, in m6, Boston and CPS](wrong_signs.png)

*Figure 2.* Means over 200 replicates; bars span ±1 MCSE. The right-hand part of each panel uses the marginal-weight interface, which changes no weight magnitude. [Figure code](plot_wrong_signs.R)

**Table 14. RPE at the CV minimum / at the 1-SE choice**

| Fit | m6 | Boston | CPS |
|---|---:|---:|---:|
| Lasso | 0.641 / 0.766 | 0.054 / 0.133 | 0.054 / 0.134 |
| adalasso_uni | 0.466 / 0.607 | 0.057 / 0.138 | 0.057 / 0.138 |
| adalasso_lasso | 0.475 / 0.622 | 0.054 / 0.125 | 0.062 / 0.134 |
| uniLasso | 0.907 / 0.714 | 0.131 / 0.215 | 0.055 / 0.145 |
| suni2D, no prior | 0.465 / 0.599 | 0.056 / 0.119 | 0.057 / 0.056 |
| *Marginal weights* | | | |
| All signal signs correct | 0.466 / 0.467 | 0.050 / 0.047 | 0.057 / 0.056 |
| 25% flipped | 0.466 / 0.620 | 0.057 / 0.128 | 0.059 / 0.110 |
| 50% flipped | 0.465 / 0.619 | 0.058 / 0.142 | 0.059 / 0.133 |
| All flipped | 0.465 / 0.620 | 0.058 / 0.143 | 0.058 / 0.145 |
| Random signs on all nulls | 0.474 / 0.579 | 0.058 / 0.114 | 0.054 / 0.051 |
| Correct signal signs + random signs on all nulls | 0.364 / 0.348 | 0.052 / 0.049 | 0.052 / 0.049 |
| *Max weights* | | | |
| All signal signs correct | 0.179 / 0.179 | 0.048 / 0.045 | 0.047 / 0.046 |
| 25% flipped | 0.179 / 0.281 | 0.051 / 0.125 | 0.049 / 0.100 |
| 50% flipped | 0.179 / 0.279 | 0.051 / 0.132 | 0.048 / 0.124 |
| All flipped | 0.179 / 0.276 | 0.051 / 0.135 | 0.047 / 0.131 |
| Random signs on all nulls | 0.900 / 0.876 | 0.061 / 0.115 | 0.055 / 0.052 |
| Correct signal signs + random signs on all nulls | 0.511 / 0.491 | 0.050 / 0.047 | 0.050 / 0.047 |

MCSE is at most 0.022 in m6 and 0.005 in Boston and CPS. Coefficient errors and full sign fates are in [Appendix B](#b-study-3-details).

**At the CV minimum, wrong signs cost almost nothing.**

- With **marginal weights**, the signs change no weight magnitude. The grid's $\tau=0$ column is therefore the univariate adaptive lasso whatever the signs, and CV can fall back on a small $\tau$ when the signs are wrong. Relative to suni2D without a prior, flipping a quarter, half or all of the signal signs changed the CV-minimum RPE by −0.0002 to +0.0022 (paired SE ≤ 0.0012; [Appendix B](#b-study-3-details)).
- With **max weights**, the CV-minimum RPE stayed at or below the no-prior value in all three designs, even with every signal sign flipped, because the labels still single out the signals.

**At the 1-SE choice, a mislabeled signal is kept or dropped, almost never flipped.** The 1-SE rule enforces the supplied signs as far as the allowance permits, and a wrongly labeled signal can satisfy its label only by being set to zero. Table 15 follows the deliberately mislabeled signals.

- Where enforcing the labels fits within the allowance, the fit drops the mislabeled signals (CPS, a quarter flipped: 1.59 of 2 omitted).
- Where it does not, the fit keeps their correct signs (m6, all flipped: 10.24 of 12).
- Per replicate, at most 0.04 mislabeled signals took the wrong sign with a quarter of the signs flipped, 0.05 with half and 0.12 with all (Boston, of 8).

**Table 15. The deliberately mislabeled signals** (per replicate: correct sign / omitted / follows the wrong label)

| Design | Prior | Mislabeled | CV min | 1-SE |
|---|---|---:|---:|---:|
| m6 | Marginal weights, 25% flipped | 3 | 2.83 / 0.17 / 0.00 | 2.09 / 0.91 / 0.00 |
| m6 | Max weights, 25% flipped | 3 | 3.00 / 0.00 / 0.00 | 2.91 / 0.09 / 0.00 |
| m6 | Marginal weights, 50% flipped | 6 | 5.68 / 0.32 / 0.00 | 4.93 / 1.07 / 0.00 |
| m6 | Max weights, 50% flipped | 6 | 6.00 / 0.00 / 0.00 | 5.92 / 0.08 / 0.00 |
| m6 | Marginal weights, all flipped | 12 | 11.29 / 0.71 / 0.00 | 10.24 / 1.76 / 0.00 |
| m6 | Max weights, all flipped | 12 | 12.00 / 0.00 / 0.00 | 11.95 / 0.05 / 0.00 |
| Boston | Marginal weights, 25% flipped | 2 | 1.71 / 0.25 / 0.04 | 0.94 / 1.02 / 0.04 |
| Boston | Max weights, 25% flipped | 2 | 1.78 / 0.18 / 0.04 | 1.08 / 0.89 / 0.03 |
| Boston | Marginal weights, 50% flipped | 4 | 3.65 / 0.26 / 0.09 | 2.54 / 1.41 / 0.05 |
| Boston | Max weights, 50% flipped | 4 | 3.69 / 0.26 / 0.05 | 2.98 / 1.00 / 0.02 |
| Boston | Marginal weights, all flipped | 8 | 7.42 / 0.43 / 0.15 | 5.72 / 2.16 / 0.12 |
| Boston | Max weights, all flipped | 8 | 7.48 / 0.44 / 0.08 | 6.27 / 1.70 / 0.04 |
| CPS | Marginal weights, 25% flipped | 2 | 1.66 / 0.32 / 0.01 | 0.39 / 1.59 / 0.01 |
| CPS | Max weights, 25% flipped | 2 | 1.75 / 0.23 / 0.02 | 0.41 / 1.58 / 0.01 |
| CPS | Marginal weights, 50% flipped | 4 | 3.66 / 0.33 / 0.00 | 1.61 / 2.37 / 0.01 |
| CPS | Max weights, 50% flipped | 4 | 3.79 / 0.20 / 0.01 | 1.94 / 2.06 / 0.01 |
| CPS | Marginal weights, all flipped | 9 | 8.56 / 0.39 / 0.05 | 6.62 / 2.38 / 0.00 |
| CPS | Max weights, all flipped | 9 | 8.74 / 0.19 / 0.07 | 7.53 / 1.45 / 0.02 |

**At the 1-SE choice, the cost of wrong signs is about the usual cost of a 1-SE rule.** With a quarter of the signs flipped, the marginal-weight 1-SE fit compares with the 1-SE fits of the lasso and the two adaptive lassos as follows:

| Design | Marginal weights, 25% flipped, 1-SE RPE | Range of the three baselines' 1-SE RPE |
|---|---:|---:|
| m6 | 0.620 | 0.607–0.766 |
| Boston | 0.128 | 0.125–0.138 |
| CPS | 0.110 | 0.134–0.138 |

Paired against the lasso's 1-SE fit, it was lower in all three designs. Paired against adalasso_uni's 1-SE fit, it was lower in Boston and CPS and higher in m6 (+0.013, 1.6 SE).

It is, however, worse than suni2D's own 1-SE fit without a prior (0.599, 0.119 and 0.056). At the 1-SE choice a wrong prior is worse than none, so the safe use of an uncertain prior is the CV minimum.

**The harmful prior labels irrelevant predictors as important.**

- With **max weights**, random signs on every null give all 488 nulls of m6 the largest weight. The RPE rose to 0.900 at the CV minimum and 0.876 at 1-SE, with 31.7 false positives. That is worse than every baseline fit except uniLasso's CV minimum.
- Adding correct signal signs does not undo this: 0.511 / 0.491, against 0.179 / 0.179 with the signals alone.
- With **marginal weights**, the same random null labels did little harm in m6. They gave 0.474 / 0.579, against 0.465 / 0.599 without a prior: 0.009 higher at the CV minimum (paired SE 0.003) and 0.021 lower at 1-SE (paired SE 0.005). With the correct signal labels added they gave 0.364 / 0.348.
- The reason is that a label opposing a null's own marginal sign penalizes the direction its data favor, so random null labels act as a partial screen. At the 1-SE choice they lowered the false positives from 16.7 to 13.8 (no signal labels) and from 24.8 to 22.6 (with correct signal labels).
- Boston and CPS have only 4 and 6 nulls, so the damage there was small.

**Practical reading.**

- Sign only the predictors you believe matter; with max weights, a label is also a claim of importance.
- If the labels may be wrong, the CV minimum protects prediction.
- The 1-SE fit then drops doubtful predictors rather than reversing them.

[All Study 3 tables](../sign_baseline_panel/results/report_tables.md#study-3-wrong-signs)

## 5. Study 4: observed outcomes

### 5.1 Design

**Data and splits.** The 22 datasets keep their original responses. Each dataset is split 100 times into random training and test halves, stratified for binary outcomes. Within a split, all methods share ten CV folds.

**Error measures.** Test MSE for Gaussian outcomes, and the misclassification rate for binary ones. The test deviance is also reported for the binary datasets below.

**The prior** is the theory prior of Study 2.

**Sign summaries.** The true coefficients are unknown, so two summaries are reported:

- a **prior violation** is a nonzero coefficient whose sign opposes its supplied sign;
- **signed predictors kept** is the share of signed predictors with a nonzero coefficient. Reporting it means a fit cannot avoid violations just by dropping the signed predictors.

[Splits](../../sign_prior_data/prepare_sign_data.R) · [Fitting and scoring](../../sign_prior_data/sign_data_lib.R)

### 5.2 Results

**Table 16. All 22 datasets, 100 splits each**

| Fit | Datasets with no violation on any split | Violations per split | Signed predictors kept | Error / lasso CV min, Gaussian (GM) | Error / lasso CV min, binary (GM) | vs lasso CV min: lower / within / higher |
|---|---:|---:|---:|---:|---:|---:|
| Lasso, CV min | 5 | 0.285 | 81% | 1.000 | 1.000 | |
| Lasso, 1-SE | 19 | 0.013 | 50% | 1.068 | 1.034 | 3 / 0 / 19 |
| adalasso_uni, CV min | 3 | 0.339 | 80% | 1.004 | 1.000 | 5 / 6 / 11 |
| adalasso_uni, 1-SE | 19 | 0.015 | 46% | 1.067 | 1.039 | 3 / 0 / 19 |
| adalasso_lasso, CV min | 6 | 0.131 | 71% | 1.003 | 0.997 | 6 / 4 / 12 |
| adalasso_lasso, 1-SE | 20 | **0.004** | 40% | 1.069 | 1.040 | 3 / 0 / 19 |
| uniLasso, CV min | 16 | 0.106 | 68% | 1.017 | 1.003 | 4 / 4 / 14 |
| uniLasso, 1-SE | 20 | 0.016 | 42% | 1.086 | 1.053 | 3 / 0 / 19 |
| suni2D, no prior, CV min | 6 | 0.269 | 79% | 1.007 | 0.997 | 4 / 8 / 10 |
| suni2D, no prior, 1-SE | 14 | 0.102 | 70% | 1.014 | 1.001 | 6 / 4 / 12 |
| suni2D, theory signs, marginal weights, CV min | 7 | 0.195 | 80% | 1.006 | 0.996 | 9 / 5 / 8 |
| suni2D, theory signs, marginal weights, 1-SE | **21** | 0.007 | 76% | 1.003 | 0.997 | 10 / 4 / 8 |
| suni2D, theory signs, max weights, CV min | 8 | 0.225 | **82%** | 1.003 | 0.992 | 11 / 6 / 5 |
| **suni2D, theory signs, max weights, 1-SE** | **21** | **0.004** | 79% | **0.998** | **0.991** | **14 / 5 / 3** |

adalasso_uni failed on 27 of the 100 HMDA splits; its HMDA comparisons use the other 73.

**Prior violations.** With theory signs and max weights, suni2D's 1-SE fit had no violation on any of the 100 splits in 21 of the 22 datasets.

- That is about as clean as the baselines' 1-SE fits (19–20 datasets), while it kept 79% of the signed predictors instead of their 40–50%.
- The lasso's CV minimum contradicted a theory sign on some split in 17 datasets.

**Held-out error, against the lasso's CV minimum.** The geometric-mean ratio was 0.998 (Gaussian) and 0.991 (binary).

| Class | ±1 SE | ±2 SE |
|---|---:|---:|
| Lower | 14 | 12 |
| Within | 5 | 8 |
| Higher | 3 | 2 |

The three higher datasets at ±1 SE:

| Dataset | Difference from the lasso's CV minimum (paired SE) |
|---|---:|
| Computers | +0.002% (0.001%) |
| winequality_red | +0.137% (0.065%) |
| pension401k | +1.977% (0.059%) |

**Binary deviance.** By test deviance instead of misclassification, the fit was lower than the lasso's CV minimum in 4 of the 5 binary datasets (mroz, CreditCard, Pima and SwissLabor) and higher in HMDA (+0.17%, paired SE 0.10%). [Every dataset's difference](../sign_baseline_panel/results/report_tables.md#study-4-observed-outcomes)

**Table 17. Like-for-like held-out comparisons of the theory-sign, max-weight fit** (datasets lower / within / higher by one paired SE)

| Reference | CV min vs CV min | 1-SE vs 1-SE | suni2D 1-SE vs baseline CV min | Same at ±2 SE |
|---|---:|---:|---:|---:|
| Lasso | 11 / 6 / 5 | 19 / 0 / 3 | 14 / 5 / 3 | 12 / 8 / 2 |
| adalasso_uni | 18 / 2 / 2 | 19 / 0 / 3 | 19 / 1 / 2 | 13 / 7 / 2 |
| adalasso_lasso | 14 / 3 / 5 | 19 / 0 / 3 | 16 / 2 / 4 | 12 / 7 / 3 |
| uniLasso | 14 / 5 / 3 | 19 / 0 / 3 | 18 / 2 / 2 | 17 / 4 / 1 |

The other suni2D variants are weaker. At the 1-SE choice against the lasso's CV minimum, the marginal-weight theory fit was 10 / 4 / 8, and suni2D without a prior 6 / 4 / 12.

![Held-out error differences from lasso and mean prior violations for the two theory-sign suni2D 1-SE fits across the 22 observed datasets](observed_signs.png)

*Figure 3.* **Left:** the mean held-out error of each theory-sign 1-SE fit minus that of the lasso's CV minimum, as a percentage of the lasso's error. Bars span ±1 paired SE over the 100 splits, so a bar entirely left of zero favors suni2D. **Right:** mean prior violations per split; open circles are the lasso's CV minimum. Asterisks mark the five binary datasets (misclassification). [Figure code](plot_observed_signs.R)

### 5.3 Cigarette demand: which sign does each method keep?

**Data.** The Cigar data are a panel of 46 US states over 1963–1992 ($n=1{,}380$, six predictors). The response is log cigarette sales per person.

**The prior.** Holding the home-state price fixed, a higher price in neighboring states reduces cross-border buying. So the neighboring-state price (`log_real_pimin`) gets the prior +. Its marginal correlation with sales is negative in all 100 training halves, so any method that follows marginal signs must drop it. [Rationale](../../sign_prior_data/sign_priors.csv) · [Baltagi and Levin on cross-border cigarette demand](https://www.sciencedirect.com/science/article/abs/pii/0954349X92900104)

**Table 18. Cigar, 100 splits**

| Fit | Held-out MSE | Neighboring price + / 0 / − | Signed predictors kept (of 3) | Violations |
|---|---:|---:|---:|---:|
| Lasso, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| Lasso, 1-SE | 0.02897 | 52 / 48 / 0 | 2.52 | 0 |
| adalasso_uni, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| adalasso_uni, 1-SE | 0.02867 | 100 / 0 / 0 | 3.00 | 0 |
| adalasso_lasso, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| adalasso_lasso, 1-SE | 0.02890 | 71 / 29 / 0 | 2.71 | 0 |
| uniLasso, CV min | 0.02796 | 0 / 100 / 0 | 2.00 | 0 |
| uniLasso, 1-SE | 0.03018 | 0 / 100 / 0 | 2.00 | 0 |
| suni2D, no prior, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| suni2D, no prior, 1-SE | 0.02796 | 0 / 100 / 0 | 2.00 | 0 |
| suni2D, theory signs, marginal weights, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| suni2D, theory signs, marginal weights, 1-SE | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| suni2D, theory signs, max weights, CV min | 0.02697 | 100 / 0 / 0 | 3.00 | 0 |
| **suni2D, theory signs, max weights, 1-SE** | **0.02697** | 100 / 0 / 0 | 3.00 | 0 |

**The theory-sign fits** kept the positive effect on every split at both rules. Their mean test MSE:

- equals the lasso's CV minimum: the difference is 0.000%, paired SE 0.003%;
- is 6.9% below the lasso's 1-SE fit, paired SE 0.44%.

**uniLasso at both rules, and suni2D without a prior at its 1-SE choice,** dropped the price on every split. Their MSE was 3.7% higher than the theory-sign fits' (paired SE 0.13%), and 11.9% higher for uniLasso's 1-SE fit (paired SE 0.46%).

**An OLS check on the same splits** supports the positive sign. Restricting the neighboring-state coefficient to be nonpositive sets it to zero, and that raised the mean test MSE by 3.68%, higher on 99 of 100 splits.

<details>
<summary>Reproduce the OLS check from the package root</summary>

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

## 6. Priors estimated from the data

Studies 1–4 give suni2D its signs from outside the data, and often no such signs exist. This section asks whether suni2D can instead take $\beta$ from a cross-validated multivariate fit of $y$ on $X$. The sign penalty would then pull toward multivariate directions instead of marginal ones. No user-supplied sign enters these fits, except in one hybrid described below.

### 6.1 Design

**First stages.** `suni2D(x, y, beta = ...)` fits one of four first stages on the training data and passes its coefficients on as $\beta$.

**Table 19. Data-derived priors, with the package defaults**

| `beta` | First stage | `prior.anchor` | A predictor the first stage sets to zero |
|---|---|---|---|
| `"lasso"` | Lasso at its CV minimum | `"none"` | keeps its univariate slope |
| `"relaxed"` | The lasso's support refitted without penalty (least squares, or logistic regression) | `"none"` | keeps its univariate slope |
| `"enet"` | The lasso plus a fixed ridge term, $\lambda_2=0.01$ relative to the median column variance | `"none"` | keeps its univariate slope |
| `"ridge"` | Ridge on standardized predictors, at its CV minimum | `"max"` | (no zeros) |

- **Anchor `"none"`** uses the standardized first-stage coefficient $b_j\operatorname{sd}(X_j)/\operatorname{sd}(y)$ as it is. A predictor the first stage drops keeps its marginal correlation $\operatorname{Cor}(X_j,y)$, which is also a standardized slope.
- **Anchor `"max"`** rescales the ridge coefficients so that a prior of median size gets the weight of the strongest marginal predictor. The ridge gives every predictor a prior, so this only fixes the overall scale.
- **Honest CV.** The first stage is tuned on the replicate's own ten folds. Inside each training fold `cv.suni2D` refits it, with the other nine folds as its CV folds, so the prior never sees the held-out fold.
- **Pairing.** The data, folds and grids are those of every archived replicate of Studies 1–4. Each fit therefore pairs with the baselines and the archived suni2D fits of Sections 2–5. suni2D without a prior was rerun alongside and reproduces the archived fits (Appendix E).
- **Hybrid (Studies 2 and 4): theory signs with lasso magnitudes** (`beta = "lasso"`, `prior.control = list(sign = s)`). A signed predictor takes its theory sign with the magnitude of its lasso coefficient, or of its univariate slope if the lasso drops it. An unsigned predictor keeps its lasso coefficient.

**How the defaults were chosen.** The anchors, the standardized ridge and the other settings were chosen in a pilot ([data_prior_weights](../data_prior_weights/README.md)). The pilot used replicates 101–130 of Study 1, replicates 1–30 of the realistic designs of Study 2 and splits 1–30 of Study 4. The generated tables repeat the main comparisons without those replicates (Tables D1u, D4u and D8u), and the counts barely change. The strong-noise designs of Study 2 and the designs of Study 3 played no part in the choice.

[First-stage code](../../../R/priorFit.R) · [Study code](../data_prior_weights/prior_lib.R)

### 6.2 Results

**Table 20. Each data prior at its CV minimum, against three references** (designs, settings or datasets lower / within / higher by one paired SE; GM error ratio in brackets; Study 2 at realistic noise)

| Reference | Prior | Study 1 (17 settings) | Study 2, Gaussian (51) | Study 2, binary (15) | Study 3 (4 designs) | Study 4 (22 datasets) |
|---|---|---:|---:|---:|---:|---:|
| suni2D without a prior, CV min | Lasso | 9 / 5 / 3 (0.936) | 14 / 17 / 20 (1.009) | 1 / 7 / 7 (1.040) | 0 / 1 / 3 (1.103) | 8 / 4 / 10 (1.002) |
| | Relaxed lasso | 10 / 6 / 1 (0.933) | 17 / 14 / 20 (1.005) | 1 / 8 / 6 (1.042) | 2 / 0 / 2 (1.045) | 7 / 6 / 9 (1.001) |
| | Elastic net | 9 / 6 / 2 (0.941) | 13 / 15 / 23 (1.011) | 2 / 6 / 7 (1.051) | 0 / 1 / 3 (1.139) | 7 / 3 / 12 (1.002) |
| | Ridge | 9 / 5 / 3 (0.989) | 14 / 14 / 23 (1.007) | 1 / 8 / 6 (1.032) | 1 / 0 / 3 (1.121) | 6 / 5 / 11 (1.000) |
| Lasso, CV min | Lasso | 11 / 0 / 6 (0.882) | 3 / 14 / 34 (1.045) | 1 / 1 / 13 (1.115) | 1 / 0 / 3 (1.014) | 3 / 5 / 14 (1.007) |
| | Relaxed lasso | 11 / 0 / 6 (0.879) | 3 / 14 / 34 (1.042) | 1 / 1 / 13 (1.116) | 1 / 0 / 3 (0.962) | 3 / 8 / 11 (1.006) |
| | Elastic net | 11 / 0 / 6 (0.887) | 4 / 9 / 38 (1.048) | 1 / 1 / 13 (1.126) | 1 / 0 / 3 (1.048) | 3 / 4 / 15 (1.007) |
| | Ridge | 11 / 0 / 6 (0.932) | 5 / 7 / 39 (1.044) | 0 / 2 / 13 (1.106) | 1 / 0 / 3 (1.031) | 2 / 6 / 14 (1.005) |
| Sign-prior fit at its 1-SE choice | Lasso | 4 / 2 / 11 (1.009) | 10 / 6 / 35 (0.995) | 0 / 0 / 15 (1.187) | 0 / 0 / 4 (1.692) | 2 / 4 / 16 (1.010) |
| | Relaxed lasso | 4 / 4 / 9 (1.006) | 10 / 5 / 36 (0.991) | 0 / 0 / 15 (1.189) | 0 / 0 / 4 (1.604) | 3 / 2 / 17 (1.010) |
| | Elastic net | 5 / 0 / 12 (1.015) | 9 / 7 / 35 (0.998) | 0 / 0 / 15 (1.200) | 0 / 0 / 4 (1.747) | 1 / 4 / 17 (1.010) |
| | Ridge | 1 / 3 / 13 (1.066) | 12 / 3 / 36 (0.994) | 0 / 0 / 15 (1.178) | 0 / 0 / 4 (1.719) | 2 / 2 / 18 (1.009) |

The sign-prior fit is the true-sign fit in Study 1, the theory-sign max-weight fit in Studies 2 and 4, and the max-weight fit with all signal signs correct in Study 3. Errors are RPE in Studies 1 and 3, excess error in Study 2, and test MSE or misclassification in Study 4.

**Study 1: the data priors predict about as well as the true signs.**

- The lasso prior's mean RPE at the CV minimum, averaged over the 17 settings, was 0.177. The true-sign 1-SE fit's was also 0.177, and the lasso's CV minimum had 0.207.
- Against the lasso's CV minimum it was lower in 11 settings and higher in 6: mixS at SNR 1 and five of the six mixD settings, where the signal is dense. It was lower than adalasso_lasso's CV minimum in 16 of 17.
- The gain is largest with many nulls (mixS at $p=100$ and $p=200$): RPE 0.164 and 0.230, against 0.193 and 0.263 for adalasso_lasso and 0.222 and 0.309 for the true-sign 1-SE fit. The lasso first stage also screens out nulls, which the true-sign prior says nothing about.
- **Why it works here.** The full-data lasso gave the right sign to 1.96 of the 2 conflict effects per replicate (Table D3). The prior therefore points the sign penalty the right way where the marginal sign is wrong.
- **What it costs.** The coefficient error was higher than the lasso's in 16 of 17 settings (GM 1.28). The lasso prior omitted 6.99 signals per replicate, against 5.03 for the lasso's CV minimum, and had 6.40 false positives against 16.47. The true-sign 1-SE fit had 0.96 times the lasso's coefficient error (Table D2).
- Without the 30 pilot replicates per setting, the counts are unchanged: 9 / 5 / 3 against no prior, 11 / 0 / 6 against the lasso (Table D1u).

**Study 2: no gain on real predictor rows.**

- No data prior improved on suni2D without a prior: 13–17 of the 51 Gaussian designs were lower and 20–23 higher, and 1–2 of the 15 binary designs lower and 6–7 higher (Table 20).
- So the data priors inherit suni2D's gap to the lasso. Without a prior, suni2D's CV minimum was lower / within / higher than the lasso's CV minimum in 8 / 13 / 30 Gaussian and 1 / 2 / 12 binary designs. The lasso prior gave 3 / 14 / 34 and 1 / 1 / 13.
- A data-prior fit had the lowest mean error of all practical fits in none of the 66 realistic-noise designs, and in 2 of the 51 Gaussian designs at strong noise.
- The theory-sign 1-SE fit had lower error than the lasso prior in 35 of 51 Gaussian and all 15 binary designs. The Gaussian GM ratio of 0.995 is pulled down by the pension401k designs, where the theory-sign 1-SE fit is far worse than the lasso ([Section 3.2](#32-results-at-realistic-noise), "The largest losses").
- Replicates 31–100 alone give the same picture: 12 / 20 / 19 against no prior and 3 / 16 / 32 against the lasso for the Gaussian designs (Table D4u).

**Study 3 designs: no gain without supplied signs, and a loss in m1.** At the CV minimum, against suni2D without a prior:

| Design | No prior | Lasso prior | Relaxed-lasso prior | Ridge prior | adalasso_lasso, CV min |
|---|---:|---:|---:|---:|---:|
| m6 ($p=500$) | 0.465 | 0.467 | **0.402** | 0.673 | 0.475 |
| Boston | 0.056 | 0.058 | 0.055 | 0.055 | **0.054** |
| CPS | **0.057** | 0.062 | 0.060 | 0.059 | 0.062 |
| m1 at SNR 1 ($p=200$) | **0.305** | 0.403 | 0.407 | 0.330 | 0.392 |

Mean RPE over 200 replicates; bold marks the lowest in each row (Table D6; paired differences in Table D7).

- The relaxed lasso is the only data prior that helped in m6. The ridge prior was much worse there.
- In m1, where every marginal sign is already right, the lasso-type priors raised the RPE by about a third.

**What the univariate fallback brings back.** Under `"none"` a predictor the lasso keeps gets its shrunken coefficient as its weight. A predictor it drops falls back to its univariate slope: its weight is its marginal correlation, and its sign is the sign of that correlation. A larger weight means a smaller penalty. The lasso at its CV minimum keeps many nulls with tiny coefficients, so the median kept weight is small. In every design except CPS, most dropped predictors therefore got a smaller penalty than the median kept predictor (Table 21). The share was about the same where the lasso prior helped (Study 1) as where it did not (m6, m1). What differs is which predictors they are.

**Table 21. Dropped predictors whose weight exceeds the median kept weight** (lasso prior, full-data first stage; share of the dropped predictors, then counts per replicate)

| Design | Lasso prior vs no prior, CV min | Share of the dropped | Signals, right marginal sign | Signals, wrong marginal sign | Nulls |
|---|---|---:|---:|---:|---:|
| Study 1, mixS (8 settings) | 4 / 3 / 1 settings | 61% | 6.05 | 0.08 | 19.9 |
| Study 1, mixN (3 settings) | 2 / 1 / 0 | 62% | 3.32 | 0.01 | 8.5 |
| Study 1, mixD (6 settings) | 3 / 1 / 2 | 53% | 3.69 | 0.18 | 2.5 |
| m6 | within | 72% | 0.02 | 0.96 | 314.5 |
| m1 at SNR 1 | higher | 63% | 5.28 | 0.31 | 104.6 |
| Boston | higher | 95% | 1.14 | 0.00 | 0.2 |
| CPS | higher | 17% | 0.32 | 0.00 | 0.4 |

Lower / within / higher RPE than suni2D without a prior, by one paired SE (Tables D2a and D7). The relaxed-lasso and elastic-net priors are in Table D7a ([check](../data_prior_weights/prior_scale_check.R)).

- **Study 1.** The dropped predictors with small penalties include about 3 to 6 signals per replicate whose marginal sign is right, and almost none whose marginal sign is wrong. The lasso keeps the conflict effects, with the right sign (Table D3). The fallback hands the signals the lasso dropped back to suni2D. In the pilot (30 replicates per setting), excluding the dropped predictors (`zero = "exclude"`) or raising the kept predictors' weights above them (`prior.anchor = "max"`) had higher RPE in 13 and 11 of the 17 settings ([data_prior_weights](../data_prior_weights/README.md)).
- **m6.** None of them is a signal with the right marginal sign. The lasso drops on average one of the three conflict effects per replicate, and the fallback gives it its wrong marginal sign and a small penalty. The lasso prior tied with suni2D without a prior. The relaxed lasso does not shrink the kept coefficients. It halves the nulls above the median (149.9 per replicate) and was the one data prior that helped in m6, but the dropped conflict effect still gets a small penalty (0.90 per replicate).
- **m1 at SNR 1.** The fallback gives a small penalty to 5.3 signals with the right marginal sign per replicate, and to 105 nulls. The relaxed lasso cuts the nulls to 33 but raised the RPE as much as the lasso prior (Table D7), so the fallback does not explain the loss in m1. The first stage is weak there: 15.6 of the 24.0 predictors the lasso keeps are nulls (Table D7a), and adalasso_lasso loses about as much (0.392). Every marginal sign is right, which favors the univariate weights of suni2D without a prior.
- **Boston.** The 95% are mostly signals with the right marginal sign: 1.14 of the 1.24 signals dropped per replicate. The lasso prior's RPE was 0.002 higher than without a prior.

So the share of dropped predictors with small penalties says little by itself. The fallback helped where the lasso dropped signals with the right marginal sign, and brought nothing where it dropped nulls and conflict effects.

**Study 4: no gain on observed outcomes.**

- Against suni2D without a prior, the lasso prior was lower / within / higher in 8 / 4 / 10 datasets, and against the lasso's CV minimum in 3 / 5 / 14 (GM 1.009 Gaussian, 1.000 binary).
- Against the theory-sign 1-SE fit it was lower in 2 datasets and higher in 16.
- It contradicted a theory sign 0.283 times per split, about as often as the lasso's CV minimum (0.285). The theory-sign 1-SE fit did so 0.004 times (Table D8).
- Splits 31–100 alone: 6 / 7 / 9 against no prior, 5 / 4 / 13 against the lasso, 1 / 5 / 16 against the theory-sign 1-SE fit (Table D8u).

**Theory signs with lasso magnitudes do not beat theory signs alone.** At the 1-SE choice, against the theory-sign max-weight 1-SE fit, the hybrid was lower / within / higher in 12 / 12 / 27 Gaussian designs and 0 / 0 / 15 binary designs of Study 2, and in 4 / 5 / 13 datasets of Study 4. The Gaussian GM ratio (0.953) again favors the hybrid only because of a few designs (Table D4). It contradicted the theory signs almost never: 0.003 times per Gaussian replicate in Study 2, and on no split of 21 datasets in Study 4. When credible signs exist, supplying them with max weights remains the better choice.

**The 1-SE rule with data priors.** With a data prior, `cv.1se` almost always keeps the CV minimum's $\zeta$ and only raises $\tau$:

| Fit | $\zeta$ moved, Study 1 | $\zeta$ moved, Study 3 |
|---|---:|---:|
| suni2D without a prior | 72.9% of replicates | 26.6% |
| Lasso, relaxed-lasso or elastic-net prior | 0.1–0.2% | 5.9–8.7% |
| Ridge prior | 0.0% | 0.1% |

So the 1-SE fit is the CV-minimum fit with the first stage's signs enforced, and its error is about the same. The data priors' 1-SE fits are much better than suni2D's own 1-SE fit without a prior (Study 1: 17 / 0 / 0 settings, GM 0.616, Table D0a). That reflects the sparser, less accurate 1-SE choice without a prior, not a better 1-SE rule.

**Cost and failures.**

- No fit failed, in 19,600 replicates and five or six fits each.
- The full-data lasso kept no predictor in 507 of the 13,200 Study 2 fits and 159 of the 2,200 Study 4 fits, almost all on GrowthData and the two equity-premium datasets. Every predictor then keeps its univariate slope, which is suni2D without a prior.
- Median seconds per `cv.suni2D` fit, first-stage CV and fold refits included:

| Fit | Study 1 | Study 2 | Study 3 | Study 4 |
|---|---:|---:|---:|---:|
| suni2D without a prior | 11.3 | 2.7 | 9.2 | 3.7 |
| Lasso prior | 37.1 | 4.9 | 17.0 | 5.1 |
| Ridge prior | 6.1 | 1.0 | 4.4 | 1.6 |

**Practical reading.**

- Without signs from outside the data, a lasso-type prior helped in the designed conflicts of Study 1, most with many nulls. On real predictor rows and observed outcomes it neither helped nor hurt relative to suni2D without a prior, and it lost to the lasso's CV minimum.
- With credible signs, supply them; data magnitudes added nothing.
- A predictor the lasso drops keeps its univariate slope, usually with a smaller penalty than the typical kept predictor. That helped where the dropped predictors were signals with the right marginal sign (Study 1), not where they were nulls and conflict effects (m6).

[All data-prior tables](../sign_baseline_panel/results/report_tables.md#data-derived-priors)

## 7. Limitations

- **Study 1 uses oracle signs.** Its prior differs from the default only for the predictors whose marginal sign is wrong. Studies 2 and 3 show what realistic and wrong signs do.
- **The counts are descriptive.** The lower / within / higher classes use one paired SE; the ±2 SE counts are given for the main comparisons. The post-hoc best baseline is chosen with the test results, which favors the baselines.
- **Max weights also convey importance.** Part of their gain, especially in m6, comes from the labels marking the signals. In Study 2 the theory labels also fall on nulls and on wrongly signed signals, as real labels would.
- **At strong signal the CV minimum is the better choice for prediction.** With half the noise, the theory-sign 1-SE fit lost to the CV minima of the lasso and the two adaptive lassos in more Gaussian designs than it won (Appendix C). The theory-sign CV-minimum fit still tied the lasso's CV minimum there (20 / 8 / 23, GM 1.00).
- **uniLasso was run as the package implements it.** Its first stage is not refitted in the CV folds, so its CV is optimistic. In m6 and m1 its 1-SE fit was better than its CV minimum.
- **The authors wrote the 22 sets of theory signs.** They come with rationales, and one label was revised after inspecting the data. Nine datasets contain labels the fitted truth contradicts. Labels written by independent domain experts could do better or worse.
- **Splits are random.** The equity-premium series are monthly time series and Cigar is a state–year panel. Random half-splits ignore that dependence for all methods alike; forecasting claims would need chronological or state-held-out validation.
- **Computing time was not compared.** suni2D fits a 100 × 20 grid in each fold (100 × 15 for binary outcomes), against 100–200 $\lambda$ values for the baselines. A lasso prior adds its first stage and the refits in the folds: its median fit took 1.4–3.3 times as long as suni2D's without a prior (Section 6.2).
- **The data-prior defaults were chosen on part of the same replicates.** The pilot used replicates 101–130 of Study 1, 1–30 of the realistic designs of Study 2 and splits 1–30 of Study 4. Without them the counts of Section 6 barely change (Tables D1u, D4u and D8u).
- **The data priors were run only with the package defaults.** A predictor the first stage drops falls back to its univariate slope, at the size of a marginal correlation, while a kept one gets its shrunken coefficient (Table 21).

## Appendix

### A. Study 1 details

**Table A1. Each setting: suni2D with the true signs at its 1-SE choice, against the baseline with the lowest mean RPE at its CV minimum**

| Setting | $n$, $p$, SNR | Best baseline | Its RPE | suni2D RPE | Difference (MCSE) | SSE ratio | Reversed: suni2D / baseline | False pos.: suni2D / baseline | In best band (of 200) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mixS_snr1 | 200, 50, 1 | adalasso_uni | 0.157 | 0.157 | +0.0003 (0.0018) W | 0.84 | 0.00 / 0.51 | 7.0 / 5.9 | 199 |
| mixS_snr2 | 200, 50, 2 | adalasso_uni | 0.161 | 0.152 | −0.0083 (0.0019) L | 0.79 | 0.00 / 0.71 | 7.5 / 6.7 | 196 |
| mixS_snr5 | 200, 50, 5 | adalasso_uni | 0.163 | 0.150 | −0.0123 (0.0028) L | 0.84 | 0.00 / 0.66 | 6.8 / 6.8 | 195 |
| mixS_snr10 | 200, 50, 10 | adalasso_uni | 0.170 | 0.158 | −0.0114 (0.0031) L | 0.90 | 0.00 / 0.51 | 6.6 / 7.2 | 195 |
| mixS_snr20 | 200, 50, 20 | adalasso_uni | 0.189 | 0.173 | −0.0157 (0.0047) L | 0.92 | 0.00 / 0.32 | 6.3 / 7.7 | 197 |
| mixS_snr5_n100 | 100, 50, 5 | adalasso_uni | 0.417 | 0.385 | −0.0323 (0.0064) L | 0.80 | 0.00 / 0.62 | 8.2 / 7.6 | 188 |
| mixS_snr5_p100 | 200, 100, 5 | adalasso_lasso | 0.193 | 0.222 | +0.0282 (0.0082) H | 0.62 | 0.00 / 0.00 | 12.9 / 4.3 | 162 |
| mixS_snr5_p200 | 200, 200, 5 | adalasso_lasso | 0.263 | 0.309 | +0.0460 (0.0098) H | 0.64 | 0.00 / 0.00 | 18.3 / 5.5 | 139 |
| mixN_snr2 | 200, 50, 2 | adalasso_lasso | 0.147 | 0.149 | +0.0024 (0.0031) W | 0.78 | 0.00 / 0.01 | 9.6 / 5.0 | 195 |
| mixN_snr5 | 200, 50, 5 | adalasso_lasso | 0.147 | 0.144 | −0.0031 (0.0029) L | 0.67 | 0.00 / 0.00 | 8.8 / 3.6 | 194 |
| mixN_snr10 | 200, 50, 10 | adalasso_uni | 0.156 | 0.148 | −0.0082 (0.0022) L | 0.88 | 0.00 / 0.15 | 8.6 / 9.7 | 189 |
| mixD_snr2 | 500, 60, 2 | Lasso | 0.102 | 0.105 | +0.0030 (0.0009) H | 1.00 | 0.00 / 0.28 | 7.6 / 13.2 | 200 |
| mixD_snr5 | 500, 60, 5 | Lasso | 0.114 | 0.116 | +0.0023 (0.0010) H | 0.99 | 0.00 / 0.02 | 10.9 / 14.9 | 200 |
| mixD_snr10 | 500, 60, 10 | Lasso | 0.119 | 0.118 | −0.0016 (0.0011) L | 0.98 | 0.00 / 0.00 | 11.2 / 15.3 | 200 |
| mixD_snr20 | 500, 60, 20 | Lasso | 0.123 | 0.125 | +0.0020 (0.0047) W | 0.99 | 0.00 / 0.00 | 10.9 / 15.4 | 200 |
| mixD_snr5_n200 | 200, 60, 5 | Lasso | 0.287 | 0.287 | −0.0009 (0.0029) W | 1.00 | 0.00 / 0.35 | 8.7 / 12.9 | 198 |
| mixD_E98_snr5 | 500, 60, 5 | Lasso | 0.106 | 0.109 | +0.0026 (0.0011) H | 1.00 | 0.00 / 0.10 | 9.5 / 14.1 | 200 |

**Table A2. Mean RPE of every fit in all 20 settings** (the 17 settings plus three grid variants on the same data)

| Setting | Lasso, CV min | Lasso, 1-SE | adalasso_uni, CV min | adalasso_uni, 1-SE | adalasso_lasso, CV min | adalasso_lasso, 1-SE | uniLasso, CV min | uniLasso, 1-SE | suni2D, no prior, CV min | suni2D, no prior, 1-SE | suni2D, true signs, CV min | suni2D, true signs, 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mixS_snr1 | 0.168 | 0.266 | 0.157 | 0.249 | 0.182 | 0.278 | 0.199 | 0.276 | 0.161 | 0.200 | 0.160 | 0.157 |
| mixS_snr2 | 0.177 | 0.281 | 0.161 | 0.261 | 0.169 | 0.261 | 0.292 | 0.381 | 0.161 | 0.260 | 0.156 | 0.152 |
| mixS_snr5 | 0.189 | 0.285 | 0.163 | 0.263 | 0.166 | 0.245 | 0.574 | 0.691 | 0.163 | 0.274 | 0.155 | 0.150 |
| mixS_snr10 | 0.204 | 0.300 | 0.170 | 0.261 | 0.188 | 0.270 | 1.045 | 1.200 | 0.170 | 0.268 | 0.162 | 0.158 |
| mixS_snr20 | 0.219 | 0.314 | 0.189 | 0.269 | 0.211 | 0.301 | 2.003 | 2.237 | 0.194 | 0.289 | 0.177 | 0.173 |
| mixS_snr5_n100 | 0.461 | 0.623 | 0.417 | 0.585 | 0.430 | 0.586 | 0.752 | 0.903 | 0.424 | 0.597 | 0.396 | 0.385 |
| mixS_snr5_p100 | 0.287 | 0.390 | 0.223 | 0.334 | 0.193 | 0.284 | 0.610 | 0.697 | 0.223 | 0.347 | 0.224 | 0.222 |
| mixS_snr5_p200 | 0.409 | 0.525 | 0.305 | 0.420 | 0.263 | 0.359 | 0.688 | 0.715 | 0.307 | 0.439 | 0.310 | 0.309 |
| mixN_snr2 | 0.174 | 0.265 | 0.152 | 0.245 | 0.147 | 0.228 | 0.350 | 0.428 | 0.156 | 0.264 | 0.152 | 0.149 |
| mixN_snr5 | 0.187 | 0.274 | 0.149 | 0.237 | 0.147 | 0.219 | 0.721 | 0.833 | 0.150 | 0.256 | 0.147 | 0.144 |
| mixN_snr10 | 0.198 | 0.286 | 0.156 | 0.242 | 0.163 | 0.233 | 1.338 | 1.502 | 0.157 | 0.250 | 0.152 | 0.148 |
| mixD_snr2 | 0.102 | 0.164 | 0.109 | 0.166 | 0.116 | 0.169 | 0.270 | 0.317 | 0.111 | 0.177 | 0.106 | 0.105 |
| mixD_snr5 | 0.114 | 0.176 | 0.134 | 0.194 | 0.127 | 0.191 | 0.573 | 0.640 | 0.134 | 0.197 | 0.118 | 0.116 |
| mixD_snr10 | 0.119 | 0.180 | 0.137 | 0.202 | 0.126 | 0.184 | 1.059 | 1.157 | 0.137 | 0.201 | 0.120 | 0.118 |
| mixD_snr20 | 0.123 | 0.184 | 0.137 | 0.204 | 0.125 | 0.179 | 2.023 | 2.178 | 0.144 | 0.212 | 0.127 | 0.125 |
| mixD_snr5_n200 | 0.287 | 0.384 | 0.308 | 0.403 | 0.324 | 0.398 | 0.725 | 0.807 | 0.314 | 0.430 | 0.290 | 0.287 |
| mixD_E98_snr5 | 0.106 | 0.171 | 0.119 | 0.181 | 0.123 | 0.179 | 0.353 | 0.411 | 0.120 | 0.187 | 0.110 | 0.109 |
| mixS_snr5, rectangular $\tau$ grid | 0.189 | 0.285 | 0.163 | 0.263 | 0.166 | 0.245 | 0.574 | 0.691 | 0.163 | 0.270 | 0.155 | 0.150 |
| mixD_snr10, $\zeta$ to $10^{-6}$ | 0.119 | 0.180 | 0.137 | 0.202 | 0.126 | 0.184 | 1.059 | 1.157 | 0.137 | 0.200 | 0.118 | 0.116 |
| mixD_snr20, $\zeta$ to $10^{-6}$ | 0.123 | 0.184 | 0.137 | 0.204 | 0.125 | 0.179 | 2.023 | 2.178 | 0.139 | 0.204 | 0.119 | 0.117 |

In the grid variants the baseline fits are those of the parent setting.

**Pilot with real correlation matrices (exploratory).** This pilot generates new Gaussian rows from correlation matrices estimated on 74 real datasets. Its coefficient families are:

- dense standard normals;
- sparse normal or uniform magnitudes on 20% of the predictors;
- ridge fits to the real outcome;
- theory-signed uniform magnitudes.

The screen crossed these with two sample sizes and SNR 1, 5 and 20, giving 3,372 designs, and fitted only adalasso_uni and uniLasso. From the screen, 16 designs were chosen:

- only designs where adalasso_uni was the better baseline;
- mostly those with many adalasso_uni sign errors;
- at most one per correlation matrix.

Each chosen design was then rerun on 20 fresh replicates with all fits. The selection favors settings where signs matter, and 20 replicates give means only.

In these designs, the true-sign 1-SE fit had a lower mean RPE than the CV minimum of:

- adalasso_uni in all 16;
- adalasso_lasso in 13;
- the lasso in 9.

[Pilot design](../linear_sign_rashomon/semisynth/README.md)

**Table A3. Pilot designs (20 replicates each): mean RPE**

| Design | Lasso, CV min | Lasso, 1-SE | adalasso_uni, CV min | adalasso_lasso, CV min | uniLasso, CV min | suni2D, no prior, 1-SE | suni2D, true signs, CV min | suni2D, true signs, 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mushroom, dense normal, $n$ 425, SNR 5 | 0.208 | 0.265 | 0.244 | 0.226 | 0.418 | 0.311 | 0.200 | 0.199 |
| Singh2002, ridge, $n$ 120, SNR 20 | 0.784 | 0.917 | 1.026 | 0.896 | 1.549 | 1.166 | 0.761 | 0.737 |
| Golub1999, ridge, $n$ 300, SNR 5 | 0.162 | 0.244 | 0.198 | 0.193 | 0.254 | 0.256 | 0.175 | 0.174 |
| Koussounadis2014, dense normal, $n$ 120, SNR 20 | 0.787 | 0.969 | 1.067 | 0.924 | 2.115 | 1.264 | 0.800 | 0.773 |
| superconductor, dense normal, $n$ 385, SNR 20 | 0.190 | 0.286 | 0.213 | 0.211 | 1.990 | 0.308 | 0.193 | 0.193 |
| GrowthData, dense normal, $n$ 255, SNR 20 | 0.193 | 0.264 | 0.230 | 0.217 | 1.949 | 0.361 | 0.219 | 0.220 |
| whoari, ridge, $n$ 330, SNR 5 | 0.192 | 0.287 | 0.250 | 0.236 | 0.331 | 0.322 | 0.202 | 0.199 |
| arcene, ridge, $n$ 300, SNR 5 | 0.221 | 0.290 | 0.259 | 0.244 | 0.669 | 0.365 | 0.223 | 0.216 |
| sonar, ridge, $n$ 120, SNR 20 | 0.637 | 0.793 | 0.760 | 0.758 | 1.247 | 0.971 | 0.652 | 0.641 |
| Scheetz2006, ridge, $n$ 120, SNR 20 | 0.569 | 0.657 | 0.734 | 0.724 | 1.156 | 0.885 | 0.633 | 0.632 |
| equity premium macro+tech, theory-signed, $n$ 100, SNR 20 | 0.297 | 0.468 | 0.401 | 0.316 | 0.775 | 0.575 | 0.312 | 0.303 |
| equity premium macro, theory-signed, $n$ 100, SNR 5 | 0.118 | 0.268 | 0.132 | 0.116 | 0.166 | 0.154 | 0.115 | 0.111 |
| spectf_heart, sparse uniform, $n$ 250, SNR 20 | 0.125 | 0.195 | 0.175 | 0.053 | 2.787 | 0.265 | 0.107 | 0.100 |
| brca1, sparse uniform, $n$ 300, SNR 20 | 0.126 | 0.211 | 0.158 | 0.056 | 0.263 | 0.211 | 0.115 | 0.112 |
| BostonHousing2, dense normal, $n$ 100, SNR 5 | 0.115 | 0.260 | 0.120 | 0.129 | 0.236 | 0.216 | 0.098 | 0.096 |
| Computers, dense normal, $n$ 250, SNR 1 | 0.045 | 0.125 | 0.046 | 0.046 | 0.062 | 0.063 | 0.043 | 0.042 |

### B. Study 3 details

The four tables below give, for each fit, both selections. Columns:

- the RPE at the CV minimum and at the 1-SE choice;
- the coefficient SSE at both;
- the signal fates and false positives at the 1-SE choice;
- best-band membership out of 200.

The full tables, with every prior scenario, are in the [generated tables](../sign_baseline_panel/results/report_tables.md#study-3-wrong-signs).

**m6** (12 signals, 488 nulls)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.641 (0.011) | 0.766 (0.012) | 4.08 / 5.16 | 9.79 / 2.21 / 0.00 | 12.69 | 49 / 5 |
| adalasso_uni | 0.466 (0.011) | 0.607 (0.013) | 3.03 / 4.36 | 10.02 / 1.99 / 0.00 | 5.84 | 166 / 128 |
| adalasso_lasso | 0.475 (0.015) | 0.622 (0.016) | 3.21 / 4.51 | 9.31 / 2.68 / 0.00 | 1.32 | 131 / 74 |
| uniLasso | 0.907 (0.022) | 0.714 (0.008) | 5.81 / 5.13 | 8.88 / 3.12 / 0.00 | 9.51 | 151 / 99 |
| suni2D, no prior | 0.465 (0.011) | 0.599 (0.011) | 3.03 / 4.21 | 10.09 / 1.91 / 0.00 | 16.68 | 166 / 85 |
| Marginal weights: all correct | 0.466 (0.011) | 0.467 (0.011) | 3.03 / 3.03 | 11.29 / 0.71 / 0.00 | 24.80 | 166 / 165 |
| Marginal weights: 25% flipped | 0.466 (0.011) | 0.620 (0.014) | 3.04 / 4.26 | 10.16 / 1.83 / 0.00 | 17.61 | 166 / 76 |
| Marginal weights: 50% flipped | 0.465 (0.011) | 0.619 (0.014) | 3.03 / 4.27 | 10.23 / 1.77 / 0.00 | 16.40 | 166 / 70 |
| Marginal weights: all flipped | 0.465 (0.011) | 0.620 (0.014) | 3.03 / 4.28 | 10.24 / 1.75 / 0.00 | 15.45 | 166 / 74 |
| Marginal weights: random signs on nulls only | 0.474 (0.012) | 0.579 (0.009) | 3.09 / 4.12 | 9.98 / 2.02 / 0.00 | 13.79 | 170 / 99 |
| Marginal weights: correct signals + random null signs | 0.364 (0.010) | 0.348 (0.009) | 2.25 / 2.17 | 11.69 / 0.32 / 0.00 | 22.62 | 189 / 186 |
| Max weights: all correct | 0.179 (0.006) | 0.179 (0.006) | 1.06 / 1.06 | 12.00 / 0.00 / 0.00 | 9.66 | 200 / 200 |
| Max weights: 25% flipped | 0.179 (0.006) | 0.281 (0.007) | 1.06 / 1.85 | 11.90 / 0.10 / 0.00 | 7.92 | 200 / 200 |
| Max weights: 50% flipped | 0.179 (0.006) | 0.279 (0.007) | 1.06 / 1.82 | 11.91 / 0.09 / 0.00 | 8.25 | 200 / 200 |
| Max weights: all flipped | 0.179 (0.006) | 0.276 (0.007) | 1.06 / 1.79 | 11.95 / 0.05 / 0.00 | 8.38 | 200 / 200 |
| Max weights: random signs on nulls only | 0.900 (0.013) | 0.876 (0.011) | 6.01 / 5.91 | 8.68 / 3.32 / 0.00 | 31.71 | 4 / 2 |
| Max weights: correct signals + random null signs | 0.511 (0.011) | 0.491 (0.010) | 3.11 / 3.00 | 11.65 / 0.35 / 0.00 | 47.47 | 151 / 141 |

**Boston** (8 signals, 4 nulls)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.054 (0.002) | 0.133 (0.004) | 0.06 / 0.41 | 6.76 / 1.24 / 0.00 | 0.55 | 200 / 166 |
| adalasso_uni | 0.057 (0.002) | 0.138 (0.004) | 0.07 / 0.44 | 6.25 / 1.75 / 0.00 | 0.55 | 200 / 98 |
| adalasso_lasso | 0.054 (0.002) | 0.125 (0.004) | 0.05 / 0.31 | 6.21 / 1.78 / 0.00 | 0.15 | 200 / 129 |
| uniLasso | 0.131 (0.002) | 0.215 (0.005) | 0.42 / 0.56 | 4.78 / 3.23 / 0.00 | 0.27 | 116 / 1 |
| suni2D, no prior | 0.056 (0.002) | 0.119 (0.002) | 0.07 / 0.37 | 6.60 / 1.40 / 0.00 | 0.61 | 200 / 135 |
| Marginal weights: all correct | 0.050 (0.002) | 0.047 (0.002) | 0.06 / 0.06 | 7.41 / 0.59 / 0.00 | 1.68 | 200 / 200 |
| Marginal weights: 25% flipped | 0.057 (0.002) | 0.128 (0.004) | 0.07 / 0.27 | 6.56 / 1.40 / 0.04 | 1.83 | 200 / 112 |
| Marginal weights: 50% flipped | 0.058 (0.002) | 0.142 (0.005) | 0.07 / 0.36 | 6.24 / 1.72 / 0.05 | 1.83 | 200 / 81 |
| Marginal weights: all flipped | 0.058 (0.002) | 0.143 (0.005) | 0.07 / 0.47 | 5.72 / 2.16 / 0.12 | 1.97 | 200 / 72 |
| Marginal weights: random signs on nulls only | 0.058 (0.002) | 0.114 (0.002) | 0.07 / 0.24 | 6.76 / 1.24 / 0.00 | 1.68 | 200 / 152 |
| Marginal weights: correct signals + random null signs | 0.052 (0.002) | 0.049 (0.002) | 0.06 / 0.06 | 7.52 / 0.48 / 0.00 | 1.59 | 200 / 200 |
| Max weights: all correct | 0.048 (0.002) | 0.045 (0.002) | 0.06 / 0.06 | 7.51 / 0.48 / 0.00 | 1.20 | 200 / 200 |
| Max weights: 25% flipped | 0.051 (0.002) | 0.125 (0.004) | 0.07 / 0.25 | 6.81 / 1.16 / 0.03 | 1.42 | 200 / 129 |
| Max weights: 50% flipped | 0.051 (0.002) | 0.132 (0.004) | 0.07 / 0.32 | 6.83 / 1.14 / 0.02 | 1.53 | 200 / 103 |
| Max weights: all flipped | 0.051 (0.002) | 0.135 (0.005) | 0.07 / 0.45 | 6.27 / 1.70 / 0.04 | 1.89 | 200 / 102 |
| Max weights: random signs on nulls only | 0.061 (0.002) | 0.115 (0.002) | 0.06 / 0.22 | 6.70 / 1.30 / 0.00 | 1.97 | 200 / 148 |
| Max weights: correct signals + random null signs | 0.050 (0.002) | 0.047 (0.002) | 0.05 / 0.05 | 7.58 / 0.41 / 0.00 | 1.46 | 200 / 200 |

**CPS** (9 signals, 6 nulls)

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.054 (0.001) | 0.134 (0.004) | 0.08 / 0.09 | 7.51 / 1.49 / 0.00 | 0.50 | 200 / 165 |
| adalasso_uni | 0.057 (0.002) | 0.138 (0.004) | 0.08 / 0.09 | 6.73 / 2.27 / 0.00 | 0.24 | 200 / 126 |
| adalasso_lasso | 0.062 (0.002) | 0.134 (0.004) | 0.10 / 0.12 | 5.68 / 3.32 / 0.00 | 0.16 | 200 / 102 |
| uniLasso | 0.055 (0.002) | 0.145 (0.004) | 0.07 / 0.09 | 6.65 / 2.35 / 0.00 | 0.19 | 200 / 190 |
| suni2D, no prior | 0.057 (0.002) | 0.056 (0.002) | 0.08 / 0.08 | 8.62 / 0.38 / 0.00 | 2.32 | 200 / 200 |
| Marginal weights: all correct | 0.057 (0.002) | 0.056 (0.002) | 0.08 / 0.08 | 8.64 / 0.36 / 0.00 | 2.36 | 200 / 200 |
| Marginal weights: 25% flipped | 0.059 (0.002) | 0.110 (0.003) | 0.09 / 0.13 | 7.06 / 1.92 / 0.01 | 2.34 | 200 / 147 |
| Marginal weights: 50% flipped | 0.059 (0.002) | 0.133 (0.003) | 0.09 / 0.15 | 6.38 / 2.60 / 0.01 | 2.29 | 200 / 103 |
| Marginal weights: all flipped | 0.058 (0.002) | 0.145 (0.004) | 0.08 / 0.14 | 6.62 / 2.38 / 0.00 | 2.33 | 200 / 87 |
| Marginal weights: random signs on nulls only | 0.054 (0.002) | 0.051 (0.002) | 0.07 / 0.06 | 8.68 / 0.32 / 0.00 | 1.78 | 200 / 200 |
| Marginal weights: correct signals + random null signs | 0.052 (0.002) | 0.049 (0.002) | 0.07 / 0.06 | 8.71 / 0.29 / 0.00 | 1.92 | 200 / 200 |
| Max weights: all correct | 0.047 (0.002) | 0.046 (0.002) | 0.06 / 0.06 | 8.75 / 0.25 / 0.00 | 0.94 | 200 / 200 |
| Max weights: 25% flipped | 0.049 (0.002) | 0.100 (0.003) | 0.06 / 0.11 | 7.21 / 1.77 / 0.01 | 1.01 | 200 / 173 |
| Max weights: 50% flipped | 0.048 (0.002) | 0.124 (0.003) | 0.06 / 0.13 | 6.82 / 2.17 / 0.01 | 1.00 | 200 / 145 |
| Max weights: all flipped | 0.047 (0.002) | 0.131 (0.003) | 0.06 / 0.12 | 7.53 / 1.45 / 0.02 | 1.25 | 200 / 131 |
| Max weights: random signs on nulls only | 0.055 (0.002) | 0.052 (0.002) | 0.09 / 0.07 | 8.71 / 0.28 / 0.01 | 3.14 | 200 / 200 |
| Max weights: correct signals + random null signs | 0.050 (0.001) | 0.047 (0.001) | 0.07 / 0.06 | 8.72 / 0.28 / 0.00 | 2.15 | 200 / 200 |

**m1 at SNR 1** (an extreme setting)

- **Design.** $n=100$, $p=200$. The predictors form two independent Gaussian AR(1) blocks with lag-$h$ correlation $0.5^h$: 15 signals and 185 nulls. The slopes are 2.5 (five), 1.5 (five) and 0.5 (five), all positive. $\sigma^2=\gamma^\top\Sigma\gamma$.
- **Results.** The pattern is that of the other designs. Wrong marginal-weight signs leave the CV-minimum RPE within one paired SE of suni2D without a prior, or below it (differences −0.010 to +0.004), and at the 1-SE choice they raise the RPE toward the baselines' 1-SE fits. Random null labels with marginal weights again help (0.276 / 0.259, against 0.305 / 0.304 without a prior). uniLasso's CV minimum is again worse than its 1-SE fit.

| Fit | RPE, CV min | RPE, 1-SE | SSE, CV min / 1-SE | 1-SE: correct / omitted / reversed | 1-SE false pos. | In best band, CV min / 1-SE |
|---|---:|---:|---:|---:|---:|---:|
| Lasso | 0.342 (0.011) | 0.455 (0.012) | 31.51 / 26.83 | 6.04 / 8.96 / 0.00 | 2.68 | 196 / 65 |
| adalasso_uni | 0.294 (0.009) | 0.412 (0.012) | 30.83 / 28.34 | 5.24 / 9.76 / 0.00 | 0.99 | 196 / 166 |
| adalasso_lasso | 0.392 (0.012) | 0.518 (0.014) | 45.68 / 38.02 | 3.19 / 11.81 / 0.00 | 0.60 | 145 / 23 |
| uniLasso | 0.447 (0.020) | 0.338 (0.013) | 49.77 / 31.57 | 7.20 / 7.79 / 0.01 | 6.79 | 200 / 200 |
| suni2D, no prior | 0.305 (0.012) | 0.304 (0.012) | 32.34 / 32.09 | 7.88 / 7.12 / 0.00 | 8.20 | 198 / 197 |
| Marginal weights: all correct | 0.305 (0.012) | 0.304 (0.012) | 32.35 / 32.10 | 7.88 / 7.12 / 0.00 | 8.21 | 198 / 197 |
| Marginal weights: 25% flipped | 0.305 (0.010) | 0.356 (0.009) | 32.51 / 36.51 | 6.42 / 8.56 / 0.01 | 7.72 | 196 / 168 |
| Marginal weights: 50% flipped | 0.309 (0.010) | 0.403 (0.010) | 32.62 / 37.07 | 5.44 / 9.56 / 0.00 | 6.05 | 196 / 127 |
| Marginal weights: all flipped | 0.295 (0.009) | 0.456 (0.014) | 30.96 / 33.99 | 5.54 / 9.46 / 0.00 | 5.75 | 196 / 91 |
| Marginal weights: random signs on nulls only | 0.276 (0.009) | 0.259 (0.008) | 30.43 / 28.92 | 8.30 / 6.69 / 0.00 | 5.48 | 197 / 192 |
| Marginal weights: correct signals + random null signs | 0.276 (0.009) | 0.259 (0.008) | 30.50 / 28.99 | 8.31 / 6.69 / 0.00 | 5.56 | 197 / 192 |
| Max weights: all correct | 0.225 (0.012) | 0.223 (0.011) | 25.67 / 25.36 | 10.12 / 4.88 / 0.00 | 5.32 | 199 / 199 |
| Max weights: 25% flipped | 0.230 (0.011) | 0.274 (0.008) | 26.38 / 30.68 | 8.15 / 6.81 / 0.04 | 4.41 | 198 / 192 |
| Max weights: 50% flipped | 0.218 (0.007) | 0.320 (0.008) | 24.83 / 32.04 | 6.99 / 7.96 / 0.05 | 3.37 | 198 / 179 |
| Max weights: all flipped | 0.210 (0.008) | 0.358 (0.012) | 23.63 / 26.25 | 7.50 / 7.46 / 0.04 | 3.50 | 198 / 174 |
| Max weights: random signs on nulls only | 0.461 (0.014) | 0.426 (0.011) | 42.47 / 38.70 | 6.04 / 8.96 / 0.00 | 14.55 | 144 / 118 |
| Max weights: correct signals + random null signs | 0.339 (0.015) | 0.303 (0.012) | 34.75 / 31.02 | 8.99 / 6.01 / 0.00 | 13.41 | 199 / 186 |

In m1 every signal's population marginal sign is already correct. The "all correct" marginal-weight prior therefore differs from the default only where a sample marginal sign is wrong, and it nearly reproduces suni2D without a prior.

**Paired RPE differences of the marginal-weight fits** (mean, paired MCSE, class):

| Design | 25% flipped, CV min − no prior, CV min | 50% flipped, CV min − no prior, CV min | All flipped, CV min − no prior, CV min | 25% flipped, 1-SE − lasso 1-SE | 25% flipped, 1-SE − adalasso_uni 1-SE | All flipped, 1-SE − lasso 1-SE | Random null signs, CV min − no prior, CV min | Random null signs, 1-SE − no prior, 1-SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| m6 | +0.0008 (0.0012) W | −0.00002 (0.00001) L | −0.0002 (0.0001) L | −0.1464 (0.0135) L | +0.0126 (0.0077) H | −0.1463 (0.0131) L | +0.0087 (0.0028) H | −0.0209 (0.0054) L |
| Boston | +0.0017 (0.0010) H | +0.0022 (0.0007) H | +0.0020 (0.0005) H | −0.0045 (0.0042) L | −0.0101 (0.0044) L | +0.0106 (0.0026) H | +0.0025 (0.0006) H | −0.0043 (0.0012) L |
| CPS | +0.0022 (0.0005) H | +0.0022 (0.0006) H | +0.0009 (0.0004) H | −0.0248 (0.0041) L | −0.0280 (0.0041) L | +0.0108 (0.0030) H | −0.0033 (0.0007) L | −0.0059 (0.0009) L |
| m1 at SNR 1 | +0.0005 (0.0070) W | +0.0039 (0.0075) W | −0.0100 (0.0067) L | −0.0992 (0.0116) L | −0.0566 (0.0116) L | +0.0007 (0.0101) W | −0.0291 (0.0085) L | −0.0452 (0.0089) L |

### C. Study 2 at strong signal

The noise SD is halved for Gaussian outcomes, and the slopes are doubled for binary ones.

**Table C1. Strong signal: theory signs with max weights against each baseline** (designs lower / within / higher, GM error ratio)

| Outcome | Reference | CV min vs CV min | 1-SE vs 1-SE | suni2D 1-SE vs baseline CV min | Same, at ±2 SE |
|---|---|---:|---:|---:|---:|
| Gaussian (51 designs) | Lasso | 20 / 8 / 23 (1.00) | 49 / 0 / 2 (0.36) | 20 / 6 / 25 (1.16) | 18 / 12 / 21 |
| | adalasso_uni | 19 / 11 / 21 (1.00) | 49 / 0 / 2 (0.37) | 18 / 9 / 24 (1.16) | 16 / 17 / 18 |
| | adalasso_lasso | 24 / 13 / 14 (0.98) | 49 / 0 / 2 (0.37) | 19 / 7 / 25 (1.14) | 15 / 17 / 19 |
| | uniLasso | 34 / 4 / 13 (0.48) | 48 / 1 / 2 (0.25) | 34 / 10 / 7 (0.56) | 28 / 18 / 5 |
| | Best baseline (post hoc) | 6 / 10 / 35 (1.05) | | 10 / 8 / 33 (1.22) | 6 / 18 / 27 |
| Binary (15 designs) | Lasso | 11 / 2 / 2 (0.95) | 15 / 0 / 0 (0.31) | 12 / 1 / 2 (0.93) | 7 / 7 / 1 |
| | adalasso_uni | 12 / 1 / 2 (0.93) | 15 / 0 / 0 (0.30) | 11 / 2 / 2 (0.91) | 9 / 5 / 1 |
| | adalasso_lasso | 13 / 1 / 1 (0.91) | 15 / 0 / 0 (0.31) | 12 / 3 / 0 (0.89) | 12 / 3 / 0 |
| | uniLasso | 12 / 2 / 1 (0.72) | 15 / 0 / 0 (0.26) | 14 / 1 / 0 (0.70) | 14 / 1 / 0 |
| | Best baseline (post hoc) | 7 / 4 / 4 (0.99) | | 9 / 2 / 4 (0.97) | 7 / 6 / 2 |

**Table C2. Strong signal: every suni2D variant at its 1-SE choice**

| Fit | Gaussian, vs lasso CV min | Gaussian, vs best baseline | Binary, vs lasso CV min | Binary, vs best baseline |
|---|---:|---:|---:|---:|
| No prior | 13 / 3 / 35 (1.65) | 4 / 9 / 38 (1.74) | 3 / 3 / 9 (1.29) | 2 / 3 / 10 (1.35) |
| Theory signs, marginal weights | 15 / 8 / 28 (1.23) | 5 / 14 / 32 (1.30) | 7 / 4 / 4 (1.16) | 7 / 2 / 6 (1.21) |
| Theory signs, max weights | 20 / 6 / 25 (1.16) | 10 / 8 / 33 (1.22) | 12 / 1 / 2 (0.93) | 9 / 2 / 4 (0.97) |
| Theory signs, max weights, sign penalty on signed predictors only | 21 / 8 / 22 (1.05) | 9 / 8 / 34 (1.11) | 12 / 1 / 2 (0.92) | 9 / 3 / 3 (0.96) |
| True signs, marginal weights (oracle) | 32 / 9 / 10 (1.01) | 19 / 16 / 16 (1.07) | 7 / 8 / 0 (0.95) | 7 / 7 / 1 (0.99) |
| True signs, max weights (oracle) | 39 / 11 / 1 (0.92) | 30 / 13 / 8 (0.97) | 15 / 0 / 0 (0.89) | 14 / 0 / 1 (0.93) |

**Which fit had the lowest mean error at strong signal?**

- Gaussian designs: a baseline in 31 of 51, a theory-sign suni2D fit in 17, suni2D without a prior in 3.
- Binary designs: a theory-sign suni2D fit in 12 of 15, a baseline in 3.

At strong signal the theory-sign, max-weight 1-SE fit was in the best band in 94.9% of Gaussian replicates and 100% of binary ones; the baselines' 1-SE fits were in it in 53–79% (Gaussian) and 43–74% (binary).

**Data priors at strong signal** (Table D4s of the generated tables). At the CV minimum, the lasso prior was lower / within / higher than:

| Reference | Gaussian (51 designs) | Binary (15 designs) |
|---|---:|---:|
| suni2D without a prior, CV min | 14 / 18 / 19 (0.969) | 3 / 3 / 9 (1.031) |
| Lasso, CV min | 7 / 16 / 28 (1.030) | 1 / 4 / 10 (1.050) |
| Theory signs, max weights, 1-SE | 18 / 11 / 22 (0.887) | 0 / 3 / 12 (1.128) |

A data-prior fit had the lowest mean error of all practical fits in 2 of the 51 Gaussian designs and in none of the binary ones.

### D. The 22 datasets

| Dataset | Outcome | $n$ | $p$ | Signed predictors | Source |
|---|---|---:|---:|---:|---|
| Auto | Gaussian | 392 | 8 | 5 | ISLR2::Auto |
| BostonHousing2 | Gaussian | 506 | 12 | 10 | mlbench::BostonHousing2 |
| bwght | Gaussian | 1,191 | 8 | 5 | wooldridge::bwght |
| CASchools | Gaussian | 420 | 9 | 7 | AER::CASchools |
| ceosal2 | Gaussian | 177 | 8 | 4 | wooldridge::ceosal2 |
| Cigar | Gaussian | 1,380 | 6 | 3 | Ecdat::Cigar |
| Computers | Gaussian | 6,259 | 9 | 7 | Ecdat::Computers |
| CPS1985 | Gaussian | 534 | 15 | 8 | AER::CPS1985 |
| equity_premium_macro | Gaussian | 1,008 | 12 | 11 | forecastdom::rz2013 |
| equity_premium_macro_tech | Gaussian | 720 | 26 | 25 | forecastdom::rz2013 and nrtz2014 |
| GrowthData | Gaussian | 90 | 61 | 29 | hdm::GrowthData |
| HousePrices | Gaussian | 546 | 11 | 11 | AER::HousePrices |
| Journals | Gaussian | 180 | 5 | 4 | AER::Journals |
| pension401k | Gaussian | 9,915 | 11 | 6 | hdm::pension |
| prostate | Gaussian | 97 | 8 | 8 | faraway::prostate |
| smoke | Gaussian | 807 | 7 | 5 | wooldridge::smoke |
| winequality_red | Gaussian | 1,599 | 11 | 6 | UCI wine quality (red) |
| CreditCard | Binary | 1,319 | 9 | 6 | AER::CreditCard |
| HMDA | Binary | 2,380 | 13 | 10 | AER::HMDA |
| mroz | Binary | 753 | 13 | 6 | wooldridge::mroz |
| Pima | Binary | 532 | 7 | 7 | MASS::Pima.tr and Pima.te |
| SwissLabor | Binary | 872 | 7 | 7 | AER::SwissLabor |

### E. Reproduction

**Where the fits come from.**

- **suni2D fits** come from the original study runs:

  | Study | Directory |
  |---|---|
  | 1 | [linear_sign_rashomon](../linear_sign_rashomon/) |
  | 2 | [sign_prior_data/simulation](../../sign_prior_data/simulation/) |
  | 3 | [sign_prior_robustness](../sign_prior_robustness/) |
  | 4 | [sign_prior_data](../../sign_prior_data/) |

- **Data-prior fits** (Section 6) come from the formal run of [data_prior_weights](../data_prior_weights/README.md) (`task_*_formal.R`), on the data, folds and grids of every archived replicate.
- **Baseline fits.** The baseline panel ([sign_baseline_panel](../sign_baseline_panel/README.md)) refitted the four baselines on exactly the data and folds of every archived replicate. It returns each baseline at both rules, with its whole CV curve.
- **Software.** The panel ran on the Argon cluster with R 4.2.2, glmnet 5.2, uniLasso 2.11 and sulnet 0.4.2 (commit `3afdd73`). The data-prior run used sulnet 0.4.2 built from the working tree of 3 December 2026 (commit `3afdd73` plus the uncommitted data-prior changes), with the panel's other packages.

**Reproduction checks.** The panel's CV-minimum baseline fits reproduce the original studies' fits:

| Study | Compared | Largest absolute difference |
|---|---|---:|
| 1 | coefficients and RPEs, 4,320 replicates | $3\times10^{-14}$ |
| 3 | RPEs and CV losses, 800 replicates | $2\times10^{-15}$ |
| 2 | 234,600 test scores | $1.2\times10^{-5}$ (one score above $10^{-8}$; all sign counts identical) |
| 4 | 8,773 test losses | $10^{-11}$ (supports and violation counts identical) |

In the data-prior run, suni2D without a prior was refitted alongside and matches the archived fits: largest RPE difference 0 over 6,800 selections (Study 1) and 1,600 (Study 3), largest error difference $2\times10^{-14}$ over 26,400 (Study 2), and largest relative test-loss difference $10^{-14}$ over 4,400 (Study 4).

**Regenerating the tables and figures.** Every table and comparison in this note is generated by `inst/simulation/sign_baseline_panel/report_tables.R` into [report_tables.md](../sign_baseline_panel/results/report_tables.md) (about 35 seconds). The one exception is the OLS check of Section 5.3, which the snippet there reproduces. Table 21 also needs `inst/simulation/data_prior_weights/prior_scale_check.R`, which regenerates the Study 1 and Study 3 data and writes the weight check that report_tables.R reads.

The figures come from `plot_designed_ratios.R`, `plot_wrong_signs.R` and `plot_observed_signs.R` in this folder. Run all scripts from the package root.

**Earlier version.** The previous version of this note, which used matched and anchored cutoffs and oracle selections, is kept in [superseded/](superseded/).
