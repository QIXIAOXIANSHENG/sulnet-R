# Semi-synthetic simulation on the sign-prior datasets

Does suni2D with a sign prior predict better and recover more true signs
than the other methods on economics and finance data? This simulation
tests that on realistic data where the truth is known. It uses the real
predictor matrix of each of the 22 sign-prior datasets in `..`, a known
coefficient vector built from that dataset's real response, and a
simulated response.

## The three questions

**1. What did the earlier pilot use: my own coefficients or the real
data?** My own coefficients. The pilot (`inst/simulation/linear_sign_rashomon/semisynth`)
took only the correlation matrix of each real dataset. It drew Gaussian
predictors with that correlation and a simulated response from coefficients
I built:

- on the equity designs, the theory sign times U(0.25, 1) on the signed
  predictors (`prior_unif`);
- on BostonHousing2 and Computers, N(0, 1) on every predictor
  (`dense_norm`), with random signs, not theory signs.

The real-data run in `..` is the opposite: real predictors and real
response, but no known truth. So it can score prediction error, but not
sign recovery. This simulation sits in between:

- the predictors are the real rows, not simulated Gaussians;
- the coefficients come from a fit to the real response;
- only the response is simulated.

**2. Does "the sign penalty has limits" include the true-sign prior?** No.
It applies to plain suni2D, whose sign penalty pulls every coefficient
toward its univariate sign. Where the univariate sign is wrong, the penalty
pushes toward the wrong sign, or zeroes the coefficient. The true-sign prior
had 0 wrong signs in all 16 pilot designs and a lower error than
adalasso_uni in each. It does nearly as well here (below). A theory prior
sits between the two: it is right only on the predictors it covers, and
only where the theory is right.

**3. On the real datasets, does suni2D with the true-sign prior predict
better and recover more true signs?** On the real data the true signs are
unknown, so this simulation supplies them. With the true signs, yes, on
both counts. With the theory signs you would actually use, partly.

- **True signs (oracle).** Take suni2D with the true signs (max anchor) at
  the package's 1-SE choice:
  - **Best error:** it has the lowest mean test error of all the fits (up
    to 21) in 60 of the 132 designs. The next best fit (theory signs, max anchor, 1-SE)
    is best in 14.
  - **Paired comparisons:**
    - against the lasso: lower error in 24-25 of the 34 regression designs
      of each truth and higher in at most 1; lower in 9-10 of the 10
      classification designs;
    - against adalasso_uni: lower in 22-25 of 34 and higher in at most 1;
      lower in 8-10 of 10.
  - **Size of the gain:** about 4-18% less excess error than the lasso
    (geometric means 0.82-0.96 by family, truth and signal level). Its
    worst design is 1.14 times the lasso: the equity_premium_macro sparse
    truth, which has a single weak signal.
  - **Signs:** it estimates essentially no wrong signs, 0.00-0.03 per
    replicate. The lasso has 0.26-0.63 and adalasso_uni 0.24-0.62, except
    in the classification sparse truths, where every method has almost
    none. It does not get there by dropping signals: its number of signals
    at 0 is within about 0.4 per replicate of the lasso's.
  - **Absolute size:** the prediction gain is small. These datasets have
    many more rows than predictors, so every method is close to the truth.
    For regression, the median gain is 0.24% of the total test MSE. The
    gain in signs is the large one.
- **Theory signs.** A theory prior is right only on the predictors it covers
  and only where the theory holds.
  - **At the CV minimum:** the theory prior (max anchor) is about as
    accurate as the lasso (geometric means 0.98-1.03 in the dense truths,
    0.88-0.97 in the sparse ones). In the dense truths it has fewer wrong
    signs than the lasso in about half the regression designs (17-18 of
    34) and in 17 of the 20 classification designs.
  - **At 1-SE:** it removes every violation of the prior where the prior is
    right: 0.00-0.01 per replicate, against 0.07-0.22 for the lasso and
    adalasso_uni. It is the most accurate fit apart from the oracles in 38
    of the 132 designs; the lasso is in 22.
  - **Where the 1-SE fit costs accuracy:**
    - **A predictor without a prior whose univariate sign is wrong.** The
      default sign penalty still anchors it at its univariate sign.
      pension401k reaches 8.5 times the lasso's excess error, though that
      is only 2% of the noise variance. Restricting tau to the signed
      predictors (`sign.penalty = "prior"`) fixes this: pension401k drops to
      0.98.
    - **A wrong theory sign on a real signal.** The 1-SE fit enforces it,
      which mostly zeroes the coefficient. This is costly at strong signal.
      With tau restricted to the signed predictors, which removes the
      first problem, the fit-truth costs are:

      | dataset | error / lasso |
      |---|---|
      | Auto | 2.5 |
      | pension401k (`educ`) | 2.1 |
      | equity_premium_macro | 1.67 |
      | prostate | 1.27 |

      The equity_premium_macro_tech sparse truth reaches 2.0.
- **Plain suni2D** (anchored at the univariate signs) is the weakest suni2D
  fit at 1-SE. In geometric mean it is 1.2-2.0 times the lasso's excess
  error in regression and 1.3-1.5 in the dense classification truths. It
  reaches 4.6-6.8 on Cigar and 2.4-6.8 on Computers, where one predictor's
  univariate sign is wrong. This is the limit in question 2.

**What to take from this.** A sign prior is worth most at the 1-SE
choice. The 1-SE rule then moves toward the sign-constrained fit instead
of shrinking further. Every gain depends on the prior being right:

- A sign you are sure of improves both error and signs.
- A predictor you have no view on is safer with no sign penalty at all
  (`sign.penalty = "prior"`) than with the univariate anchor.
- A wrong theory sign on a real effect costs accuracy at 1-SE, but not
  at the CV minimum.

## Design

### Data and truths

The 22 datasets and their theory priors are those of `..`: 17 regression
and 5 classification datasets. Each dataset gives 3 truths. Coefficients
are on the original predictor scale.

| truth | coefficients | where the theory prior is wrong |
|---|---|---|
| `fit` | the full-data fit to the real response: OLS (ridge with CV lambda.min when n < 3p, i.e. GrowthData); classification: logistic regression (ridge logistic if it does not converge, i.e. CreditCard). Dense. | wherever the data disagree with theory: equity_premium_macro_tech 12, GrowthData 7, equity_premium_macro 3, prostate 2, and 1 each on Auto, pension401k, winequality_red, HMDA and Pima |
| `sparse` | the lasso's lambda.1se support (10-fold cv.glmnet), refitted by OLS / logistic regression | GrowthData 8, Auto 1, equity_premium_macro_tech 1 |
| `theory` | the `fit` magnitudes with the theory sign on every signed predictor, rescaled so var(x beta) equals the fit's | nowhere (right by construction) |

Each truth has 2 signal levels:

- `real`: the noise of the fit (regression: sigma = the fit's residual SD);
- `strong`: regression sigma / 2; classification slopes doubled.

Regression intercepts make the mean of mu equal the mean of y.
Classification intercepts keep the observed prevalence.

That gives 132 designs, each run for 100 replicates (13,200 tasks).
`results/sim_designs.csv` lists every design, with its:

- number of signals;
- number of signals whose theory sign is wrong (`prior_wrong`);
- number of signals whose correlation with the true linear predictor has the
  other sign (`univariate_wrong`: the population sign conflicts that pull
  plain suni2D the wrong way);
- signal R^2.

Population sign conflicts are common in the dense truths: BostonHousing2 4,
mroz 4, SwissLabor 3, pension401k 3, equity_premium_macro 3,
equity_premium_macro_tech 12 (fit) and GrowthData 19.

### One replicate

- A random half of the real rows is the training set. The response is
  simulated on it: regression mu + sigma N(0, 1); classification
  Bernoulli(plogis(eta)).
- Every method is fitted with the same 10 CV folds (stratified for
  classification).
- Predictions on the other half are scored against the true mean, so the
  test error has no noise:
  - regression: relative prediction error, RPE = mean((yhat - mu)^2) /
    sigma^2, the excess over the irreducible error (0 is perfect);
  - classification: excess deviance over the true model, 2 mean KL(p, phat);
    excess misclassification over the Bayes rule is also saved (`err2`).
- The sign of every fitted coefficient is compared with the truth:
  - wrong signs: signals estimated with the opposite sign;
  - signals at 0: signals estimated as 0;
  - violations: predictors with a theory prior estimated with the other
    sign.

### Methods

| row | what it is |
|---|---|
| lasso, lasso 1-SE | cv.glmnet at lambda.min and lambda.1se |
| adalasso_uni, adalasso_uni 1-SE | the rerun's adaptive lasso with univariate weights; 1-SE = its own lambda.1se (regression only) |
| adalasso_lasso, uniLasso | as in the real-data rerun |
| suni2D | zeta_tau, standardize = FALSE, sign anchor = univariate signs |
| suni2D std | the same with standardize = TRUE |
| suni2D + theory signs | sign information only: beta_j = s_j abs(m_j), with m_j = cor(x_j, y) (classification: the standardized univariate logistic slope) and s_j the theory sign, or the univariate sign where there is no prior (prior.anchor = "median"). The weights are the univariate ones; only the sign anchors change. The prior is recomputed in every training fold. |
| suni2D + theory signs (max) | the package interface: `beta` = the theory sign vector, 0 = no prior, prior.anchor = "max". Signed predictors also get the largest univariate weight, so the prior also says "these predictors matter". |
| suni2D + true signs, + true signs (max) | the same two fits with the true signs as the prior (an oracle) |
| ... (max, tau on signed only) | supplementary run: the (max) fit with `sign.penalty = "prior"`, so tau acts only on predictors that have a supplied sign. Predictors without one keep their univariate weight and only the L1 penalty. |

Every suni2D fit is reported at two points:

- the CV minimum;
- the package's `cv.1se` choice, labeled "1-SE" in the tables.

On the zeta-tau grid, `cv.1se` picks the cell closest to the sign-constrained
fit among the cells within one SE of the minimum, with zeta at least the
minimum's. It moves toward the sign constraint, not toward more shrinkage.
The lasso's and adalasso_uni's 1-SE choices add shrinkage instead. The pilot
used the sign-Rashomon study's anchored 1-SE rule; this run uses the
package's `cv.1se`.

Two details of the true-sign oracle:

- In the dense truths (`fit`, `theory`) every predictor is a signal. So
  "true signs (max)" gives every predictor the same weight, and is the lasso
  with the true signs enforced by tau.
- In the sparse truth the nulls have true sign 0:
  - "true signs (max)" gives the signals the largest weight and leaves the
    nulls at their univariate weight. It is told which predictors are
    signals, not only their signs.
  - "true signs" (median anchor) is told only the signs of the signals.

## Results

The run had 132 designs x 100 replicates. The supplementary run added the
two "tau on signed only" fits on the same simulated data. Both used sulnet
3afdd73 on Argon. No task was lost.

How to read the tables:

- "Error" is a model's mean test error divided by the lasso's on the same
  design. It is a ratio of excess errors (RPE, or excess deviance), so 0.90
  means 10% less excess error than the lasso, not 10% less test MSE (see
  Caveats).
- Pooled rows are geometric means over datasets.
- Wrong signs are means per replicate.

The full tables are in `results/sim_tables.md`, including the strong-signal
columns, the sd-weighted share of wrong signs and the paired tests.

### 1. Pooled over datasets (real signal level)

"error (wrong signs)":

| model | reg. theory | reg. fit | reg. sparse | class. theory | class. fit | class. sparse |
|---|---|---|---|---|---|---|
| lasso | 1.000 (0.51) | 1.000 (0.63) | 1.000 (0.26) | 1.000 (0.51) | 1.000 (0.56) | 1.000 (0.02) |
| adalasso_uni | 1.022 (0.50) | 1.054 (0.62) | 0.995 (0.24) | 1.105 (0.48) | 1.095 (0.54) | 1.051 (0.02) |
| adalasso_lasso | 1.088 (0.25) | 1.088 (0.30) | 1.013 (0.08) | 1.134 (0.19) | 1.155 (0.21) | 1.065 (0.01) |
| uniLasso | 1.483 (0.20) | 1.549 (0.33) | 1.226 (0.20) | 1.329 (0.22) | 1.324 (0.32) | 1.014 (0.00) |
| suni2D | 1.048 (0.46) | 1.063 (0.59) | 0.999 (0.26) | 1.087 (0.35) | 1.079 (0.46) | 1.048 (0.02) |
| suni2D 1-SE | 1.449 (0.30) | 1.484 (0.41) | 1.188 (0.20) | 1.323 (0.31) | 1.314 (0.44) | 1.035 (0.00) |
| theory signs (max) | 0.995 (0.33) | 1.009 (0.50) | 0.974 (0.26) | 0.980 (0.17) | 0.987 (0.29) | 0.914 (0.01) |
| theory signs (max), 1-SE | 1.090 (0.17) | 1.138 (0.37) | 0.935 (0.23) | 0.968 (0.13) | 0.972 (0.23) | 0.880 (0.00) |
| theory signs (max, tau on signed only), 1-SE | 0.964 (0.22) | 1.009 (0.40) | 0.949 (0.24) | 0.957 (0.15) | 0.964 (0.25) | 0.861 (0.00) |
| true signs, 1-SE | 0.969 (0.00) | 0.976 (0.00) | 0.952 (0.01) | 0.988 (0.00) | 0.988 (0.00) | 0.966 (0.00) |
| true signs (max) | 0.963 (0.15) | 0.945 (0.14) | 0.922 (0.09) | 0.952 (0.07) | 0.948 (0.07) | 0.879 (0.01) |
| true signs (max), 1-SE | **0.921 (0.00)** | **0.915 (0.00)** | **0.891 (0.02)** | **0.931 (0.00)** | **0.931 (0.00)** | **0.851 (0.00)** |

At the strong signal level (error only):

| model | reg. theory | reg. fit | reg. sparse | class. theory | class. fit | class. sparse |
|---|---|---|---|---|---|---|
| true signs (max), 1-SE | 0.955 | 0.951 | 0.861 | 0.931 | 0.927 | 0.821 |
| theory signs (max), 1-SE | 1.191 | 1.395 | 0.942 | 0.994 | 0.994 | 0.816 |
| ... tau on signed only, 1-SE | 1.002 | 1.209 | 0.962 | 0.979 | 0.977 | 0.821 |

In regression the theory-prior rows lose more at strong signal. A wrong
or missing sign then costs more relative to the lasso's small excess
error. In the classification sparse truth the theory prior ties the
oracle.

Paired over replicates (same simulated data), per design (dataset x signal
level):

| comparison | regression (34 designs per truth) | classification (10 per truth) |
|---|---|---|
| true (max) 1-SE vs lasso: error lower / same / higher | theory 24/10/0, fit 25/9/0, sparse 24/9/1 | 10/0/0, 9/1/0, 10/0/0 |
| ... wrong signs fewer / same / more | 28/6/0, 28/6/0, 10/24/0 | 10/0/0, 10/0/0, 1/9/0 |
| true (max) 1-SE vs adalasso_uni: error | 25/8/1, 24/10/0, 22/12/0 | 10/0/0, 8/2/0, 8/2/0 |
| true signs 1-SE vs plain suni2D 1-SE: error | 21/13/0, 25/9/0, 10/23/1 | 8/2/0, 8/2/0, 3/7/0 |
| theory (max) 1-SE vs lasso: error | 11/13/10, 9/8/17, 21/9/4 | 5/4/1, 3/6/1, 9/1/0 |
| ... wrong signs | 25/8/1, 25/8/1, 7/27/0 | 10/0/0, 9/1/0, 1/9/0 |
| theory (tau on signed only) 1-SE vs lasso: error | 8/23/3, 6/15/13, 20/9/5 | 6/4/0, 4/5/1, 10/0/0 |
| ... vs theory (max) 1-SE: error | 9/18/7, 9/17/8, 1/24/9 | 2/8/0, 2/8/0, 0/10/0 |

"Lower" and "higher" mean a mean difference of more than 2 paired standard
errors.

Two parts of the true-sign gain:

- **The 1-SE choice.** It improves on the same fit at the CV minimum in
  18-21 of the 34 regression designs per truth and is never worse. With a
  correct prior, moving toward the sign-constrained fit removes variance
  without adding bias.
- **The weights.** The max anchor gives every signed predictor the same
  weight. The median anchor ("true signs, 1-SE") keeps the univariate
  weights and only changes the signs. Pooled, the max anchor is better in
  every column.

### 2. Where the theory prior is right (theory truth)

Wrong signs per replicate on the predictors that have a prior, i.e.
violations of a correct prior:

| model | reg. real | reg. strong | class. real | class. strong |
|---|---|---|---|---|
| lasso | 0.21 | 0.17 | 0.13 | 0.07 |
| adalasso_uni | 0.22 | 0.18 | 0.18 | 0.10 |
| suni2D 1-SE | 0.10 | 0.07 | 0.09 | 0.03 |
| theory signs (max) | 0.13 | 0.11 | 0.04 | 0.02 |
| theory signs, 1-SE (either anchor, either tau scope) | 0.00-0.01 | 0.00-0.01 | 0.00 | 0.00 |
| true signs (max), 1-SE | 0.00 | 0.00 | 0.00 | 0.00 |

At 1-SE, the theory prior's remaining wrong signs are on predictors without
a prior. In regression, 0.16 of the 0.17 wrong signs per replicate of
theory (max) 1-SE are there. The lasso has 0.30 wrong signs there and 0.21
on the signed predictors.

Per dataset, real signal level. Each cell is error / lasso (wrong signs);
the lasso column gives its absolute error.

| dataset | signed / p | univ. wrong | lasso | adalasso_uni | suni2D 1-SE | theory (max) | theory (max) 1-SE | theory, tau signed only, 1-SE | true (max) 1-SE |
|---|---|---|---|---|---|---|---|---|---|
| Auto | 5/8 | 0 | 0.0509 (0.20) | 1.04 (0.26) | 0.94 (0.00) | 0.99 (0.10) | 0.95 (0.00) | 1.01 (0.15) | 0.91 (0.00) |
| BostonHousing2 | 10/12 | 4 | 0.062 (0.77) | 0.99 (0.73) | 2.44 (0.30) | 0.96 (0.58) | 0.94 (0.56) | 0.98 (0.53) | 0.90 (0.00) |
| bwght | 5/8 | 1 | 0.014 (0.26) | 1.03 (0.20) | 1.04 (0.17) | 0.94 (0.14) | 0.93 (0.10) | 0.92 (0.12) | 0.94 (0.00) |
| CASchools | 7/9 | 1 | 0.0461 (0.44) | 1.07 (0.39) | 0.98 (0.22) | 1.02 (0.21) | 0.98 (0.14) | 1.02 (0.14) | 0.92 (0.00) |
| ceosal2 | 4/8 | 1 | 0.107 (0.50) | 1.16 (0.64) | 1.21 (0.31) | 1.12 (0.53) | 1.14 (0.28) | 1.06 (0.45) | 0.86 (0.00) |
| Cigar | 3/6 | 1 | 0.0096 (0.00) | 1.00 (0.00) | 4.80 (0.00) | 1.00 (0.00) | 1.00 (0.00) | 1.00 (0.00) | 1.00 (0.00) |
| Computers | 7/9 | 1 | 0.00324 (0.00) | 1.04 (0.00) | 2.43 (0.00) | 1.01 (0.00) | 1.01 (0.00) | 1.01 (0.00) | 1.00 (0.00) |
| CPS1985 | 8/15 | 2 | 0.0639 (0.94) | 1.03 (0.87) | 1.00 (0.70) | 1.00 (0.51) | 0.98 (0.39) | 0.99 (0.44) | 0.89 (0.00) |
| equity_premium_macro | 11/12 | 2 | 0.0129 (0.76) | 0.96 (0.62) | 0.92 (0.40) | 0.98 (0.48) | 0.82 (0.05) | 0.82 (0.05) | 0.81 (0.00) |
| equity_premium_macro_tech | 25/26 | 4 | 0.025 (0.86) | 1.03 (0.90) | 1.10 (0.58) | 1.00 (0.35) | 0.95 (0.05) | 0.96 (0.07) | 0.94 (0.00) |
| GrowthData | 29/61 | 17 | 0.311 (1.56) | 0.86 (1.11) | 0.99 (0.89) | 0.98 (0.98) | 0.87 (0.42) | 0.85 (0.54) | 0.97 (0.04) |
| HousePrices | 11/11 | 0 | 0.0442 (0.02) | 1.02 (0.08) | 1.02 (0.00) | 0.99 (0.00) | 0.99 (0.00) | 0.99 (0.00) | 0.99 (0.00) |
| Journals | 4/5 | 1 | 0.0733 (0.20) | 1.00 (0.21) | 0.89 (0.15) | 0.95 (0.09) | 0.91 (0.06) | 0.95 (0.06) | 0.94 (0.00) |
| pension401k | 6/11 | 2 | 0.00231 (0.52) | 1.03 (0.76) | 8.47 (0.36) | 1.03 (0.75) | 8.50 (0.40) | 0.98 (0.53) | 0.90 (0.00) |
| prostate | 8/8 | 0 | 0.189 (0.20) | 1.09 (0.29) | 0.99 (0.01) | 0.96 (0.14) | 0.91 (0.00) | 0.91 (0.00) | 0.91 (0.00) |
| smoke | 5/7 | 2 | 0.0229 (0.99) | 1.00 (0.88) | 2.00 (0.84) | 0.92 (0.41) | 0.92 (0.37) | 0.92 (0.40) | 0.84 (0.00) |
| winequality_red | 6/11 | 1 | 0.0153 (0.41) | 1.06 (0.58) | 1.08 (0.15) | 1.07 (0.37) | 1.09 (0.11) | 1.05 (0.32) | 0.95 (0.00) |
| CreditCard | 6/9 | 1 | 0.0156 (0.51) | 1.12 (0.66) | 1.18 (0.34) | 1.03 (0.29) | 1.04 (0.28) | 1.02 (0.30) | 0.94 (0.00) |
| HMDA | 10/13 | 1 | 0.0126 (0.47) | 1.23 (0.59) | 1.20 (0.24) | 1.04 (0.19) | 1.02 (0.14) | 1.01 (0.15) | 0.95 (0.00) |
| mroz | 6/13 | 4 | 0.0398 (1.19) | 0.96 (0.73) | 1.26 (0.60) | 0.89 (0.29) | 0.88 (0.21) | 0.87 (0.30) | 0.87 (0.00) |
| Pima | 7/7 | 0 | 0.0295 (0.16) | 1.07 (0.16) | 0.97 (0.00) | 0.97 (0.10) | 0.91 (0.00) | 0.91 (0.00) | 0.91 (0.00) |
| SwissLabor | 7/7 | 3 | 0.0189 (0.23) | 1.16 (0.28) | 2.32 (0.39) | 0.98 (0.00) | 0.98 (0.00) | 0.98 (0.00) | 0.98 (0.00) |

The last five rows are classification. "univ. wrong" counts the signals
whose univariate sign is wrong.

- **The economics and finance designs this study was after.** On
  equity_premium_macro, the theory prior at 1-SE is 18% better than the
  lasso and cuts wrong signs from 0.76 to 0.05, nearly matching the oracle.
  On equity_premium_macro_tech, mroz, smoke and Pima it is 5-12% better,
  with less than half of the lasso's wrong signs. On CPS1985 it is 2%
  better, with 0.39 wrong signs against 0.94.
- **Plain suni2D 1-SE fails where a predictor's univariate sign is
  wrong** (Cigar, Computers, BostonHousing2, SwissLabor, smoke, pension401k).
  The theory prior repairs every one of these except pension401k.
- **pension401k:** 5 of its 11 predictors have no prior, and 2 signals
  have wrong univariate signs. Under the default `sign.penalty = "all"`,
  the predictors without a prior are anchored at their univariate signs.
  The 1-SE fit costs 8.5 times the lasso's (very small) excess error. With
  tau on the signed predictors only, it is 0.98, so the cost came from the
  unsigned predictors. ceosal2 (4 of 8 unsigned) and
  winequality_red (5 of 11) improve the same way at strong signal: 1.92 to
  1.09 and 1.45 to 1.03.
- **The restricted tau gives some of this back elsewhere.** The unsigned
  predictors' wrong signs are no longer suppressed (e.g. BostonHousing2:
  0.56 to 0.53 wrong signs but 0.94 to 0.98 in error). Paired, it beats the
  default in 9 regression theory-truth designs and loses in 7. In the
  sparse truths it is worse more often: better in 1 design, worse in 9.

### 3. Where the theory prior is wrong (fit and sparse truths)

The fit truth signs every predictor the way the data do, so theory signs
are wrong on 1-12 signals in 9 datasets. The sparse truth has wrong theory
signs only on GrowthData (8), Auto and equity_premium_macro_tech (1 each).

Coefficients whose theory sign is wrong, per dataset (summed over the fit
and sparse truths and both levels): the number estimated with the true
sign and with the theory's wrong sign.

| model | true sign | wrong (theory) sign |
|---|---|---|
| lasso | 1.60 | 0.37 |
| adalasso_uni | 1.68 | 0.35 |
| suni2D 1-SE | 0.67 | 0.27 |
| theory signs (max) | 1.47 | 0.54 |
| theory signs (max), 1-SE | 0.33 | 0.49 |
| theory signs (max, tau on signed only), 1-SE | 0.23 | 0.48 |

At 1-SE the theory prior does not flip these coefficients to the wrong
sign much more often than the lasso does (0.49 against 0.37). It drops
them instead, keeping the true sign on only 0.23-0.33 against 1.60. That
costs accuracy when the dropped coefficient is a real effect. Per dataset
(fit truth, real level):

| dataset | prior wrong | lasso | theory (max) | theory (max) 1-SE | theory, tau signed only, 1-SE | true (max) 1-SE |
|---|---|---|---|---|---|---|
| Auto | 1 | 0.054 (0.28) | 1.02 (0.18) | 1.22 (0.01) | 1.30 (0.27) | 0.91 (0.00) |
| equity_premium_macro | 3 | 0.0279 (0.79) | 0.97 (0.60) | 0.91 (0.33) | 0.93 (0.31) | 0.86 (0.00) |
| equity_premium_macro_tech | 12 | 0.0691 (1.99) | 0.99 (1.79) | 1.03 (1.53) | 1.04 (1.55) | 0.89 (0.00) |
| GrowthData | 7 | 0.407 (1.30) | 1.29 (1.28) | 1.14 (0.74) | 1.10 (0.82) | 1.03 (0.00) |
| pension401k | 1 | 0.00241 (0.68) | 1.03 (0.88) | 8.98 (0.81) | 1.23 (0.61) | 0.89 (0.00) |
| prostate | 2 | 0.218 (0.57) | 0.97 (0.44) | 0.87 (0.30) | 0.87 (0.30) | 0.87 (0.01) |
| winequality_red | 1 | 0.0157 (0.59) | 1.10 (0.45) | 1.13 (0.30) | 1.06 (0.59) | 0.93 (0.00) |
| HMDA | 1 | 0.0122 (0.70) | 1.00 (0.49) | 0.98 (0.45) | 0.99 (0.45) | 0.94 (0.00) |
| Pima | 1 | 0.032 (0.30) | 0.97 (0.28) | 0.92 (0.23) | 0.92 (0.23) | 0.93 (0.00) |

At strong signal these costs grow: theory (max, tau on signed only) 1-SE
reaches Auto 2.5, pension401k 2.1, equity_premium_macro 1.67 and
prostate 1.27. At the CV minimum, the theory prior stays within 3% of the
lasso on these datasets at both levels. The exceptions are GrowthData
(1.10-1.29) and winequality_red (1.07-1.10). On prostate, HMDA, Pima and
equity_premium_macro, the 1-SE fit still beats the lasso at real signal
despite the wrong theory signs.

The sparse truths favor the theory prior. The max anchor tells the fit
which predictors matter, and the theory is rarely wrong there. Theory
(max) 1-SE is 0.935 (regression) and 0.880 (classification) of the lasso,
and better in 21 of 34 and 9 of 10 designs.

`results/sim_tables_by_dataset.md` has every design and model, and
`results/sim_by_design.csv` the means with the absolute errors.

## Caveats

- **The error ratios are ratios of excess error.**
  - Most of these datasets have many more rows than predictors, so the
    lasso's excess error is small. For example, it is 0.0024 sigma^2 on
    pension401k and 0.003 on Computers.
  - Ratios therefore magnify differences. pension401k's 8.5 is an excess
    error of 0.02 sigma^2, i.e. 2% of the test MSE.
  - In total test MSE, the true-sign 1-SE fit's median gain over the lasso
    is 0.24% (regression designs).
  - `results/sim_by_design.csv` has the absolute errors (`err`,
    `lasso_err`).
- **Monte Carlo noise.**
  - On the 13 datasets where the data agree with every theory sign, the fit
    and theory truths are the same coefficient vector with different random
    replicates. Their difference shows the noise in a single dataset's
    ratio: up to about 0.1.
  - For example, theory (max) 1-SE is 1.10 on the Cigar fit truth and 1.00
    on its theory truth, and 1.14 against 1.04 on CreditCard.
  - Use the paired counts and pooled rows rather than single cells.
- **The dense truths count tiny coefficients as signals.** Every OLS or
  logistic coefficient is a signal, however small. Most wrong signs are on
  such coefficients: pooled over datasets, the sd-weighted share of wrong
  signs is at most 1.8% (`results/sim_tables.md`).
- **The true-sign oracle knows more than a practitioner would.**
  - It knows the sign of every predictor, including those nobody has a
    theory about.
  - In the sparse truths, the max variant also knows which predictors are
    signals.
  - It is an upper bound on what a sign prior can do.
- **The theory truth** puts theory signs on the fit's magnitudes. Where
  predictors are collinear, flipping a sign changes x beta a lot. The
  signal variance is rescaled to the fit's, so the SNR stays that of the
  real data.
- **The 1-SE rule.** The suni2D 1-SE rows use the package's `cv.1se`. The
  pilot used the sign-Rashomon study's anchored 1-SE rule.
- **Classification has only 5 datasets.** Excess misclassification is
  saved (`err2` in `results/sim_by_design.csv`) but not tabulated.
- **Failed fits:**
  - Classification adalasso_uni failed on HMDA in 2-29 of the 100
    replicates of each design: 29 (fit, real), 29 (sparse, real), 24
    (theory, real) and 2-8 at strong signal. adalasso_lasso failed once.
  - This is the same glmnet "empty path" failure as in the real-data run.
  - Means use the replicates that ran. Every other fit ran on every
    replicate.
- **GrowthData has more predictors than training rows** (45 training rows,
  61 predictors). Its sparse truth has 46 signals, so its lasso RPE is 3.7
  and every method is far from the truth there.

## Files

- `make_sim_designs.R`: builds the 132 designs from `prepared_sign/`
  (`results/sim_designs.rds`, `results/sim_designs.csv`).
- `sim_lib.R`: one replicate (`sim_rep`), the methods and the scoring.
- `run_sim.R`: the claim-based driver. A 7th argument `sp` runs only the
  supplementary sign.penalty = "prior" variants, into their own folder.
- `argon/runjob_sim.txt`, `argon/runjob_sim_sp.txt`: the SGE jobs (Argon
  `~/sulnet/sign_data`, sulnet 3afdd73, R 4.2.2).
- `summarize_sim.R`: the tables. Usage:

  ```sh
  Rscript inst/sign_prior_data/simulation/summarize_sim.R results/sim_designs.rds \
    results/sim_reps,results/sim_reps_sp results/sim_summary
  ```

- `results/`:
  - `sim_tables.md`: pooled tables, violations, paired comparisons;
  - `sim_tables_by_dataset.md`: every design and model;
  - `sim_by_design.csv`: means per design and model;
  - `sim_paired.csv`;
  - `sim_replicates.csv.gz`: one row per design, replicate and model
    (254,600 rows);
  - `sim_designs.csv`.
- The per-replicate `.rds` files stay on Argon (`results/sim_reps`,
  `results/sim_reps_sp`).
