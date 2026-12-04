# Sign-prior datasets

Real datasets whose predictors have an expected sign from economic theory or
domain knowledge. On these data a sign prior (the `beta` argument of
`suni2D`) has a practical meaning. There are 17 regression and 5
classification datasets, mostly from economics and finance. All but one come
from CRAN packages, so `make_sign_data.R` rebuilds them exactly. The red wine
data are downloaded from the UCI repository.

This folder is separate from `inst/linear_true_data` and
`inst/binomial_true_data`. Adding files there would change the seeds of the
existing real-data splits, which are based on file order.

## Datasets and priors

`sign_priors.csv` lists every predictor with its prior sign (+1, -1, or 0 for
no prior) and a one-line reason. `datasets.csv` gives the source, reference
and package version.

| dataset | field | n | p | prior + / - / 0 | response |
|---|---|---|---|---|---|
| CASchools | education economics | 420 | 9 | 3 / 4 / 2 | district test score |
| HousePrices | real estate (hedonic) | 546 | 11 | 11 / 0 / 0 | log house price |
| Cigar | health economics (demand) | 1380 | 6 | 1 / 2 / 3 | log cigarette sales per person |
| CPS1985 | labor economics | 534 | 15 | 5 / 3 / 7 | log wage |
| BostonHousing2 | real estate / environmental | 506 | 12 | 4 / 6 / 2 | log median home value |
| Computers | industrial organization (hedonic) | 6259 | 9 | 6 / 1 / 2 | log PC price |
| ceosal2 | corporate finance | 177 | 8 | 4 / 0 / 4 | log CEO salary |
| pension401k | household finance | 9915 | 11 | 6 / 0 / 5 | net financial assets |
| smoke | health economics | 807 | 7 | 1 / 4 / 2 | cigarettes per day |
| bwght | health economics | 1191 | 8 | 4 / 1 / 3 | birth weight |
| Auto | automotive engineering | 392 | 8 | 1 / 4 / 3 | miles per gallon |
| Journals | economics of publishing | 180 | 5 | 3 / 1 / 1 | log library subscriptions |
| GrowthData | macroeconomics (growth) | 90 | 61 | 14 / 15 / 32 | GDP growth (Barro-Lee) |
| prostate | medicine | 97 | 8 | 8 / 0 / 0 | log PSA |
| winequality_red | food science | 1599 | 11 | 3 / 3 / 5 | sensory quality |
| equity_premium_macro | finance (asset pricing) | 1008 | 12 | 8 / 3 / 1 | next month's equity premium |
| equity_premium_macro_tech | finance (asset pricing) | 720 | 26 | 22 / 3 / 1 | next month's equity premium |
| HMDA (binary) | finance (mortgage lending) | 2380 | 13 | 9 / 1 / 3 | application denied |
| SwissLabor (binary) | labor economics | 872 | 7 | 3 / 4 / 0 | labour-force participation |
| mroz (binary) | labor economics | 753 | 13 | 2 / 4 / 7 | labour-force participation |
| CreditCard (binary) | consumer finance | 1319 | 9 | 3 / 3 / 3 | card application accepted |
| Pima (binary) | medicine | 532 | 7 | 7 / 0 / 0 | diabetes |

How the priors were set:

- A predictor gets a sign only when the textbook or the original paper gives
  an expected direction for its effect. Controls, demographic indicators and
  variables with contested effects get 0. Examples of 0: occupation and
  sector dummies in CPS1985, `afam` and `single` in HMDA, the male and female
  schooling splits in GrowthData, and `DE` in the equity data.
- One prior was changed after looking at the data. Computers `premium` (IBM
  or COMPAQ) was first +1 (brand premium). Its univariate and full-data OLS
  slopes are both strongly negative (t = -42), so it is 0 now.
- Some variables are dropped or redefined:
  - CPS1985 `age`: experience = age - education - 6 exactly.
  - Equity data `DE` and `TMS`: DE = DP - EP and TMS = LTY - TBL exactly.
    With TMS dropped, the LTY coefficient mixes a level effect (-) and a
    term-spread effect (+), so LTY gets 0.
  - BostonHousing2 `b`: a transform of the Black population share. The
    town, tract and coordinate columns are dropped too.
  - CreditCard `expenditure` and `share`: they are observed only after
    approval.
  - mroz: hours, wages, family income and the tax rate are dropped. They are
    observed only for women who work, or they include the wife's earnings.
- The equity data predict next month's log equity premium from this month's
  predictors. Like every other dataset, they use random 50-50 splits. This
  ignores the time order, which is acceptable for comparing methods but is
  not a forecasting exercise.

`sign_check.csv` compares each signed predictor's prior with the sign of its
full-data univariate slope and with its full-data OLS (or logistic) sign.

- **Univariate sign disagrees with the prior (18 predictors):**
  - BostonHousing2: `dis` and `rad`;
  - Cigar: `log_real_pimin`;
  - Computers: `multi`;
  - smoke: `age`;
  - SwissLabor: `age`, `education` and `oldkids`;
  - mroz: `expersq`;
  - GrowthData: 7 predictors;
  - one in each equity dataset.

  These are the textbook sign conflicts. Their full-data fit has the prior's
  sign in every case outside GrowthData and the equity data.
- **Full-data fit disagrees with the prior:**
  - Auto: `displacement`;
  - prostate: `age` and `lcp`;
  - pension401k: `educ`;
  - winequality_red: `citric_acid`;
  - HMDA: `hirat`;
  - Pima: `bp`;
  - GrowthData: 17 predictors (p = 61 with n = 90);
  - the equity data: 3 and 12 predictors (returns are nearly unpredictable).

  Most of these have |t| < 2. The clear exceptions:
  - Auto `displacement` (t = 3.1): collinear with the other engine variables
    (r up to 0.95).
  - pension401k `educ` (t = -2.8): conditional on income.
  - equity `SVAR` (t = -3.5 in 1951-2010): the risk-return sign does not
    hold at a monthly horizon.

A sign prior can only change suni2D where it disagrees with the univariate
sign. The tau penalty of plain suni2D already anchors every coefficient at
its univariate sign. So on datasets where the prior always agrees with the
univariate signs, `suni2D_sign` (below) gives exactly the plain suni2D fit.

## Real-data comparison

The comparison uses the design of the November 2026 real-data rerun
(`inst/true_data_argon`):

- 100 random 50-50 splits, seed `sum(utf8ToInt(name))`, with 10 shared CV
  folds. Classification splits and folds are stratified.
- The 11 methods of the rerun, at the CV minimum.
- Three additions:
  - `adalasso_uni_1se` (regression only): adalasso_uni at its own
    lambda.1se. This removes wrong signs by shrinkage alone.
  - `suni2D_sign`: sign information only. beta_j = s_j |m_j|, where m_j is
    the univariate correlation (classification: the standardized univariate
    logistic slope) and s_j is the prior sign, or sign(m_j) when the prior
    is 0. With prior.anchor = "median" and a prior on every predictor, the
    first-stage weights are the univariate ones (regression: exactly;
    classification: up to a common factor of about 0.95), so only the signs
    change. The prior is recomputed in every training fold.
    `cv_suni2D_foldprior()` does this. It reproduces `cv.suni2D` exactly
    when the prior is fixed.
  - `suni2D_sign_max`: the package interface, `beta` = the sign vector (0 =
    no prior) with prior.anchor = "max". Signed predictors also get the
    largest univariate weight, so this prior also says "these predictors
    matter".
- The three zeta_tau fits (plain, sign, sign-max) are also reported at the
  package's `cv.1se` choice (`@1se`).

For every model, the run records the number of nonzero coefficients whose
sign contradicts the prior ("violations").

### Results (run of 2026-11-29)

The run had 30,300 tasks, with sulnet 3afdd73 on Argon. All tables are in
`results/tables.md`: per-split values in `results/raw.csv`, means in
`results/summary.csv`. Errors below are relative to the lasso (regression:
MSE; classification: misclassification rate). "viol." is the mean number of
nonzero coefficients whose sign contradicts the prior.

- **At the CV minimum, the sign prior changes little.**
  - `suni2D_sign` is within 0.3% of plain suni2D on every dataset except
    GrowthData (+1.2%, SE 2.5%). On most regression datasets its fit is
    identical to plain suni2D's in 28-100% of the splits. The exceptions are
    Cigar and BostonHousing2 (0%) and smoke (4%), where a signed predictor's
    univariate sign almost always disagrees with the prior.
  - `suni2D_sign_max` is 0.1-1.8% better than plain suni2D on prostate
    (-1.7%, SE 0.5%), mroz (-1.8%, SE 0.4%), ceosal2, equity_premium_macro_tech
    and CreditCard.
- **The sign prior matters for the 1-SE model where theory and the
  univariate sign disagree.** Plain suni2D's `cv.1se` model is pulled
  toward the univariate signs, as uniLasso is, and loses accuracy there. With
  the sign prior, the 1-SE model keeps the theory sign and matches the lasso:

  | dataset | conflict | plain suni2D 1-SE | suni2D sign 1-SE | paired change (SE) |
  |---|---|---|---|---|
  | BostonHousing2 | `dis`, `rad` | 1.103 | 0.992 | -9.9% (0.5%) |
  | Cigar | `log_real_pimin` | 1.037 | 1.000 | -3.5% (0.1%) |
  | SwissLabor | `age`, `education`, `oldkids` | 1.033 | 0.997 | -3.3% (0.4%) |
  | smoke | `age` | 1.025 | 0.999 | -2.6% (0.1%) |

  uniLasso, which always keeps the univariate signs, loses about as much:
  1.120, 1.037, 1.036 and 1.029.
- **Sign violations.**
  - **At the CV minimum:**
    - Most methods violate the prior in up to about one coefficient on
      average. The largest counts are:
      - equity_premium_macro_tech: 1.3-1.5;
      - pension401k: 0.9-1.1 (`educ`, where the data contradict the prior);
      - GrowthData: 0.8-1.0;
      - Auto, prostate, winequality_red and smoke: 0.3-0.7.
    - The sign-only prior removes the violations that come from a sign
      conflict:
      - smoke: 0.37 to 0.03;
      - SwissLabor: 0.16 to 0;
      - GrowthData: 0.99 to 0.43;
      - equity_premium_macro_tech: 1.28 to 0.86.
  - **At `cv.1se`:**
    - Both sign fits have no violations on any dataset except GrowthData
      (0.16 and 0.09).
    - Plain suni2D's 1-SE model still has 0.26-0.70 violations on smoke,
      SwissLabor, GrowthData and the equity data.
- **`suni2D_sign_max` at `cv.1se` is the best suni2D variant on these
  data.** It is better than the lasso on 15 of the 22 datasets and equal on
  3. It is worse on the other 4, by at most 2.0% (pension401k 1.020,
  GrowthData 1.015). It has no theory-violating sign except 0.09 on
  GrowthData.
- **adalasso_uni's own 1-SE model also removes violations, by shrinkage.**
  It costs 2-19% accuracy on 14 of the 17 regression datasets. The
  exceptions are GrowthData (0.893) and the two equity datasets (0.986 and
  0.992), which are dominated by noise, so heavier shrinkage helps.
- **Failed fits:** binomial adalasso_uni on HMDA failed in 27 of 100 splits.
  On those splits glmnet returned an empty path ("convergence for 1th lambda
  value not reached"). This is the rerun's method, unchanged. Every other
  model ran on all 100 splits.

## Semi-synthetic simulation

The real data cannot show whether a method recovers the true signs.
`simulation/` adds a simulation that can (report: `simulation/README.md`):

- the real predictors of these 22 datasets;
- known coefficients built from each real response, in 3 truths (the full
  fit, a sparse fit, the fit with theory signs);
- a simulated response, at 2 signal levels, with 100 replicates.

Main results:

- suni2D with the true signs, at its 1-SE choice, has the lowest error in
  most designs and almost no wrong signs.
- With the theory signs, the 1-SE fit removes every violation where the
  theory is right. It costs accuracy where the theory is wrong on a real
  signal, or where predictors without a prior have wrong univariate signs.
  `sign.penalty = "prior"` fixes the second case.

## Files

- `make_sign_data.R`: builds `data/`, `sign_priors.csv` and `datasets.csv`
  from the CRAN data packages (and the UCI download).
- `prepare_sign_data.R`: writes `prepared_sign/<family>/<id>.rds` (x, y,
  splits and the prior aligned to the columns of x) and `sign_check.csv`.
- `sign_data_lib.R`: the sign-prior fits, `cv_suni2D_foldprior()`, and an
  evaluation that saves the coefficients and the violations.
- `run_sign_data.R`, `argon/runjob_sign_data.txt`: the claim-based driver
  and the SGE job (Argon `~/sulnet/sign_data`, sulnet 3afdd73).
- `assemble_sign_data.R`: writes `results/raw.csv`, `results/summary.csv`
  and `results/tables.md`.
