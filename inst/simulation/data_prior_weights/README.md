# Data-derived prior weights for suni2D

suni2D weighs each predictor by a first-stage coefficient $\beta_j$. Without a prior these are the univariate slopes. With a prior they are user-supplied (theory) coefficients rescaled by `prior.anchor`. This study adds a third source: the coefficients of a cross-validated multivariate fit of y on X. The fit can be a lasso, an elastic net, a relaxed lasso or a ridge. The study asks four questions:

1. Do such priors help suni2D?
2. Which `prior.anchor` and `sign.penalty` suit them?
3. Should the first stage standardize the predictors?
4. Which other ways of building the weights are worth having?

It reuses the data, the folds and the archived baselines of the [sign-prior report](../paper_notes/linear_sign_rashomon.md) (Studies 1, 2 and 4), with 30 replicates per setting.

**Short answer.**
- At the CV minimum a lasso prior is about as good as the univariate default. It is 6% better in Study 1, neutral on the Gaussian designs of Study 2, 5% worse on its binary designs, and within 1% on real outcomes.
- Relaxed lasso and elastic net priors tie with the lasso.
- A ridge prior is no better, and on the raw scale it can be numerically degenerate.
- Excluding the predictors the lasso drops, or tuning the first stage at `lambda.1se`, makes things worse.
- When theory signs exist, the sign-only theory prior beats every data prior, including theory signs with data magnitudes.
- The package keeps the univariate default. It offers the data priors through `beta = "lasso"` etc., with defaults chosen from these results (below).
- The [formal run](#formal-run) on every replicate, with the final defaults, confirms this. The data priors gained only in Study 1, where the univariate fallback hands back signals the lasso dropped.

## Package changes

All changes are in the working tree, not yet committed.

### New interface

```r
suni2D(x, y, beta = "lasso" | "enet" | "relaxed" | "ridge",
       prior.anchor = <type-dependent default>, prior.control = list(...))
cv.suni2D(x, y, beta = "lasso", ...)   # same arguments
```

| `beta` | First stage, tuned by K-fold CV over its own path |
|---|---|
| `"lasso"` | `cv.sulnet` with penalty factors `pf1`. Binary outcomes use the package's existing gcdnet logistic lasso solver (`loglassoNET`), now reachable as `sulnet(family = "binomial")`. |
| `"enet"` | The lasso plus a fixed quadratic penalty $(\lambda_2/2)\sum_j b_j^2$. $\lambda_2$ stays fixed along the $\lambda$ path (gcdnet convention). |
| `"relaxed"` | The lasso's support refitted without penalty (`lm.fit` / `glm.fit`). If the logistic refit separates or fails to converge, the lasso coefficients are kept. |
| `"ridge"` | Closed form through the SVD (Gaussian) or Newton's method (binary), with penalty factors `pf2`. The path has at least 100 values, from 100× the largest curvature eigenvalue down to 1e-4× the smallest column variance. |

All first stages use `intercept`. Excluded and constant predictors get no prior. The coefficients are passed on as raw priors, so `prior.scale` is ignored.

| `prior.control` element | Default | Meaning |
|---|---|---|
| `nfolds`, `foldid` | 10, random | Folds of the first-stage CV. `cv.suni2D` passes its own folds. In each training fold it refits the first stage, using the remaining outer folds as the inner CV folds, so the CV loss is honest. |
| `s` | `"lambda.min"` | Or `"lambda.1se"`. |
| `standardize` | `NULL`: `TRUE` for the ridge, suni2D's `standardize` for the others | Whether the first stage standardizes the predictors. |
| `lambda2` | 0.01 | Elastic net only. It is relative to the median column variance on the solver's scale (a quarter of it for binary outcomes), so it does not depend on the scale of x. In Study 1 it corresponds to about glmnet's $\alpha = 0.5$ at the median selected $\lambda$. |
| `sign` | `NULL` | Optional signs (e.g. from theory). They replace the signs of the first-stage coefficients. A signed predictor with a zero coefficient takes the magnitude of its univariate slope. |
| `zero` | `"univariate"` | A predictor with a zero first-stage coefficient falls back to its univariate slope. `"exclude"` drops it from the fit instead. (A third option, `"scaled"`, was tested and removed; see [Scaled fallback](#scaled-fallback).) |

`fit$prior` stores what was used: `type`, `coef`, `lambda`, `s`, `standardize`, `foldid`, `lambda2`, `sign`, `zero`, `drop`, `refit` and `anchor`.

### Weights and anchors

$F_j = x_j\beta_j + \beta_{0j}$, and with `standardize = FALSE` the L1 weight of predictor $j$ is $1/|w_j|$. Here $w_j = \beta_j\,\mathrm{sd}(x_j)/\mathrm{sd}(y)$ is the standardized weight, and $\mathrm{sd}(F_j) = |w_j|\,\mathrm{sd}(y)$. F is not standardized: standardizing would cancel the weights and leave only their signs. A factor common to all $w_j$ is absorbed by the automatic $\zeta$/$\tau$ grids, so only relative sizes matter.

- Predictors without a prior get $w_j = \mathrm{cor}(x_j, y)$.
- With `prior.anchor = "max"`, a prior of median size gets the weight $\max_k|\mathrm{cor}(x_k,y)|$. `"median"` uses the median $|\mathrm{cor}|$ instead.
- `prior.anchor = "none"` (new, `ianchor = 2` in `betaFIT`) uses the prior's standardized coefficient as it is. A lasso coefficient and a univariate correlation are then both standardized slopes, and they are compared at their own sizes.

**Default anchor.**
- A character `beta` defaults to `"none"` for `"lasso"`, `"enet"` and `"relaxed"`, and to `"max"` for `"ridge"`.
- A numeric (user) prior still defaults to `"max"`.

### Safeguards added after the study

These were added after the runs and are described under [Tiny priors](#tiny-priors-and-the-safeguards).

1. **Weight floor in `betaFIT` / `betalogFIT`** (Fortran).
   - After the anchor, a nonzero weight smaller than $10^{-5}\max_k|w_k|$ is raised to that size, with its sign kept.
   - A warning counts the raised priors.
   - The binary maximum skips univariate fits that did not converge.
   - A raised binary slope gets its intercept refitted.
2. **The ridge first stage standardizes by default.**
3. **Warnings when the first-stage CV finds no signal.** One fires when the ridge picks the largest $\lambda$ of its path, where its coefficients are close to $X'y$. The other fires when a lasso-type fit keeps no predictor.

### Files

| File | Change |
|---|---|
| `R/priorFit.R` | New: `priorControl`, `priorCoef`, `priorLasso`, `priorRelaxed`, `priorRidge` and the ridge solvers, `priorCurvature`, `priorUnivariate` |
| `R/logitpath.R` (new, from `dev/logitpath/`), `R/sulnet.R`, `NAMESPACE`, `src/init.c` | Logistic lasso for `sulnet` / `cv.sulnet(family = "binomial")` on the existing `loglassoNET` solver |
| `R/suni2D.r`, `R/cv.suni2D.r` | Character `beta`, `prior.control`, `prior.anchor = "none"`, honest refits in the folds, docs |
| `src/betaFIT.f90`, `src/init.c` | Anchor code 2 (`"none"`), weight floor, `nfloor` output (11 / 12 arguments) |
| `R/suni{ZT,LA,SR}path.r`, `R/suni{ZT,LA,SR}logpath.R`, `R/utilities.R` | `nfloor` passed through, `betafloorcheck()` warning |

## Study design

Every variant is a `cv.suni2D` fit on exactly the data and the ten CV folds of an archived replicate. It is therefore paired with the archived baselines from [sign_baseline_panel](../sign_baseline_panel/): the lasso, adalasso_uni, adalasso_lasso, uniLasso and the archived theory-sign suni2D. The first stage is tuned on the same folds and refitted in every training fold.

The `uni` variant (no prior) reproduces the archived suni2D without a prior:
- Study 1: largest RPE difference 0 over 1,020 selections.
- Study 2: largest error difference 1e-14 over 3,960 selections.
- Study 4: largest relative test-MSE difference 1e-14 over 1,320 selections.

| Study | Data | Replicates | Grid (`standardize = FALSE`) | Error measure |
|---|---|---|---|---|
| 1 | 17 designed sign-conflict settings ([linear_sign_rashomon](../linear_sign_rashomon/)) | 101–130 | Negative-threshold $\tau$ grid, 20 positions, `lambda.factor = 1e-4` | RPE $=\lVert\hat\gamma-\gamma\rVert^2_\Sigma/\sigma^2$, plus signal fates |
| 2 | 66 realistic-noise designs on the real predictor rows of the 22 sign-prior data sets (51 Gaussian, 15 binary; [sign_prior_data/simulation](../../sign_prior_data/simulation/)) | 1–30 | As in that study: Gaussian rectangular $\tau$ grid, binary $\tau = \zeta_{\max}\cdot$`TAU_REL` | Excess test MSE / $\sigma^2$ or excess deviance |
| 4 | The 22 sign-prior data sets with observed outcomes (17 Gaussian, 5 binary; [sign_prior_data](../../sign_prior_data/)) | Splits 1–30 of 100 | As in Study 2 | Test MSE or deviance relative to `uni` |

**Variants** ([prior_lib.R](prior_lib.R)). The name gives the first stage, then the anchor. `uni` is the package default (no prior).

| Round | Variants | Question |
|---|---|---|
| 1 | `lasso_max`, `lasso_med`, `lasso_none`, `ridge_max`, `ridge_med`, `ridge_none` | Which anchor? |
| 1 | `lasso_max_sp`, `lasso_none_sp` | `sign.penalty = "prior"`: $\tau$ acts only on the predictors the lasso kept |
| 1 | `lasso_max_std`, `ridge_max_std` | Standardized first stage (Studies 2 and 4; Study 1 predictors have unit variance) |
| 2 | `relaxed_none`, `relaxed_max` | Relaxed lasso |
| 2 | `enet_none`, `enet_max` | Elastic net, `lambda2 = 0.01` |
| 2 | `lasso_excl` | `zero = "exclude"`: drop the predictors the lasso drops |
| 2 | `lasso_none_1se`, `lasso_max_1se`, `ridge_1se` | First stage at `lambda.1se` |
| 2 | `theory_lasso_none`, `theory_lasso_max`, `theory_ridge_none` | Theory signs × lasso/ridge magnitudes (Studies 2 and 4) |

The plain `ridge_*`, `ridge_1se` and `theory_ridge_none` variants are raw-scale ridges. They ran before the standardized default.

**Comparisons.** "a / b / c (r)" counts the settings, designs or data sets where the first fit's mean error is lower / within ±1 paired SE / higher than the second's. r is the geometric mean over settings of the ratio of mean errors. "min" and "1se" are suni2D's own selection rules. Every number below is in [results/report_tables.md](results/report_tables.md).

## Results

### Data priors against the univariate default (CV minimum)

| Variant vs `uni` | Study 1 | Study 2 Gaussian | Study 2 binary | Study 4 Gaussian | Study 4 binary |
|---|---|---|---|---|---|
| `lasso_none` | 7 / 10 / 0 (0.938) | 16 / 16 / 19 (1.011) | 1 / 7 / 7 (1.051) | 6 / 4 / 7 (1.002) | 0 / 4 / 1 (1.001) |
| `relaxed_none` | 7 / 10 / 0 (0.936) | 15 / 19 / 17 (1.006) | 1 / 8 / 6 (1.048) | 7 / 3 / 7 (1.001) | 0 / 5 / 0 (1.001) |
| `enet_none` | 7 / 9 / 1 (0.947) | 15 / 15 / 21 (1.017) | 1 / 6 / 8 (1.062) | 6 / 4 / 7 (1.001) | 0 / 4 / 1 (1.002) |
| `ridge_max` | 5 / 9 / 3 (0.998) | 17 / 11 / 23 (1.038) | 1 / 7 / 7 (1.065) | 6 / 4 / 7 (1.002) | 0 / 2 / 3 (1.003) |
| `ridge_max_std` | n/a | 13 / 17 / 21 (1.015) | 1 / 9 / 5 (1.038) | 4 / 7 / 6 (1.001) | 0 / 4 / 1 (1.001) |

- In Study 1, `lasso_none` (RPE 0.175 against 0.186) also beats the lasso (10 / 2 / 5, 0.878), adalasso_lasso (13 / 3 / 1, 0.945) and adalasso_uni (6 / 9 / 2, 0.947).
- Its coefficient SSE is higher than `uni`'s at the minimum (0 / 6 / 11, 1.152). Prediction improves while coefficient estimation does not.
- The gain does not carry over to the realistic designs. Study 2 is neutral (Gaussian) to slightly worse (binary), and on real outcomes every variant is within about 1% of `uni`.

### Anchor and sign penalty (round 1)

**Lasso: `"none"` is best or tied.**
- Study 1: `lasso_max` vs `lasso_none` is 1 / 5 / 11 (1.057), and `lasso_none` vs `lasso_med` is 11 / 4 / 2 (0.964).
- Study 2 Gaussian: `lasso_max` vs `lasso_none` is 9 / 26 / 16 (1.014).
- Study 4: ties (2 / 11 / 4 Gaussian, 1 / 3 / 1 binary).
- Why: with `"max"` every lasso-selected predictor gets at least the weight of the strongest marginal predictor, which overrides the lasso's own ranking. The fit then behaves like adalasso_lasso (`lasso_max` vs adalasso_lasso in Study 1: 2 / 14 / 1, 0.999).

**Ridge: the three anchors tie in accuracy.**
- Study 1: `ridge_med` vs `ridge_max` is 3 / 8 / 6 (1.000), and `ridge_none` vs `ridge_max` is 6 / 7 / 4 (1.001).
- Study 2 Gaussian: `ridge_none` vs `ridge_max` is 14 / 27 / 10 (1.007).
- The ridge gives every predictor a prior, so an anchor only multiplies all weights by one factor. The full-data fits are identical, and the anchors differ only through that factor in each training fold. Under `"none"` that factor can differ by orders of magnitude between folds; see [Fit failures](#fit-failures-growthdata).

**`sign.penalty = "prior"` brings no gain and more wrong signs.**
- Study 1, `lasso_none_sp` vs `lasso_none`: RPE 6 / 6 / 5 (0.989), SSE 0 / 3 / 14 (1.033), and 0.28 reversed signals per replicate against 0.08.
- Study 2 Gaussian: 8 / 23 / 20 (1.008).
- Note that `"prior"` does not remove the predictors the lasso drops. It only sets their `pf3` to 0, and they keep the L1 penalty with their univariate weight. Dropping them is what `zero = "exclude"` does (round 2).

**Standardizing the first stage helps the ridge, not the lasso.**
- `ridge_max_std` vs `ridge_max`: Study 2 Gaussian 21 / 19 / 11 (0.978), binary 6 / 6 / 3 (0.974); Study 4 4 / 10 / 3 (0.999) and 2 / 2 / 1 (0.998).
- `lasso_max_std` vs `lasso_max`, Study 2 Gaussian: 12 / 22 / 17 (1.018).

### Other weight constructions (round 2)

| Comparison | Study 1 | Study 2 Gaussian | Study 2 binary | Study 4 Gaussian | Study 4 binary |
|---|---|---|---|---|---|
| `relaxed_none` vs `lasso_none` | 5 / 5 / 7 (0.997) | 18 / 24 / 9 (0.995) | 3 / 9 / 3 (0.998) | 5 / 11 / 1 (0.999) | 1 / 4 / 0 (1.000) |
| `enet_none` vs `lasso_none` | 5 / 6 / 6 (1.009) | 10 / 24 / 17 (1.006) | 4 / 6 / 5 (1.011) | 4 / 10 / 3 (1.000) | 1 / 2 / 2 (1.001) |
| `enet_max` vs `lasso_max` | 9 / 7 / 1 (0.989) | 12 / 29 / 10 (0.999) | 3 / 8 / 4 (1.007) | 7 / 7 / 3 (0.999) | 2 / 2 / 1 (1.001) |
| `lasso_excl` vs `lasso_none` | 1 / 3 / 13 (1.052) | 7 / 18 / 26 (1.117) | 0 / 9 / 6 (1.064) | 4 / 7 / 6 (1.009) | 0 / 3 / 2 (1.003) |
| `lasso_none_1se` vs `lasso_none` | 2 / 8 / 7 (1.062) | 10 / 19 / 22 (1.040) | 2 / 9 / 4 (1.018) | 5 / 6 / 6 (1.000) | 1 / 1 / 3 (1.002) |
| `ridge_1se` vs `ridge_none` | 7 / 3 / 7 (1.052) | 10 / 19 / 22 (1.141) | 3 / 3 / 9 (1.094) | 4 / 4 / 9 (1.016) | 1 / 2 / 2 (1.002) |

- **Relaxed lasso** ties with the lasso. It is the only first stage that never produced a tiny prior (smallest standardized prior 1.7e-5 in Study 1 and 5.2e-5 on real data).
- **Elastic net** ties with the lasso under `"none"`. It helps a little under `"max"` (Study 1 SSE 16 / 1 / 0, 0.957), probably because fewer signals fall back to the univariate slope (4.1 per Study 1 replicate, against 5.1 for the lasso).
- **`zero = "exclude"`** is clearly worse. It is the univariate fallback that makes `lasso_none` better than adalasso_lasso: `lasso_excl` ties with adalasso_lasso in Study 1 (11 / 5 / 1, 0.995).
- **A `lambda.1se` first stage** is worse everywhere. For the lasso, the sparser fit pushes more signals onto the univariate fallback (6.4 per Study 1 replicate, against 5.1).

**Theory signs × data magnitudes.**
- They beat the pure data priors. `theory_lasso_none` vs `lasso_none` at the 1-SE rule: Study 2 Gaussian 30 / 16 / 5 (0.974), binary 10 / 5 / 0 (0.943), Study 4 Gaussian 8 / 8 / 1 (0.999).
- They do not beat the sign-only theory prior (`theory_signs`, archived, anchor `"max"`). At 1-SE: Study 2 binary 0 / 1 / 14 (1.119), Study 4 Gaussian 3 / 4 / 10 (1.008), Study 4 binary 0 / 1 / 4 (1.004).
- In Study 2 Gaussian at 1-SE the counts favour `theory_signs` (10 / 17 / 24), but the GM ratio favours the hybrid (0.953), driven by a few designs.
- When credible signs exist, supplying them as a numeric `beta` is the better choice.

### The 1-SE rule with data priors

With a data prior, `cv.1se` keeps `cv.min`'s $\zeta$:
- In Study 1 it moves $\zeta$ in 0% of replicates for every round-1 data prior (at most 4% in round 2), against 70% for `uni`.
- The rule spends its whole SE allowance on $\tau$, which strengthens the sign constraint without making the fit sparser.

The "/1se" rows of the data priors therefore look much better than `uni`/1se: Study 1 GM 0.618 for `lasso_none`, Study 2 Gaussian 0.757. This is not a better 1-SE fit. It reflects that `uni`'s 1-SE choice is sparser and less accurate, while the data priors stay at the CV minimum.

### Run time

Median seconds per `cv.suni2D` fit, first-stage CV and fold refits included. Jobs ran on shared nodes, so these are rough.

| Variant | Study 1 | Study 2 | Study 4 |
|---|---|---|---|
| `uni` | 10.8 | 3.1 | 4.0 |
| `lasso_none` | 35.1 | 5.4 | 6.0 |
| `enet_none` | 22.8 | 4.4 | 4.6 |
| `relaxed_none` | 27.8 | 4.8 | 5.4 |
| `ridge_max` | 5.6 | 0.9 | 1.2 |
| `ridge_max_std` | n/a | 1.2 | 1.5 |

A lasso-type first stage costs about 3× `uni` on Study 1 and 1.5× on the real-data designs. A ridge prior makes the whole fit faster than `uni`, so the second stage itself runs faster with those weights.

## Defaults chosen

| Setting | Default | Reason |
|---|---|---|
| `beta` | `NULL` (univariate), unchanged | Data priors do not beat it reliably (Studies 2 and 4) |
| `prior.anchor`, lasso / enet / relaxed | `"none"` | Best or tied in every study (above) |
| `prior.anchor`, ridge | `"max"` | Ties on accuracy, and `"none"` fails when the ridge's overall scale varies across folds |
| `prior.anchor`, numeric `beta` | `"max"`, unchanged | |
| `sign.penalty` | `"all"`, unchanged | `"prior"` gives more wrong signs and no gain |
| `prior.control$s` | `"lambda.min"` | `lambda.1se` is worse everywhere. A user can still set it. |
| `prior.control$zero` | `"univariate"` | `"exclude"` is worse |
| `prior.control$standardize` | ridge `TRUE`, others follow `standardize` | Standardized ridge is better, and avoids tiny priors (below). A standardized lasso is not better. |
| `prior.control$lambda2` | 0.01, fixed | The elastic net ties with the lasso, so tuning it is not worth the cost |

Not offered: OLS weights (the ridge path already reaches the nearly unpenalized fit) and stability or bootstrap weights (too slow, and a data-driven prior that strong could override domain knowledge).

## Tiny priors and the safeguards

On the raw scale, a ridge tuned to a large $\lambda$ shrinks the coefficients of small-scale predictors toward 0. On real data CV often picks the top of the path, where the ridge carries no multivariate information: there the coefficients are proportional to $X'y$, the marginal direction.

The full-data priors on the standardized scale ([results/prior_sizes.csv](results/prior_sizes.csv), table "Sizes of the first-stage priors" in the report) show how often this happens:

| First stage, Study 4 (660 fits) | Fits with a prior < 1e-5 | ... with the median prior < 1e-5 | Smallest |
|---|---:|---:|---:|
| lasso (46 fits kept no predictor) | 2 | 0 | 2.6e-6 |
| relaxed | 0 | 0 | 5.2e-5 |
| enet | 5 | 0 | 3.2e-8 |
| ridge, raw scale | 86 | 21 | 8.3e-17 |
| ridge, standardized | 8 | 0 | 3.9e-7 |
| ridge, raw scale, `lambda.1se` (656 fits) | 258 | 138 | 4.6e-17 |

In Study 1 a lasso prior below 1e-5 occurs in 4 of 510 fits (smallest 4.2e-8), never with a collapsed median.

**The hazard sits in F, not in the prior itself.** $F_j$ is about $\bar y$ plus a variation of relative size $|w_j|$. At $|w_j| \approx 10^{-14}$ most of that variation is lost to rounding, and the sign of a prior that small is the marginal sign anyway. Three safeguards were added (see [Package changes](#safeguards-added-after-the-study)):

1. **Standardized ridge by default.** Shrinkage is then even across predictors. On GrowthData split 28 the raw ridge picks its largest $\lambda$ in 9 of 11 fits (full data and 10 folds). The standardized ridge does so in none, and needs no floor.
2. **A relative floor of $10^{-5}\max_k|w_k|$ on the weights**, with a warning. It acts within a fit. It does not rescue a ridge whose overall scale differs between folds: the raw ridge with `"none"` still fails on GrowthData split 28, which is what the anchor default is for.
3. **Warnings when the first-stage CV finds no signal**: ridge at its largest $\lambda$, or a lasso that keeps no predictor (46 of 660 real-data fits).

**Effect on the archived results.**
- The floor would have raised a prior in at most 2 of 660 real-data fits for each lasso-type variant, 1 for `ridge_max_std`, and at most 4 of 510 Study 1 fits. Raw-scale ridges are affected in 43–254 real-data fits, but they are no longer defaults.
- A rerun with the new package of a Study 1 replicate where the floor fires matches the archived Argon result to 12 digits: same cell (58, 1), CV loss 0.107598080772, RPE 0.116991016964. The case is `mixS_snr10` replicate 120, `lasso_none`, smallest prior 4.2e-8.
- With the default `lambda.factor = 1e-4`, a predictor at the floor practically cannot enter the fit either way. The floor removes degenerate columns and leaves ordinary fits unchanged.
- The raw-ridge variants were not rerun under the new package.

## Fit failures (GrowthData)

Thirteen fits stopped with "no penalty combination was computed by the full-data fit and every fold". All were raw-scale ridges with anchor `"none"`, all on GrowthData (n = 45 training rows, p = 61):

| Study | `ridge_none` | `ridge_1se` | `theory_ridge_none` |
|---|---|---|---|
| 2 (of 1,980) | 3 | 1 | 3 |
| 4 (of 660) | 1 | 4 | 1 |

In these replicates the ridge picks $\lambda_{\max}$ in most training folds, giving standardized priors near 1e-14, but a small $\lambda$ in others (about 1e-4). With `"none"` the full-data $\zeta$ grid, which every fold refits, then matches no fold. `ridge_max`, `ridge_med` and `ridge_max_std` never failed, nor did any lasso-type variant. The default anchor `"max"` for the ridge, and the standardized ridge, remove the problem: GrowthData split 28 runs with the standardized ridge under both `"max"` and `"none"`.

## Formal run

The pilot above used 30 replicates per setting and a build from before the safeguards. The formal run fits the package defaults on every archived replicate of the four studies of the [sign-prior report](../paper_notes/linear_sign_rashomon.md). It used sulnet built from the working tree on 2026-12-03, after the weight floor and the standardized-ridge default (private library `Rlib_formal`).

Variants:

- `uni`: suni2D without a prior. It reproduces the archived fits.
- `suni2D_lasso`, `suni2D_relaxed`, `suni2D_enet` and `suni2D_ridge`, each with its default anchor.
- In Studies 2 and 4 also `suni2D_theory_lasso`: theory signs with lasso magnitudes.

| Study | Script | Tasks (replicates or splits) | Rows |
|---|---|---:|---:|
| 1, designed conflicts (17 settings, replicates 101–300) | [task_designed_formal.R](task_designed_formal.R) | 3,400 | 34,000 |
| 2, real predictor rows (132 designs, replicates 1–100) | [task_semisynth_formal.R](task_semisynth_formal.R) | 13,200 | 158,400 |
| 3, designs m1 at SNR 1, m6, Boston and CPS of the robustness study (replicates 1–200) | [task_robust_formal.R](task_robust_formal.R) | 800 | 8,000 |
| 4, observed outcomes (22 datasets, splits 1–100) | [task_observed_formal.R](task_observed_formal.R) | 2,200 | 26,400 |

No fit failed. Section 6 of the sign-prior report writes up the results. Every number there comes from [../sign_baseline_panel/report_tables.R](../sign_baseline_panel/report_tables.R), section "Data-derived priors" of its `report_tables.md`; `report_prior.R` does not read the formal files.

- **Study 1.** The lasso-type priors matched the true-sign 1-SE fit in mean RPE (0.177) and were lower than the lasso's CV minimum in 11 of 17 settings. Their coefficient error was higher.
- **Studies 2 and 4.** The data priors gained nothing over suni2D without a prior and were worse than the lasso's CV minimum and the theory-sign 1-SE fit. Theory signs with lasso magnitudes did not beat theory signs alone.
- **Study 3.** No data prior gained on balance. The lasso-type priors raised the RPE in m1 by about a third; the relaxed lasso helped in m6.
- **What the univariate fallback brings back.** A selected predictor gets its shrunken standardized lasso coefficient as its weight, and a dropped one keeps $|\operatorname{Cor}(x_j, y)|$ with the sign of the correlation.
  - Most dropped predictors weigh more, so have a smaller penalty, than the median selected one, because the lasso keeps many nulls with tiny coefficients. For the lasso prior this happens in Study 1 (53–62% of the dropped predictors), where the prior helps, as much as in m6 (72%) and m1 (63%), where it does not ([prior_scale_check.R](prior_scale_check.R) → `results/prior_scale_check.csv`, Table D7a of the report tables).
  - What differs is who they are. In Study 1 they include 3–6 signals per replicate with the right marginal sign. In m6 they include none, plus about one conflict effect per replicate with the wrong marginal sign. In Boston (95%) they are mostly signals with the right marginal sign.
  - The m1 loss is not caused by the fallback: the relaxed lasso restores most of the order and loses as much. The lasso first stage is weak there (15.6 of its 24 kept predictors are nulls).
  - A fallback scaled to the kept predictors' weights (`prior.control$zero = "scaled"`) repairs m1 at SNR 51 and m6 at SNR 10 but loses in Study 1; see [Scaled fallback](#scaled-fallback).

## Scaled fallback

This option is not in the package. It was added for this run and removed on 2026-12-04 because it brought no gain on balance. The code is kept in [scaled_fallback.patch](scaled_fallback.patch) (`git apply` from the package root); with it, `fit$prior` also stores `kappa` and `filled`, the predictors given a fallback value.

`prior.control$zero = "scaled"` keeps the first stage and its kept coefficients. A dropped predictor gets $\kappa$ times its univariate slope, where $\kappa$ is the median over the kept predictors of $|b_j| / |u_j|$ (first-stage over univariate slope). Its weight becomes $\kappa\,|\operatorname{Cor}(x_j, y)|$ instead of $|\operatorname{Cor}(x_j, y)|$.
- If the first stage keeps no predictor or drops none, $\kappa$ is undefined and the fit equals the unscaled one. This happens in about 40% of the fits in Studies 2 and 4 and almost never in Studies 1 and 3.
- `cv.suni2D` recomputes $\kappa$ in every training fold.
- $\kappa$ needs only univariate slopes, so the run time is unchanged (Study 1 median 36.7 s against 37.1 s).

The run fitted the lasso and relaxed priors with the scaled fallback on every replicate of the formal run, paired with it. It added two Study 3 designs the formal run left out, m1 at its original SNR 51 and m6 at SNR 10; for these, suni2D without a prior and the unscaled priors were fitted too. It used sulnet built from the working tree on 2026-12-04 (private library `Rlib_scaled`). No fit failed.

The tables come from [scaled_compare.R](scaled_compare.R) → [results/scaled_compare.md](results/scaled_compare.md). The counts of dropped predictors come from [prior_scale_check.R](prior_scale_check.R) → `results/prior_scale_check_scaled.csv`. CV minimum; L / W / H counts designs where the first fit is lower / within / higher by one paired SE; GM is the geometric mean of the error ratios.

| | Study 1 (17) | Study 2 Gaussian (51) | Study 2 binary (15) | Study 3: m1 SNR 1, m6, Boston, CPS | Study 3: m1 SNR 51, m6 SNR 10 | Study 4 (22) |
|---|---|---|---|---|---|---|
| Lasso scaled vs lasso | 0 / 2 / 15 (1.043) | 8 / 28 / 15 (1.008) | 3 / 9 / 3 (0.999) | 1 / 2 / 1 (0.982) | 2 / 0 / 0 (0.681) | 2 / 13 / 7 (1.001) |
| Relaxed scaled vs relaxed | 0 / 2 / 15 (1.035) | 8 / 26 / 17 (1.008) | 4 / 9 / 2 (0.999) | 0 / 0 / 4 (1.047) | 2 / 0 / 0 (0.790) | 1 / 14 / 7 (1.001) |
| Lasso scaled vs no prior | 7 / 5 / 5 (0.976) | 13 / 16 / 22 (1.017) | 1 / 8 / 6 (1.040) | 1 / 0 / 3 (1.083) | 2 / 0 / 0 (0.495) | 5 / 7 / 10 (1.002) |
| Lasso vs no prior | 9 / 5 / 3 (0.936) | 14 / 17 / 20 (1.009) | 1 / 7 / 7 (1.040) | 0 / 1 / 3 (1.103) | 1 / 0 / 1 (0.728) | 8 / 4 / 10 (1.002) |

Study 3, mean RPE:

| Design | No prior | Lasso | Lasso scaled | Relaxed | Relaxed scaled | Lasso CV min |
|---|---:|---:|---:|---:|---:|---:|
| m1, SNR 1 | 0.305 | 0.403 | 0.409 | 0.407 | 0.436 | 0.342 |
| m1, SNR 51 | 0.564 | 0.735 | 0.428 | 0.678 | 0.467 | |
| m6, SNR 3 | 0.466 | 0.467 | 0.422 | 0.402 | 0.429 | 0.641 |
| m6, SNR 10 | 0.447 | 0.182 | 0.145 | 0.177 | 0.161 | |
| Boston | 0.0558 | 0.0575 | 0.0586 | 0.0546 | 0.0573 | 0.0536 |
| CPS | 0.0573 | 0.0620 | 0.0618 | 0.0605 | 0.0608 | 0.0539 |

- **It helps where the lasso dropped no signals.** In m1 at SNR 51 the lasso drops 0.23 signals per replicate, and in m6 at SNR 10 none.
  - In m1 at SNR 51 the unscaled lasso prior is 30% worse than no prior; scaled, it is 24% better.
  - In m6 at SNR 10 both priors already beat no prior; scaling lowers the lasso prior's RPE by another 20%.
  - In m6 at SNR 3 the lasso prior improves (0.422 against 0.467). The relaxed prior, the best fit there, gets worse (0.429 against 0.402).
- **It hurts where the dropped predictors include signals with the right marginal sign.**
  - Study 1: higher in 15 of 17 settings for both priors, by up to 13% (mixS at p = 100). The scaled priors beat no prior in 7–8 settings instead of 9–10.
  - m1 at SNR 1 (6 dropped right-sign signals per replicate): the lasso prior does not improve, and the relaxed prior is 7% worse.
  - Boston is slightly worse; CPS is within or slightly worse.
- **What changes in the weights** (Table S4 of `scaled_compare.md`, lasso prior, mean per replicate):
  - Scaling moves most dropped nulls below the kept median: from 19.9 to 5.0 in mixS, from 314 to 53 in m6.
  - It leaves most of Study 1's right-sign signals above it (6.05 → 5.82 in mixS). So the Study 1 loss does not come from the order. It is consistent with the larger penalty: the weight of those signals shrinks by $\kappa$ (median 0.44), so the penalty on their coefficients rises by $1/\kappa$, and the second stage needs them.
  - In m1 at SNR 1 the right-sign signals also drop below the median (5.28 → 1.77).
- **Studies 2 and 4.** Slightly worse on balance: Gaussian designs 8 lower and 15 higher (GM 1.008); Study 4 2 lower and 7 higher (GM 1.001). Binary designs are even.

The scaled fallback trades one failure for another. It repairs the designs where the lasso support already covers the signals, and it costs accuracy in Study 1, the one study where the data prior helped. The default stays `"univariate"`, and `"scaled"` remains an option. Choosing between the two fallbacks by CV would roughly double the cost, as would choosing between no prior and a data prior; neither was run.

## Running it

The study ran on Argon with R 4.2.2 and sulnet 0.4.2 built from this working tree on 2026-12-03, before the floor and the standardized-ridge default. The private library is `/old_Users/zchen190/sulnet/data_prior/Rlib`, placed in front of the original studies' library `/old_Users/zchen190/sulnet/sign_rashomon/Rlib` (glmnet, uniLasso, ...).

1. Copy the R files of this folder and `argon/` to `/old_Users/zchen190/sulnet/data_prior`. The archives of the original studies must sit next to it under `~/sulnet/` (override with `SULNET_ROOT`): `sign_rashomon` for Study 1, `sign_data` for Studies 2 and 4. Build the package tarball locally (`R CMD build`), copy it there, and install it into the private library:

   ```sh
   R CMD INSTALL -l Rlib sulnet_0.4.2.tar.gz      # through the module R below
   ```

   Create the wrapper `r.sh` for the collection scripts:

   ```sh
   #!/bin/bash -l
   module load stack/2022.2 >/dev/null 2>&1
   module load r/4.2.2_gcc-9.5.0 >/dev/null 2>&1
   export R_LIBS=/old_Users/zchen190/sulnet/data_prior/Rlib:/old_Users/zchen190/sulnet/sign_rashomon/Rlib
   export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
   Rscript "$@"
   ```

2. Submit the studies. Run `export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8` first. Round 2 is `designed2`, `semisynth2` and `observed2`.

   ```sh
   qsub -N dp_des argon/runjob_prior.txt designed
   qsub -N dp_ss  -q all.q -ckpt user -r y argon/runjob_prior.txt semisynth
   qsub -N dp_obs argon/runjob_prior.txt observed
   ```

   - Each task (one replicate or split, all variants of the round) is claimed through a lock directory and written atomically to `results/<study>/<task>.rds`. Any number of jobs can share a study, and an evicted job loses only its running tasks.
   - The job's positional arguments after the study are the stale-claim hours and a task-name filter.
   - `PRIOR_REPS` (e.g. `101:130`) sets the replicates.

3. Collect each study and compute the prior sizes:

   ```sh
   ./r.sh collect_prior.R designed      # likewise designed2, semisynth, semisynth2, observed, observed2
   ./r.sh prior_sizes.R
   ```

4. Copy `results/*_rows.csv.gz`, `*_warnings.csv`, `*_priors.rds` and `prior_sizes.csv` into [results/](results/). The task files stay on Argon.

5. From the package root, regenerate the tables (the baseline panel results must be in `../sign_baseline_panel/results`):

   ```sh
   Rscript inst/simulation/data_prior_weights/report_prior.R
   ```

6. **Formal run.**
   - Install the current tarball into `Rlib_formal` instead of `Rlib`.
   - Also copy the `task_*_formal.R` files and `argon/runjob_formal.txt`.
   - Study 3 needs the robustness study's folder at `~/sulnet/sign_robustness`: `robust_lib.R`, `robust_settings.R` and its real data.
   - Submit and collect:

   ```sh
   qsub -N dpf_des argon/runjob_formal.txt designed_formal
   qsub -N dpf_ss  -q all.q -ckpt user -r y argon/runjob_formal.txt semisynth_formal
   qsub -N dpf_rob argon/runjob_formal.txt robust_formal
   qsub -N dpf_obs argon/runjob_formal.txt observed_formal
   ./r.sh collect_prior.R designed_formal      # likewise semisynth_formal, robust_formal, observed_formal
   ```

   Copy the three result files of each study into [results/](results/). Then, from the package root:

   ```sh
   Rscript inst/simulation/data_prior_weights/prior_scale_check.R
   Rscript inst/simulation/sign_baseline_panel/report_tables.R
   ```

7. **Scaled fallback.**
   - Apply [scaled_fallback.patch](scaled_fallback.patch) to the package source (`git apply`, package root), build the tarball and install it into `Rlib_scaled`, with a wrapper `r_scaled.sh` like `r.sh` that puts `Rlib_scaled` first.
   - Also copy the `task_*_scaled.R` files and `argon/runjob_scaled.txt`.
   - Submit and collect:

   ```sh
   qsub -N dps_des argon/runjob_scaled.txt designed_scaled
   qsub -N dps_ss  -q all.q -ckpt user -r y argon/runjob_scaled.txt semisynth_scaled
   qsub -N dps_rob argon/runjob_scaled.txt robust_scaled
   qsub -N dps_obs argon/runjob_scaled.txt observed_scaled
   ./r_scaled.sh collect_prior.R designed_scaled      # likewise semisynth_scaled, robust_scaled, observed_scaled
   ```

   Copy the three result files of each study into [results/](results/). The formal run's files must be there too. Then, from the package root:

   ```sh
   Rscript inst/simulation/data_prior_weights/prior_scale_check.R
   Rscript inst/simulation/data_prior_weights/scaled_compare.R
   ```

## Files

| File | Content |
|---|---|
| [prior_lib.R](prior_lib.R) | Variants, `fit_variant()`, grid-cell helpers |
| [task_designed.R](task_designed.R), [task_semisynth.R](task_semisynth.R), [task_observed.R](task_observed.R) | Round 1 of Studies 1, 2 and 4: tasks, data regeneration, scoring |
| `task_*2.R` | Round 2 on the same tasks (the round-2 variant set) |
| [run_prior.R](run_prior.R) | Claim-based driver |
| [collect_prior.R](collect_prior.R) | Task files → `results/<study>_rows.csv.gz`, `_warnings.csv`, `_priors.rds` |
| [prior_sizes.R](prior_sizes.R) | Standardized sizes of the full-data priors → `results/prior_sizes.csv` (needs the data, run on Argon) |
| [report_prior.R](report_prior.R) | All tables → [results/report_tables.md](results/report_tables.md) |
| [argon/runjob_prior.txt](argon/runjob_prior.txt) | SGE job script |
| `results/<study>_rows.csv.gz` | One row per replicate, variant and rule (`min`, `1se`): CV loss, selected cell, error, signal fates or support, first-stage size and $\lambda$, seconds, error message |
| `results/<study>_warnings.csv` | Warnings per replicate and variant (e.g. non-converged univariate logistic fits) |
| `results/<study>_priors.rds` | Full-data first-stage coefficients per replicate and variant |
| [task_designed_formal.R](task_designed_formal.R), [task_semisynth_formal.R](task_semisynth_formal.R), [task_robust_formal.R](task_robust_formal.R), [task_observed_formal.R](task_observed_formal.R) | Formal run: package defaults on all replicates of Studies 1–4 |
| [prior_scale_check.R](prior_scale_check.R) | Weights of selected and dropped predictors under anchor `"none"`, univariate and scaled fallback, Studies 1 and 3 → `results/prior_scale_check.csv`, `results/prior_scale_check_scaled.csv` |
| [task_designed_scaled.R](task_designed_scaled.R), [task_semisynth_scaled.R](task_semisynth_scaled.R), [task_robust_scaled.R](task_robust_scaled.R), [task_observed_scaled.R](task_observed_scaled.R), [argon/runjob_scaled.txt](argon/runjob_scaled.txt) | Scaled-fallback run on the formal run's tasks, plus Study 3 designs m1 (SNR 51) and m6_snr10 |
| [scaled_compare.R](scaled_compare.R) | Scaled fallback against the formal run → [results/scaled_compare.md](results/scaled_compare.md) |
| [scaled_fallback.patch](scaled_fallback.patch) | The removed `prior.control$zero = "scaled"` option (R/priorFit.R, R/suni2D.r, man/suni2D.Rd) |
| [argon/runjob_formal.txt](argon/runjob_formal.txt) | SGE job script of the formal run (`Rlib_formal`) |
| `results/<study>_formal_*`, `results/<study>_scaled_*` | Formal-run and scaled-run rows, warnings and full-data priors (studies `designed`, `semisynth`, `robust`, `observed`) |
