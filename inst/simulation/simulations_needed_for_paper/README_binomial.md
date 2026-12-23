# Binomial simulations needed for the SUNI paper

**Planning document · 21 December 2026**

This guide follows the [linear simulation plan](README.md) for binary outcomes, with one Bernoulli trial per observation. The numerical results below come from earlier runs. The proposed matched comparisons, controlled prior experiments and logistic Rashomon study still need to be run.

**Start with the sign-conflict comparison.** When a signal has a positive marginal association and a negative conditional effect, can SUNI recover the negative effect without selecting too many null predictors? In the archived Model 7 baseline, SUNI recovered 68.5% of the conflicting signals and leave-one-out (LOO) uniLasso recovered none. Univariate SUNI and adaptive lasso with fold-refitted univariate weights had almost identical prediction error. The key comparison for the paper is therefore SUNI against **its own $\tau=0$ path with identical weights**, alongside both external competitors.

Binary outcomes raise two further questions. Does the comparison change when events are scarce? Can supplied directions improve sign recovery without making predicted probabilities less accurate? The studies below separate these questions from the effect of telling the method which predictors matter.

## What to reuse and what to run

| Study | Existing material | Proposed work |
|---|---|---|
| 1. Benchmarks | [Models 1–6](../binomial_tuned/README_tuned.md), [Models 7–11](../binomial_sign_conflict/README_sign_conflict.md) and the [logistic generator](../binomial_simulation_setup.R) | Retain the eleven historical models in the supplement. Use six of their designs and two matched controls for the main comparison. Complete the method panel and record both endpoints. |
| 2. Sensitivity | [Models 6 and 7](../binomial_sensitivity/README.md), [generator and fold construction](../binomial_sensitivity/binom_sensitivity_lib.R) and [summary](../binomial_sensitivity/binom_sensitivity_summary.csv) | Keep 38 historical settings. Match the signal strength across three patterns, add sparsity and prevalence sweeps, and check the effect of correlated nulls. |
| 3. Incorrect priors | [Corruption rules](study3_incorrect_priors/linear/tasks.R), [binary prior helper](../../sign_prior_data/sign_data_lib.R) and [real predictor rows](../../sign_prior_data/simulation/README.md) | Run a controlled binomial experiment. Use Pima to contrast a misleading domain sign with an oracle correction. |
| 4. Informative priors | [Binary designs](../../sign_prior_data/simulation/results/sim_designs.csv), [baseline panel](../sign_baseline_panel/README.md) and [data-derived priors](../data_prior_weights/README.md) | Reuse paired domain and oracle results. Add nested coverage, targeted corrections and controlled relevance lists. |
| 5. Rashomon region | [Binary grid pilot](../binomial_sign_conflict/grid_tuning/) and [linear region analysis](../linear_sign_rashomon/sign_rashomon_lib.R) | Collect full logistic CV surfaces, compare models under one deviance cutoff and follow each affected coefficient. |

### What the saved files actually contain

- **Benchmarks.** The eleven `res_model<k>.rds` files in [binomial_tuned](../binomial_tuned/) and [binomial_sign_conflict](../binomial_sign_conflict/) each contain a $200\times7\times7$ `raw` array indexed by replicate, method and criterion. Use `seeds` to identify replicates. The [earlier six files](../../../archive/old_simulations/binomial/) contain summary tables only. The 30-replicate tuning results overlap the larger runs.
- **Sensitivity.** The 38 local files under `binomial_sensitivity/results/res_<id>.rds` each contain $200\times10\times9$ values, with `reps`, prevalence, timings and warnings. Preserve these files or export a compact replicate table before handing off to another checkout. They are ignored by Git here. The [tracked summary CSV](../binomial_sensitivity/binom_sensitivity_summary.csv) repeats the baseline for each sweep and cannot recover paired uncertainty. Use `(id, rep, method)` after pivoting criteria into columns.
- **Semi-synthetic.** Filter the design inventory to `family == "binomial"`. The [baseline rows](../sign_baseline_panel/results/semisynth22_rows.csv.gz) contain 60,000 binary rows and the [formal data-prior rows](../data_prior_weights/results/semisynth_formal_rows.csv.gz) contain 36,000. Each file has unique `(id, rep, method, rule)` keys. The common univariate fits, `suni2D_zeta_tau` and `uni`, agree in excess deviance within $10^{-14}$ across all 6,000 paired selections. Count this reference once.
- **Applications.** The [29 classification datasets](../../binomial_true_data/results/raw.csv) and [five datasets with domain signs](../../sign_prior_data/results/raw.csv) use observed outcomes. Keep them in the application section. The same five predictor matrices also support simulated outcomes with known coefficients in Studies 3–5.

**Reproduction check.** I regenerated the data and refitted lasso for seeds 1, 7 and 172 for benchmark Models 4, 5 and 7 and the two sensitivity baselines. All seven shared lasso criteria agreed with the archived values to within $2\times10^{-15}$ across these 15 fits using local glmnet 4.1-10. This checks the data, folds and scoring for one method on those samples. The SUNI fits and other methods still require their own checks.

Use the columns of the [linear manifest](MANIFEST.csv) in a separate binomial manifest. Add the event class, true intercept, target and realized prevalence, signal SD, test size, probability clipping and first-stage CV policy. Record whether each item supplies a result, a design to regenerate, or code to adapt. Use `common/binomial/` and `study*/binomial/` for future code and results. Preserve the source archives.

## 1. Benchmark simulations

**Question.** How do prediction, support and direction recovery change across independent predictors, cancellation, imbalance and genuine marginal sign conflicts?

Generate centered Gaussian predictors with unit variances and a fresh training design in each replicate. Write

$$
\eta_i^*=\gamma_0^*+x_i^\top\gamma^*,\qquad
\pi_i^*=\operatorname{logit}^{-1}(\eta_i^*),\qquad
Y_i\mid X_i\sim\operatorname{Bernoulli}(\pi_i^*).
$$

Use $s$ for support size, $h=\operatorname{sd}(X^\top\gamma^*)$ for signal strength on the log-odds scale and $q=E(\pi_i^*)$ for prevalence. There is no independent Gaussian error term. The labels M1–M11 below refer to the **binomial archive**.

| Setting | $n$ | $p$ | $s$ | $h$ | $q$ | Design and purpose |
|---|---:|---:|---:|---:|---:|---|
| M3 | 200 | 1,000 | 10 | 1.94 | .50 | AR(1), $\rho=.5$, alternating signs. Balanced counterpart of M5. |
| M4 | 200 | 1,000 | 10 | 2.24 | .50 | Blocks of 20, $\rho=.5$, alternating signs. A setting where lasso did better. |
| M5 | 200 | 1,000 | 10 | 1.94 | .20 | M3 with intercept about $-2.19154$. |
| M6 | 400 | 1,000 | 4 | 2 | .50 | Independent predictors, $(1,1,-1,-1)$ at indices 1–4. Sparse control. |
| Positive | 400 | 1,000 | 12 | $\sqrt{12}$ | .50 | M7 covariance, $(1,1,1,1)$ per active block, rescaled. New. |
| Aligned | 400 | 1,000 | 12 | $\sqrt{12}$ | .50 | M7 covariance, $(1,1,-1,-1)$ per active block, rescaled. New. |
| Conflict (M7) | 400 | 1,000 | 12 | $\sqrt{12}$ | .50 | Three blocks with $(1,1,1,-1)$. Three genuine conflicts. |
| M10 | 400 | 1,000 | 12 | 3.41 | .50 | AR(1), $\rho=.8$, $(1,1,1,-1.5)$ at 1–4, 101–104 and 201–204. |

M3–M5 place $(1,-1)$ five times at indices 1–10. Use [model_data for M1–M6](../binomial_tuned/binomial_tuned_simulation.R) and the [M7–M11 definitions](../binomial_sign_conflict/sign_conflict_simulation.R). For the main M6 and M7 rows, use the **sensitivity** data stream described in Study 2. It provides larger test sets and the strongest archived comparison panel.

### Why match three block patterns?

Use independent blocks of ten, each with equicorrelation .5. Put signals on the first four coordinates of each of the first three blocks. The remaining six in each active block are nulls correlated with the signals. For the unscaled vector $v$, set

$$
\gamma^* = \frac{h\,v}{\sqrt{v^\top\Sigma v}}.
$$

The unscaled variances are 30, 6 and 12 for Positive, Aligned and Conflict. Rescaling keeps the distribution of the true probabilities identical across the three designs. Within a block the unscaled $\operatorname{Cov}(X_j,\eta^*)$ is 2.5 for each positive signal in Positive, $\pm0.5$ in Aligned, and $+0.5$ for the negative signal in Conflict. For Gaussian $X$, the marginal direction follows this covariance because the conditional mean of $X_j$ given the logit is linear and the inverse logit is increasing. Use this covariance to identify the **sign** only. The numerical logistic slope has a different scale.

In M7 the conflict indices are 4, 14 and 24. In Aligned the four coefficients sum to zero, so even a null correlated with the signals has zero covariance with the logit. Record separately the active signs that disagree in the population and those that disagree only in a particular training sample.

### What the archived comparisons show

The following means use the [sensitivity study](../binomial_sensitivity/README.md) files `res_m6_n400_p1000_k0.rds` and `res_m7_n400_p1000_k0.rds`. Each method was evaluated at its CV minimum over 200 replicates. Lower `rpe_kl` indicates better probability estimates. Recovery is the fraction of the three M7 conflicts estimated **negative**.

| Method | M6 `rpe_kl` | M7 `rpe_kl` | M7 recovery | M7 omissions out of 12 | M7 false positives |
|---|---:|---:|---:|---:|---:|
| Lasso | .1051 | .3872 | 58.7% | 1.285 | 55.78 |
| Adaptive lasso, lasso pilot refitted | .0346 | .3104 | 44.5% | 2.145 | 6.56 |
| Adaptive lasso, univariate pilot refitted | .0534 | .2965 | 68.0% | 1.005 | 22.35 |
| uniLasso, LOO | .0566 | .3617 | 0.0% | 3.070 | 9.43 |
| SUNI, univariate | .0534 | .2966 | 68.5% | 0.995 | 22.44 |

In M7, SUNI minus LOO uniLasso gave a paired difference of $-0.06514$ (Monte Carlo SE 0.00385). Against the refitted univariate adaptive lasso the difference was $+0.000015$ (SE 0.000413). Both recovered about two of the three conflicts on average. The lasso-pilot adaptive fit selected far fewer nulls and had the lowest M6 error. These comparisons motivate reporting prediction, recovery and false positives together.

The [original benchmark arrays](../binomial_tuned/) also give a useful counterexample. On M4, SUNI had mean `rpe_kl` 0.5793 and lasso 0.5433, a paired difference of $+0.0360$ (SE 0.0039). The corresponding differences were only $+0.0004$ in M3 and $+0.0019$ in M5. Keep all three cases.

### Supplement and selection history

- Retain M2 (independent alternating signs), M8–M9 (stronger block conflicts) and M11 (many correlated nulls, no conflict). The [grid study](../binomial_sign_conflict/README_sign_conflict.md) screened designs using seeds 1–30 and selected favorable examples for M7–M11. The 200-replicate tables include those seeds. Label the screen exploratory and use fresh draws for confirmation.
- Keep M1 as a separate diagnostic. A latent fair coin `ybase` shifts training predictors 1–20 by 0.5, then a **new** logistic outcome is drawn with 30 unit coefficients. The 30 test rows have no shift. The draft manuscript's two-class Model 5 describes a shift conditional on the observed class. Reconcile the generators before using either label. See the [M1 diagnostic](../binomial_tuned/diagnostics/model1_cv_diagnostic.R) for first-stage differences. The historical `mvrnorm` draws can vary by platform.

## 2. Sensitivity to signal strength, sample size, dimension, sparsity and prevalence

**Question.** When is there enough information to correct a misleading direction? What changes when a smaller fraction of the sample has the event?

### Existing sweeps

The [sensitivity generator](../binomial_sensitivity/binom_sensitivity_lib.R) varies one factor at a time about $n=400,p=1000,q=.5$. M6 has $(s,h)=(4,2)$ and M7 has $(12,\sqrt{12})$. It uses $h=h_0 2^{k/2}$ with $k=-4,\ldots,3$, $n\in\{100,150,200,300,400,600,800\}$ and $p\in\{50,100,250,500,1000,2000\}$. The field `snr` stores $h^2$. Each model contributes $8+7+6-2=19$ unique settings.

Retain the 7,600 replicate records, including the 54 setting–replicate pairs with warnings. In M7, conflict recovery by univariate SUNI rose from 0% at $n=100$ to 68.5% at $n=400$ and 99% at $n=800$. At $n=800$ the lasso-pilot adaptive method had lower mean `rpe_kl` than SUNI (0.0704 versus 0.1056). Across all 38 settings, the largest absolute difference in **mean** `rpe_kl` between SUNI and the refitted univariate adaptive lasso was 0.00571. The archived criteria cannot identify which $\tau$ was chosen.

### Proposed matched sweeps

Use Positive, Aligned and Conflict under the M7 covariance. Vary one row at a time and share the baseline across rows.

| Parameter | Proposed levels | Baseline |
|---|---|---|
| Signal SD $h$ | $\sqrt{12}\,2^{k/2}$ for $k=-4,-2,-1,0,1$ | $\sqrt{12}$ |
| Training size $n$ | 100, 200, 400, 600, 800 | 400 |
| Dimension $p$ | 100, 250, 500, 1,000, 2,000 | 1,000 |
| Support size $s$ | 4, 8, 12, 20, 32 | 12 |
| Prevalence $q$ | .10, .20, .50 | .50 |

Use $s/4$ active blocks. Update the support, covariance calculation, conflict indices and null groups together. Rescale at every $s$ to hold $h$ fixed. For the prevalence sweep, solve

$$
E_{Z\sim N(0,1)}\{\operatorname{logit}^{-1}(\gamma_0^*+hZ)\}=q
$$

by integration and root finding as in [simulate_binomial](../binomial_simulation_setup.R). At $h=\sqrt{12}$ the intercepts are approximately $-4.9962,-3.2754,0$. Use the target prevalence only for generation. Estimate the intercept from the training data, and score against the true intercept. Keep $n=400$ in this sweep so the 10% case has 40 expected events.

**Run size.** Each pattern gives $1+4(5-1)+(3-1)=19$ settings. Start with **57 settings**, plus all three baselines with independent nulls for **60 unique settings**. In those three controls, keep the same correlated four-signal blocks and generate every null independently. Thirteen settings match the original M7 signal, $n$ and $p$ sweeps. The other 47 require new designs. All three correlated baselines also serve Study 1. If dependence on null correlation is substantial, repeat the remaining 54 settings with independent nulls, giving 114 total.

**Pairing.** The M6 and M7 benchmark files used 100 test rows and drew folds after simulating those rows. Their replicate IDs refer to different draws from the sensitivity files, even for the same seed. Never join the two archives by seed alone.

Extend `master_data()` and `setting_data()`. Preserve the original 800 by 2,000 training draw, 1,000 test rows and uniform draws for outcomes and fold order. Reuse the same $X$ and uniforms across patterns. Construct $Y_i=1\{U_i<\pi_i^*\}$ and stratify the folds again whenever $Y$ changes. Hold the resulting folds fixed across methods. For independent-null controls keep the signal columns and replace only the null columns using a separate random stream.

Plot absolute excess deviance, error relative to the training-prevalence predictor, conflict recovery and false positives. Along the prevalence sweep add probability calibration and event counts. For Conflict, add $n=1{,}000,q=.20$ as a supplementary check. This matches the 200 expected events at $n=400,q=.50$ and shares the prevalence of $n=400,q=.20$. These contrasts help assess how much of the loss under imbalance tracks event count. Generate the extra rows separately so the archived master draw is unchanged.

### A small binomial-specific stress test

The [observed classification results](../../binomial_true_data/results/raw.csv) give a reason to check extreme predictions. In the historical runs, univariate SUNI with `standardize = FALSE` had higher mean test deviance than lasso on 27 of 29 datasets using common successful splits. On mushroom the means were 0.202 and 0.0042. These results alone cannot establish why the fits differ.

At M6 dimensions use the same four continuous signals and replace the last 100 independent nulls by independent Bernoulli indicators with frequencies .50 or .02. Center and scale by their population means and SDs. Compare both with the original continuous nulls at $q=.50$ and repeat the three cases at $q=.10$. Keep $h=2$ and share outcomes within each prevalence. This six-case diagnostic includes the M6 baseline and is separate from the 60 settings above. Record constant columns, one-class indicator levels, univariate nonconvergence, extreme fitted logits, largest individual log losses and selected rare nulls. Include `standardize = TRUE` as a diagnostic of removing guide magnitudes.

## 3. Robustness to incorrect priors

**Question.** How much harm comes from pointing an effect the wrong way, and how much comes from reducing shrinkage for the wrong predictors?

The [earlier robustness study](../sign_prior_robustness/README.md) used Gaussian outcomes throughout. Reuse `make_priors()` and its rounding rules from the [linear tasks](study3_incorrect_priors/linear/tasks.R). Use the three Study 2 baselines **Positive, Conflict and Conflict with independent nulls**, then repeat Conflict at $q=.10$. These four designs all have $s=12$ and reuse the core fits. Draw the following labels once per replicate and share them across interfaces and tuning rules.

| Prior | Construction for 12 signals |
|---|---|
| `none` | No supplied labels. Use ordinary univariate SUNI. |
| `true` | Supply each active coefficient's correct sign. |
| `flip25`, `flip50`, `flipall` | Label every signal, reversing 3, 6 or all 12 randomly chosen signs. |
| `noise` | Give independent random signs to all 988 nulls and leave the signals unsigned. |
| `mix` | Label six signals, reverse two of those labels and assign random signs to 12 nulls. |

Use `half`, `true_noise`, `random` and `flipall_noise` for supplementary checks. The exact support is oracle information even if every label on it is backwards. Compare `flipall` with `true` to hold the list fixed, and compare `noise` with the smaller irrelevant list in Study 4B to see how the number of false leads matters.

### Compare three ways of using the same labels

1. **Directions only (`sign`).** In each training fold compute the marginal logistic slope $b_j$ and set $m_j=b_j\operatorname{sd}(X_j)$. Supply $d_j|m_j|$ for a labeled predictor and $m_j$ otherwise, with `prior.scale = "standardized"` and `prior.anchor = "median"`. Follow [sign_prior_fun and cv_suni2D_foldprior](../../sign_prior_data/sign_data_lib.R). Check the effective magnitudes and $\tau=0$ predictions against plain univariate SUNI at identical $\zeta$ values, especially under separation. A numeric vector computed once from all responses would leak the validation outcomes.
2. **Directions and relevance (`max`).** Supply $+1$ or $-1$ on labeled predictors and zero elsewhere, with `prior.anchor = "max"`. The labeled predictors receive the maximum anchor and the others fall back to their marginal fits. Those weight changes persist at $\tau=0$.
3. **Limit the extra penalty (`max_sp`).** Keep the same weights as `max` and set `sign.penalty = "prior"`. Only supplied labels receive the extra directional penalty. Skip this variant with no labels and collapse duplicates when all predictors are labeled.

Compare each fit to both the no-prior fit and its own $\tau=0$ path. Report CV-minimum and 1-SE differences separately. Among deliberately mislabeled signals, count how many keep their true sign, become zero or follow the wrong label. Also report violations of supplied labels on null predictors. A low violation count can result from dropping variables.

### A naturally incorrect domain sign

Use `Pima_fit_real` from the [semi-synthetic panel](../sign_baseline_panel/results/semisynth22_rows.csv.gz). Train on 266 of 532 actual rows with seven nonzero fitted logistic coefficients. The [seven domain signs](../../sign_prior_data/sign_priors.csv) are positive. The fitted coefficient for `bp` is negative. Compare the documented labels with the oracle signs at fixed marginal magnitudes. The two input vectors differ at exactly this coordinate.

In 100 historical replicates, at SUNI's 1-SE choice the domain-guided fit followed the wrong label in 21 cases and omitted the signal in 79. The oracle-guided fit retained the negative coefficient in 27 and omitted it in 73. Their mean excess deviances were 0.03139 and 0.03128. This is a case where the coefficient decision changes much more visibly than prediction. The truth here comes from a fitted model and simulated responses. It does not establish the sign of an effect in the observed population.

## 4. Benefits of informative priors

### 4A. Are targeted directions worth more than broad coverage?

Use Aligned, Conflict, Conflict with independent nulls and Conflict at $q=.10$. Start from the same data and folds as Studies 2–3. Use the directions-only interface throughout. Randomly order the 12 active predictors once per replicate, and supply their correct signs in nested sets of size 0, 3, 6, 9 and 12. Reuse the no-prior and full-coverage fits. Reuse a half-coverage fit only if the actual subset agrees.

In Conflict, also correct just the three population conflicts. Compare with three random labels at the same cost. Record the number of supplied labels that actually change a training-sample direction. This distinguishes a useful correction from confirming a direction the fit already had. Both the coverage and targeting experiments use oracle knowledge.

### 4B. How accurate must a relevance list be?

Adapt the [linear relevance experiment](study4_informative_priors/linear/tasks.R) to Aligned and Conflict at the matched baseline. Repeat a smaller set of comparisons for Conflict at $q=.10$. Before drawing the response, sample a favored set $G$ using independent random orderings of the signals and nulls. Use the same orderings for every row and the same $G$ for every $L$.

| List | Favored signals | Favored nulls | Missed signals |
|---|---:|---:|---:|
| Complete and precise | 12 | 0 | 0 |
| Slightly overinclusive | 12 | 6 | 0 |
| Broad and complete | 12 | 12 | 0 |
| Slightly incomplete | 10 | 0 | 2 |
| Incomplete with false leads | 10 | 12 | 2 |
| Narrow and precise | 6 | 0 | 6 |
| Narrow with false leads | 6 | 6 | 6 |
| Irrelevant | 0 | 12 | 12 |

Supply **nonzero standardized magnitudes on all predictors**, $L$ inside $G$ and 1 outside, with $L\in\{1,\sqrt{\log p},2\sqrt{\log p}\}$ and the maximum anchor. Zeros outside $G$ would invoke the marginal fallback and normalization could cancel the intended multiplier. Check the realized ratio after anchoring. Fit $L=1$ once per direction scheme, since the list then has no effect. Retain ordinary univariate SUNI as a distinct reference.

For each list, use first the training sample's marginal directions, then oracle directions on signals and the same marginal directions on nulls. Recompute all marginal components inside folds. Keep tie handling fixed across $L$ so an exactly zero slope cannot silently turn a proposed nonzero magnitude into a fallback. For the smaller imbalance comparison use the $(12,0),(12,12),(6,0),(0,12)$ rows.

Use the matching $\tau=0$ column to compare broad coverage against precision at fixed direction policy. Then measure the incremental effect of tuning $\tau$. Separate retained signals inside and outside $G$, false positives inside and outside $G$, and selections of nulls sharing an active block. As a further check in M7, draw six favored nulls from the 18 correlated proxies versus six from inactive blocks, keeping all 12 signals favored. Random sampling from 988 nulls seldom tests that particular mistake.

Theorem 4 in Section 4.3 motivates the choice of lists and $L$. Its Gaussian bound does not establish a logistic CV ranking. In the manuscript's logistic appendix (`app:logistic`), curvature depends on $\pi_i^*(1-\pi_i^*)$ and the penalties satisfy additional conditions. Record the mean of this quantity as an indicator of how extreme the probabilities are. It cannot verify a restricted curvature assumption.

### 4C. Domain signs on observed predictor rows

Use [the five binary CSVs](../../sign_prior_data/data/binomial/) with [their sign labels](../../sign_prior_data/sign_priors.csv). The [truth generator](../../sign_prior_data/simulation/make_sim_designs.R) crosses three truths with two signal levels. `fit` uses logistic regression with a ridge fallback, `sparse` refits the lasso 1-SE support, and `theory` imposes supplied signs and rescales the logit variation. The `strong` level doubles slopes. The intercept preserves the dataset prevalence. Keep `theory` separate because the domain directions are correct by construction.

[sim_rep](../../sign_prior_data/simulation/sim_lib.R) samples half the rows, rounded down, simulates new training outcomes and scores probabilities on the other half. It stratifies the ten CV folds after generating $Y$. The archived 100 replicates for each of 30 designs already support a domain-versus-oracle comparison. To add fits, recover the original prepared matrices and `sim_designs.rds` or reconstruct them with [prepare_sign_data.R](../../sign_prior_data/prepare_sign_data.R) and the truth generator in a working copy. Preserve the full design order because the seed depends on its index. Verify coefficients, intercepts and a few original scores before joining rows. The CSV inventory alone lacks the complete truths.

**Historical examples from the [panel rows](../sign_baseline_panel/results/semisynth22_rows.csv.gz).** The table reports mean excess deviance. Differences are paired directions-only SUNI minus plain SUNI with the same selection rule. The last column gives the Monte Carlo SE of the difference.

| Design and rule | Plain | Domain directions | Domain signs with max anchor | Difference (SE) |
|---|---:|---:|---:|---:|
| SwissLabor fitted, CV min | .01966 | .01876 | .01834 | −.00091 (.00034) |
| SwissLabor fitted, 1-SE | .04345 | .01848 | .01808 | −.02497 (.00108) |
| CreditCard sparse, CV min | .01620 | .01659 | .01366 | +.00039 (.00082) |
| CreditCard sparse, 1-SE | .01712 | .03491 | .01430 | +.01778 (.00233) |

Both use `real` signal strength. SwissLabor has 436 training rows and seven correctly labeled signals. At 1-SE, mean correct retention rose from 4.37 to 6.62 and reversals fell from 0.44 to zero. CreditCard has 659 training rows, nine predictors and seven signals. All six supplied labels hit signals correctly, yet the directions-only 1-SE fit had higher error. Check the selected penalties, influential predictions and nonconvergence before explaining this loss. Report all five datasets, including mroz, Pima and HMDA, in the supplement.

Check failures by **replicate**, counting the two selection rules once. For example, in `HMDA_fit_real` the panel has 29 failed univariate adaptive fits and one failed lasso-pilot adaptive fit out of 100. Report successful pairs for each comparison. [task_semisynth22.R](../sign_baseline_panel/task_semisynth22.R) documents how the archived methods were scored.

## 5. The Rashomon region under logistic loss

**Question.** Among models with similar validation deviance, can stronger directional guidance reduce actual reversals while retaining useful effects? What is the cost in out-of-sample deviance and false positives?

The [earlier grid search](../binomial_sign_conflict/README_sign_conflict.md) found little benefit from intermediate $\tau$ at the prediction minimum. In the sensitivity M7 baseline, the univariate SUNI minimum had **zero active reversals** across 200 replicates, despite almost one omission per replicate. M7 is a useful check for loss of genuine conflicts under sign constraints. It offers little scope to demonstrate fewer reversals.

| Design | Role | Settings |
|---|---|---|
| M7 | Check the cost of forcing incorrect marginal signs | Reuse the matched baseline and its plain, targeted and fully corrected guides. |
| Logistic mixD | Create both a cost to sign constraints and a cost to extra shrinkage | $n=500,p=60,s=38$, $h=2$ and $\sqrt{12}$, $q=.50$. New binary responses. |
| `mroz_fit_real` | Study partial domain coverage on real rows | 376 training rows, 13 signals, six domain labels. Univariate SUNI averaged 0.76 reversals at the historical CV minimum. |

For logistic mixD, reuse the [block specification](../linear_sign_rashomon/sign_rashomon_settings.R). Use two four-signal blocks with $\rho=.5$ and coefficients $2(1,1,1,-1)$, three five-signal blocks with $\rho=.95$ and $(1,.5,.5,.5,.5)$, 15 independent weak signals of size .4 and 22 independent nulls. Rescale the whole vector to $h$ as in Study 1. Draw Bernoulli outcomes. Compare plain and oracle-corrected marginal directions. For mroz include the documented partial labels.

### Define one region before examining test loss

1. On the plain univariate grid find the CV minimum along each endpoint, $\tau=0$ and $\tau=\infty$. Take the lower of the two losses as reference, breaking ties toward zero. Add **one CV SE at that reference**. Use the same cutoff for all cells and guides on these folds. Also show half an SE as a sensitivity check.
2. Compare the endpoint minima, the largest eligible $\zeta$ on the zero path, the full-grid CV minimum, the package's own sign-guided 1-SE choice and the anchored choice. Mark whether each selection lies inside the shared region. Report a missing endpoint or empty eligible set explicitly.
3. Adapt [analyze_suni and anchored_rule](../linear_sign_rashomon/sign_rashomon_lib.R) and [get1seZT](../../../R/utilities.R). The anchored search keeps $\zeta$ and the effective negative threshold at least as large as at its anchor. It favors the largest fraction of the way to sign saturation, then smaller $\zeta$, then larger $\tau$. Anchor the plain grid at the better endpoint and a supplied-direction grid at its own $\tau=0$ minimum under the plain cutoff. Check eligibility explicitly before retaining any fallback.
4. Use held-out probabilities for evaluation only. Label any cell chosen using truth or test performance as an oracle diagnostic. A one-SE region describes a CV tolerance and does not establish equal population risk.

For each active reversal at the plain $\tau=0$ minimum, follow that same coefficient to a correct nonzero sign, deletion or continued reversal. Count newly reversed signals, correct effects lost, previously omitted conflicts recovered and false positives separately. In particular, a negative M7 signal that is estimated negative violates the population marginal direction **and is correct**.

Plot CV deviance, excess test deviance, correctly retained signals, reversals and false positives over the grid. Outline the common region and mark the rules. Pair the figure with a transition table across replicates. Pilot 20 replicates to check event counts and grid coverage. If reversals are rare, report that limitation and emphasize omissions. Use fresh replicates to confirm any design chosen after screening.

## Common fitting and evaluation protocol

### Methods and tuning

Use the core methods below in all five studies. Run the costly guide variants once per dataset and fold assignment. The [linear panel](common/linear/paper_lib.R) supplies the method names, recorder and output layout. The [binary sensitivity code](../binomial_sensitivity/binom_sensitivity_lib.R) and [baseline routines](../sign_baseline_panel/panel_lib.R) supply the logistic fits.

| Method | Specification |
|---|---|
| Lasso | `cv.glmnet(family = "binomial")`, deviance, shared folds. Include a predictor using the training prevalence as a null reference. |
| Adaptive lasso | Univariate logistic and CV-lasso pilots refitted in every training fold. Use `ada_cv_binom()` for the minimum or the panel's `ada_panel()` to obtain both selection rules. Request 200 penalties down to $10^{-6}\lambda_{\max}$ and save the actual path reached. |
| uniLasso | Include `loo = TRUE` as the primary comparison and `loo = FALSE` as a diagnostic. Preserve the package implementation and record its first-stage handling. |
| Asymmetric lasso | Adapt `asym_cv()` to logistic deviance on $[X,-X]$, nonnegative coefficients and penalty factors $(t,1-t)$ for $t=.05,.10,\ldots,.95$. Subtract paired coefficients. Verify that $t=.5$ recovers logistic lasso at matching penalties. Label this a logistic adaptation. |
| SUNI | `beta = NULL`, `"lasso"`, `"enet"`, `"ridge"` and `"relaxed"`, plus the specified supplied guides. Save the first-stage tuning, fallback and anchor. |

**Historical names can mislead.** The adaptive rows in the two benchmark folders reuse full-data weights in the CV folds. In the sensitivity folder the fold-refitted versions end in `_hcv`. In the baseline panel the unsuffixed adaptive methods already refit. The sensitivity M6 error for the univariate adaptive fit was 0.2223 with reused weights and 0.0534 with refitting. The two implementations also differ in path construction. Preserve those distinctions when attributing gains. Add LOO uniLasso to the binary semi-synthetic panel, which contains the non-LOO version.

1. **Pin the build.** The [package source](../../../DESCRIPTION) reports sulnet 0.5.2 at commit `4a46968`. The local default R library reported 0.5.1 during planning. Build from the pinned source and record the loaded version, commit, R, glmnet and uniLasso versions in every run. The historical benchmarks and sensitivity study used 0.4.0 and the sign baseline panel used 0.4.2. Treat their SUNI rows as historical until verified. The [formal data-prior comparison](../data_prior_weights/prior_lib.R) used the defaults of its own build. Check lasso and elastic-net anchors explicitly before carrying those fits forward.
2. **Share ten stratified folds.** Use $Y=1$ as the event and an unpenalized intercept. Check class counts in outer and inner training sets, record infeasible fits, remove training-constant columns and restore their coefficients as zeros. Refit preprocessing and response-derived guides inside training folds. For inner CV use the remaining fold labels. Keep the test set out of all tuning.
3. **Use a prespecified grid.** For the main panel use [cv.suni2D](../../../R/cv.suni2D.r) with `family = "binomial"`, `method = "zeta_tau"`, `pred.loss = "loss"`, `standardize = FALSE`, `tau.grid = "rectangular"`, 100 $\zeta$ values, 20 $\tau$ values and `lambda.factor = 1e-4`. Every training fold refits the same numerical grid as its full fit. Use [current prior controls](../../../R/priorFit.R), including the CV-minimum first stage, `lambda2 = 0.01` for elastic net and univariate fallback. The [current anchors](../../../R/suni2D.r) are maximum for lasso, elastic net and ridge, and none for relaxed lasso.
4. **Bridge to the archive.** On a few M4, M6 and M7 replicates, compare the current grid with the former $\zeta_{\max}$ times `c(1e3, 10^seq(0, -3, by = -0.25), 0)` grid, matching the historical $\zeta$ range too. Its largest finite value needs a saturation check. The old scripts also call `sum_rate`, which the current interface no longer offers. Extract the generators and scoring functions instead of running the historical drivers unchanged.
5. **Keep endpoints and both rules.** Report CV minima for the primary benchmark and both minima and 1-SE choices for Studies 3–5. Save `tau0`, `tau0_1se` and `tauInf` from each guide's grid, even if an endpoint was never selected. The hard endpoint uses that guide's directions. It differs from fitting LOO uniLasso. If the automatic grid collapses to zero, flag the case and explicitly fit the hard path on all folds if its CV loss is required.
6. **Check numerical limits.** For Study 5 also fit `tau.grid = "negative_threshold"` with 20 positions. Compare with a longer $\zeta$ path of about 150 values down to $10^{-6}\zeta_{\max}$ on the same draws. Record boundary selections, unavailable cells and early stopping by fold. Exclude a cell if any fold or the full fit failed to compute it. Distinguish logistic path termination from sign saturation. Classify selected $\tau$ as already compatible at zero, zero with a binding constraint possible, interior, saturated or unknown using `tau.sat`.
7. **Keep loss conventions explicit.** [SUNI's binary CV](../../../R/cv.sunilogpath.R) clips logits at $\pm\log(10^5-1)$ and uses per-observation SEs. The adaptive panel uses fold-level SEs. Preserve native rules, and use one loss, clipping rule and SE convention for a shared region. Use SUNI's per-observation convention there. Recompute comparable out-of-fold losses before testing any external method against that cutoff.

### Prediction and selection metrics

Use **mean excess deviance** as the primary out-of-sample probability score for new simulations. For each held-out row let $K_i$ be the Bernoulli KL divergence from $\pi_i^*$ to $\hat\pi_i$, and let $H_i$ be the entropy at $\pi_i^*$. Include both intercepts in the logits.

| Quantity | Definition and use |
|---|---|
| Excess deviance | $2\overline K$. The binary panel's `err` uses this scale with probabilities clipped to $[10^{-12},1-10^{-12}]$. Use stable log probabilities from the logits for new fits and reproduce the clipped convention separately when checking the archive. |
| `rpe_kl` | $\sum_i K_i/\sum_i H_i$ in [compare_binom.R](../compare_binom.R). The manuscript's relative negative log-likelihood is one plus this value on the same test distribution. Report the denominator since it shrinks for extreme probabilities. |
| `rr_kl` | $\sum_i K_i/\sum_i K_{i,\mathrm{null}}$, using the training prevalence on the same test rows. One means equal risk to the null fit. Flag near-zero denominators. |
| Classification | Expected excess error at threshold .5, with ties counting half. The panel's `err2` is absolute. `rpe_class` divides by the mean Bayes error. Also report sensitivity and specificity at .5 for imbalance. |
| Probability calibration | Report the mean predicted minus true probability, mean squared probability error (excess Brier score) and a plot of mean true versus predicted risk in common probability bins. Include bin counts. |

If exact test logits can be regenerated, recover the original excess deviance as $2\bar H\,\mathrm{rpe\_kl}$ **within each replicate**. Multiplying two across-replicate means is generally incorrect. With only the saved relative scores, leave them on their original scale. For comparison with the logistic appendix, separately record the training-design symmetrized divergence $n^{-1}\sum_i(\hat\pi_i-\pi_i^*)(\hat\eta_i-\eta_i^*)$ and squared error including the intercept.

Also report slope SSE, relative slope SSE, support size, TPR, FPR, false positives and exact signed support recovery. A successful exact recovery must exclude every null. For real predictor rows also report slope errors weighted by predictor variances. Count correct, omitted and reversed active coefficients separately. Their sum must be $s$.

**Recoverable sign counts.** The archived `sign` criterion includes correctly estimated nulls. For each raw row, compute

$$
\mathrm{TP}=s\,\mathrm{tpr},\quad
\mathrm{FP}=(p-s)\,\mathrm{fpr},\quad
C=p\,\mathrm{sign}-(p-s-\mathrm{FP}).
$$

Then $C$ signals are correct, $s-\mathrm{TP}$ omitted and $\mathrm{TP}-C$ reversed. Check integer counts before rounding. These identities and $\mathrm{TP}+\mathrm{FP}=\mathrm{support}$ hold in all eleven benchmark arrays and all 38 sensitivity arrays. Individual transitions require coefficient vectors. Save them in Studies 3–5.

## Suggested presentation and execution order

| Study | Main paper | Supplement |
|---|---|---|
| Benchmark | Eight settings with probability loss, sign recovery and false positives | Original eleven settings, screening history and grid comparison |
| Sensitivity | Matched signal, prevalence and sample-size curves | Dimension, sparsity, independent nulls, rare indicators and original sweeps |
| Incorrect priors | Deterioration by flip rate and interface, with matched $\tau=0$ controls | Mixed and irrelevant lists, Pima and both selection rules |
| Informative priors | Targeted versus random directions and coverage versus false leads | All list sizes, both signal levels and five real-row datasets |
| Rashomon | One region and a coefficient transition table if events suffice | Other settings, tolerances, endpoints and longer paths |

- [ ] Export the local replicate arrays and build a separate manifest. Validate matched lasso, adaptive, uniLasso and SUNI fits on a small seed set before combining results.
- [ ] Freeze versions, grids and seeds. Keep legacy replicate IDs 1–200 for archive extensions and 1–100 for semi-synthetic reconstructions. Use separate random streams for labels, lists and any extra test rows.
- [ ] Start with the eight benchmarks and the Study 3–4 contrasts on the matched baselines. Aim for 200 paired replicates per new setting and 1,000 independent test rows per Gaussian-predictor replicate. For archived benchmarks with only 100 test rows, reproduce that score first. A larger test set requires new predictions from the fitted models.
- [ ] Complete the 60 sensitivity settings, reusing shared baselines. Run the additional imbalance and rare-indicator checks separately. Preserve the full sensitivity master dimensions when regenerating old seeds.
- [ ] Reserve fresh seeds 1001–1200 for confirmation of screened designs such as M7 and M10 and for the formal Rashomon examples after pilots. Keep these summaries separate from the original runs. Increase to 500 replicates if needed for rare sign events.
- [ ] Save per-replicate scores, fold assignments, guide diagnostics, selected penalties, warnings, failures and timing. Report mean paired differences, their Monte Carlo SEs (SD of paired differences divided by the square root of the successful pair count) and the count itself. Keep CV SEs separate.

**Priority.** Establish what the directional penalty adds beyond the same weighted fit at $\tau=0$, especially for targeted signs under imbalance. The archived sweeps already give considerable evidence about ordinary prediction. The new comparisons should show when signs help, when they suppress genuine effects and what happens to predicted probabilities in each case.
