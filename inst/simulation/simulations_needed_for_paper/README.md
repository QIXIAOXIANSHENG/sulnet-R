# Linear simulations needed for the SUNI paper

**Planning document · 21 December 2026**

This is a handoff for work in the **sulnet** package. It describes the proposed Gaussian simulation section of the paper, records selected results from earlier studies, and identifies the simulations still needed. The numerical tables below are historical results. The expanded comparison has yet to be assembled and run.

The main scientific distinction is between knowing **which predictors matter** and knowing **which direction their effects should take**. Guide magnitudes control baseline shrinkage. Guide directions determine which side receives the extra penalty. The five studies below examine both kinds of information and connect the simulations to Sections 4.1–4.3 of the manuscript.

## What to reuse and what to run

Start by building a manifest of existing results. Record the generating mechanism, setting, replicate ID, seed, folds, package version, method, prior, tuning grid, selection rule, metric definition and source file. Mark each comparison as reusable, requiring a missing fit, or requiring a new simulation. Copy suitable results into a separate working area under this folder, preserving the original study folders and recording provenance.

| Study | Starting point | Work still needed |
|---|---|---|
| 1. Benchmarks | [linear_tuned](../linear_tuned/README.md) and [matched sensitivity](../linear_matched_sensitivity/README.md) | Add B1, modify B2, check the other generators and fill in the common method panel. |
| 2. Sensitivity | [Matched generator](../linear_matched_sensitivity/matched_sensitivity_lib.R) and [saved summaries](../linear_matched_sensitivity/results/main/matched_summary.csv) | Reuse the SNR, sample-size and dimension designs. Add the sparsity sweep, missing methods and diagnostics. |
| 3. Incorrect priors | [Sign-prior robustness](../sign_prior_robustness/README.md) and [baseline panel](../sign_baseline_panel/README.md) | Check the existing Model 6 and CPS1985 results. Add the positive and correlated-null cases and complete the method panel. |
| 4. Informative priors | [Robustness prior generator](../sign_prior_robustness/robust_lib.R) and [real-row simulations](../../sign_prior_data/simulation/) | Reuse full and half coverage where compatible. Add intermediate coverage, targeted signs and the two-level Theorem 4 study. |
| 5. Rashomon region | [Designed simulations](../linear_sign_rashomon/README.md), [grid follow-up](../linear_sign_rashomon/followup/README.md) and [real-correlation pilot](../linear_sign_rashomon/semisynth/README.md) | Complete the mixD comparison. Confirm the two selected pilot designs with fresh replicates and a longer grid. |

**Reuse rule.** A shared model number or similar mean RPE is insufficient for a paired comparison. Check that the training data, truth, folds, evaluation target and fitting conventions match. If the data can be regenerated exactly, verify a few archived fits before adding missing methods. Where those checks fail, rerun the affected comparison together. Keep archived pilot results separate from confirmation runs.

The package sources at the time of planning identify sulnet 0.5.2. Earlier studies used multiple versions. Check [suni2D](../../../R/suni2D.r), [cv.suni2D](../../../R/cv.suni2D.r), [prior fitting](../../../R/priorFit.R) and the [1-SE selector](../../../R/utilities.R) before deciding which results transfer.

## 1. Benchmark simulations

**Question.** How competitive is SUNI across conventional regression problems, including settings favorable to other methods?

Use seven representative settings in the main comparison. Here $s$ is the number of nonzero coefficients.

| ID | $n$ | $p$ | $s$ | SNR | Design |
|---|---:|---:|---:|---:|---|
| B1 | 200 | 500 | 12 | 3 | Independent Gaussian predictors with heterogeneous coefficients and random signs. New control. |
| B2 | 100 | 200 | 15 | 3 | Modified linear_tuned Model 1. Independent signal and null blocks, each AR(1) with correlation parameter 0.5. |
| B3 | 100 | 30 | 6 | 1 | uniLasso homecourt, linear_tuned Model 5. |
| B4 | 200 | 500 | 12 | 3 | Positive blocks, $(1,1,1,1)$. Matched setting `clean_positive`. |
| B5 | 200 | 500 | 12 | 3 | Mixed signs with aligned marginal directions, $(1,1,-1,-1)$. Matched setting `clean_aligned`. |
| B6 | 200 | 500 | 12 | 3 | Sign-conflict blocks, $(1,1,1,-1)$. Model 6 or the matched `clean_conflict` design, subject to evaluation conventions. |
| B7 | 400 | 1000 | 12 | 3 | AR(1) sign conflict with correlation parameter 0.8, linear_tuned Model 10. |

- **B1.** Draw the nonzero magnitudes independently from $U(0.5,1.5)$ and the signs independently with equal probabilities. Rescale to the target SNR.
- **B2.** Use five coefficients each of relative size 2.5, 1.5 and 0.5. Redraw the design and calibrate the noise to SNR 3.
- **B3.** Preserve the two-stage response construction in [linear_tuned_simulation.R](../linear_tuned/linear_tuned_simulation.R). The effective coefficients are products of the initial sparse coefficients and first-response marginal slopes.
- **B4–B6.** Generate three independent four-predictor blocks with equicorrelation 0.5. All nulls are independent. Repeat the indicated pattern in each block before rescaling. B4 has strong, correctly signed marginal associations. In B5 cancellation weakens the associations even though their signs are correct. In B6 the negative coefficient has a positive population marginal slope, $-1+3(0.5)=0.5$, before rescaling.
- **B7.** Repeat $(1,1,1,-1.5)$ at indices 1–4, 101–104 and 201–204. Keep the original sample-based noise calibration if reproducing Model 10. Record any change to population-based calibration as a new design.

### Evidence for keeping all three block patterns

The [matched summary](../linear_matched_sensitivity/results/main/matched_summary.csv) gives the following historical mean RPEs over 500 replicates at $n=200,p=500,s=12,\mathrm{SNR}=3$ with independent nulls.

| Method | Positive | Aligned mixed | Conflict |
|---|---:|---:|---:|
| Lasso | 0.238 | 0.831 | 0.640 |
| Adaptive lasso, lasso pilot | 0.185 | **0.236** | 0.466 |
| Adaptive lasso, univariate pilot | 0.134 | 0.906 | **0.459** |
| uniLasso, LOO | **0.125** | 0.992 | 0.643 |
| uniLasso, non-LOO | 0.262 | 0.969 | 0.893 |
| SUNI, univariate | 0.134 | 0.906 | 0.460 |

B5 is especially informative. Correct marginal directions can coexist with poor estimation when the guide magnitudes are weak. This motivates the other data-derived guides and the relevance experiment in Study 4.

### Original benchmarks for the supplement

Retain the original linear_tuned Models 1–10 as supplementary benchmarks, with their original labels and settings. Models 1–3 have high SNR, about 51 in Model 1. Model 4 has very small noise and substantial grid-boundary problems. Models 7–9 are related block-conflict designs. Models 1–4 reuse fixed training and test designs. For the new main comparison, redraw $X$ in every replicate and document how SNR is controlled.

There is an important selection issue in [linear_tuned_tables.R](../linear_tuned/linear_tuned_tables.R). Its displayed lasso and elastic-net guide rows minimize mean test RPE separately in each model over four and twelve prior configurations, respectively. These rows are exploratory. For a prespecified default comparison, inspect `prior_variants$raw` in `res_model<k>.rds` and the files in `reps_prior/`. The 0.5.2 default variants are `lasso_uni_min` and `enet0.01_uni_min` with the maximum anchor. The original main-run rows in `reps/` used the earlier anchor convention.

## 2. Sensitivity to SNR, sample size, dimension and sparsity

**Question.** When does each guide become informative, and when does CV relax the directional penalty?

Use the matched study as the primary starting point. The [older sensitivity study](../linear_sensitivity/README.md) is useful background on Models 1 and 6. The [matched run audit](../linear_matched_sensitivity/results/main/run_audit.csv) covers 240 unique settings with 500 replicates each, including one-factor sweeps and a factorial study. The historical matched study fixes $s=12$ and compares six methods.

| Parameter | Proposed levels | Baseline |
|---|---|---:|
| SNR | 0.75, 1.5, 3, 6, 12 | 3 |
| $n$ | 100, 150, 200, 300, 500 | 200 |
| $p$ | 100, 250, 500, 1000, 2000 | 500 |
| $s$ | 4, 8, 12, 20, 32 | 12 |

Vary one parameter at a time for each of the three coefficient patterns B4–B6 under both covariance designs.

- **Independent nulls.** Each active block contains four signals. The null predictors are independent.
- **Correlated nulls.** Use equicorrelated blocks of ten with correlation 0.5. Each active block has four signals and six nulls. Additional blocks contain only nulls.

Count the baseline once per scenario. This gives $1+4(5-1)=17$ unique settings per scenario, or **102 settings** over six scenarios. Of these, 78 have matching design points in the older SNR, $n$ and $p$ sweeps. The remaining 24 are new nonbaseline sparsity settings. The 78 overlapping settings still need compatibility checks and missing methods.

Vary $s$ by using 1, 2, 3, 5 or 8 active blocks of four. Update every place where the original generator assumes three active blocks, including covariance evaluation and conflict indices. Rescale the coefficients so that

$$
\gamma^{*\top}\Sigma\gamma^*=1,\qquad
\sigma^2=1/\mathrm{SNR}.
$$

Use paired designs, errors and folds wherever dimensions permit. Preserve the original seeds and random-number order at the existing baseline when reusing results. Reuse B4–B6 from Study 1 if they are identical.

In addition to prediction and estimation error, report the frequency of zero, interior and saturated sign penalties. Separate fits already satisfying all guide signs at $\tau=0$. In the [historical tau summary](../linear_matched_sensitivity/results/main/tau_summary.csv), the weakest sign penalty was selected in 1.4% of independent-null positive cases and 94.0% of independent-null conflict cases at the baseline. Check the actual grid before equating the historical weakest value with zero.

## 3. Robustness to incorrect priors

**Question.** How much does SUNI lose when the directions, the list of likely predictors, or both are wrong?

Use B4, B6, B6 with correlated nulls, and CPS1985 with its sparse semi-synthetic truth. For CPS1985, sample 267 training rows from the 534 observed rows, use 15 predictors and nine active coefficients, and retain the calibrated noise level with SNR about 0.52. The sparse truth uses the lasso 1-SE support refitted by OLS. See [robust_settings.R](../sign_prior_robustness/robust_settings.R) and [robust_lib.R](../sign_prior_robustness/robust_lib.R).

| Scenario | Existing key | Construction |
|---|---|---|
| No supplied prior | `none` | Univariate guides. |
| Correct | `true` | Correct signs for every signal. |
| Slightly incorrect | `flip25` | Reverse a random 25% of signal signs. |
| Half incorrect | `flip50` | Reverse a random 50% of signal signs. |
| Adversarial | `flipall` | Reverse every signal sign. |
| Irrelevant | `noise` | Give every null a random direction and leave signals unsigned. |
| Mixed | `mix` | Sign half the signals, reverse one-third of these signs, and give random directions to as many nulls as possible up to $s$. |

Use the original rounding and sampling rules for reproduction. Retain `half`, `true_noise`, `random` and `flipall_noise` as additional scenarios in the supplement where useful. Share the same corrupted directions across interfaces within a replicate.

Compare two implementations.

1. **Directions only.** Keep the absolute marginal slopes and replace the specified directions. Where no sign is supplied, retain the training sample's marginal direction. The existing `sign` interface builds $d_j|\mathrm{cor}(X_j,y)|$ in each training fold with the median anchor. At $\tau=0$ the marginal weights are unchanged.
2. **Directions and relevance.** Supply unit-magnitude signs on the specified subset and zero elsewhere with Algorithm 2's maximum anchor. Signed predictors also receive the lightest baseline penalty. The existing `max_sp` variant restricts the extra directional penalty to supplied signs and can be shown separately.

### Historical Model 6 results

These are mean RPEs over 200 replicates from [robustness rows](../sign_baseline_panel/results/robust_rows.csv.gz) and the [study summaries](../sign_prior_robustness/results/rules_summary.csv). The no-prior result is repeated as a common reference.

| Prior | Directions, CV min | Max anchor, CV min | Directions, 1-SE | Max anchor, 1-SE |
|---|---:|---:|---:|---:|
| No supplied prior | 0.465 | 0.465 | 0.599 | 0.599 |
| Correct | 0.466 | 0.179 | 0.467 | 0.179 |
| 25% flipped | 0.466 | 0.179 | 0.620 | 0.281 |
| 50% flipped | 0.465 | 0.179 | 0.619 | 0.279 |
| All flipped | 0.465 | 0.179 | 0.620 | 0.276 |
| Mixed | 0.466 | 0.357 | 0.616 | 0.496 |
| Random signs on all nulls | 0.474 | 0.900 | 0.579 | 0.876 |

With marginal magnitudes held fixed, CV-minimum prediction was stable under sign errors in this example. The maximum-anchor result of about 0.179 with every sign reversed reflects the information conveyed by naming the exact support. Favoring all 488 nulls instead led to RPE 0.900. These two effects should be reported separately. The inclusion of $\tau=0$ does not guarantee safety when the prior changes the baseline weights.

Report both tuning rules. In the archived CPS1985 robustness experiment, reversing two of nine signal directions with marginal weights raised mean 1-SE RPE from 0.0565 without a supplied prior to 0.1096. Track whether each mislabeled signal is retained with its true sign, omitted, or estimated with the wrong sign.

## 4. Benefits of informative priors

This is the main new experiment tying the simulations to Section 4.3. Study 4A holds guide magnitudes fixed. Study 4B controls the relative magnitudes explicitly.

### 4A. How much are correct directions worth?

Use B5, B6, B6 with correlated nulls, and BostonHousing2 with its sparse semi-synthetic truth. Give correct directions to a randomly chosen fraction of the signals,

$$
0\%,\quad25\%,\quad50\%,\quad75\%,\quad100\%.
$$

Use a random ordering of the active set within each replicate so that the covered sets are nested. Retain marginal guide magnitudes everywhere and use the training sample's marginal directions on unspecified predictors. In B6, add a targeted prior giving the correct directions only for the three signals whose population marginal signs are wrong. Compare it with the random 25% condition, which supplies exactly the same number of directions.

Label all experiments using knowledge of the simulated truth as oracle information. Separately show the documented domain signs for BostonHousing2. The observed matrix has 506 rows and 12 predictors. Each replicate trains on 253 rows with a newly simulated response. The sparse truth has eight active coefficients, one with an incorrect marginal direction. The ten domain labels cover all eight signals correctly and also label two null predictors.

**Archived BostonHousing2 sparse truth, realistic noise, 100 replicates.** These results use the actual predictor rows and simulated outcomes. They come from the [semi-synthetic panel](../sign_baseline_panel/results/semisynth22_rows.csv.gz), ID `BostonHousing2_sparse_real`.

| Fit | RPE | Correct signals | Omitted | Reversed | False positives |
|---|---:|---:|---:|---:|---:|
| Lasso, CV min | 0.0553 | 7.43 | 0.47 | 0.10 | 2.48 |
| Adaptive lasso, univariate, CV min | 0.0597 | 7.33 | 0.53 | 0.14 | 2.66 |
| SUNI, supplied directions only, 1-SE | 0.0502 | 7.54 | 0.46 | 0.00 | 1.30 |
| SUNI, supplied directions and max anchor, 1-SE | **0.0468** | **7.67** | **0.33** | **0.00** | **1.06** |

The mean paired RPE difference for direction-only SUNI at 1-SE minus adalasso_uni at its CV minimum was $-0.00945$, with Monte Carlo SE 0.00138. This is a useful example of the potential value of direction information alone. Show the corresponding matched-rule comparisons in the complete tables.

Source files include [truth construction](../../sign_prior_data/simulation/make_sim_designs.R), [replicate generation](../../sign_prior_data/simulation/sim_lib.R), [design inventory](../../sign_prior_data/simulation/results/sim_designs.csv) and [panel fits](../sign_baseline_panel/task_semisynth22.R).

### 4B. How much is imperfect knowledge of predictor relevance worth?

Use Theorem 4, “Imperfect information about predictor relevance,” in Section 4.3 of the manuscript. The LaTeX labels are `thm:favored` and `eq:guide-levels`. The manuscript source is `main/main.tex` in the separate paper repository. The earlier package theory outline is provisional.

Start with $s=12$ and the baseline dimensions of the matched designs. B6 and its correlated-null counterpart are natural starting designs. B5 can show whether favoring weak marginal signals helps. Give all predictors standardized priors with relative magnitudes

$$
|\tilde\beta_j|=
\begin{cases}
L,& j\in G,\\
1,& j\notin G,
\end{cases}
\qquad L\in\{1,\sqrt{\log p},2\sqrt{\log p}\}.
$$

**Implementation detail.** Supply nonzero magnitudes for all $p$ predictors, with magnitude one outside $G$. Giving every member of $G$ the same magnitude $L$ and supplying zeros elsewhere would let median normalization cancel that common multiplier. Under the two-level construction, Algorithm 2 gives relative guide magnitudes $BL$ and $B$ on standardized predictors. Verify that the ratio is $L$. The reference $L=1$ has equal magnitudes for all predictors. Keep ordinary univariate SUNI as a separate reference.

Construct $G$ externally, independently of the training noise, for the primary comparison. Choose signals and nulls within each category before seeing the simulated response. Use the same sets and signs across values of $L$.

| Information quality | Signals in $G$ | Nulls in $G$ | Overlooked signals |
|---|---:|---:|---:|
| Perfect relevance | 12 | 0 | 0 |
| Slightly overinclusive | 12 | 6 | 0 |
| Broad but complete | 12 | 12 | 0 |
| Slightly incomplete | 10 | 0 | 2 |
| Imperfect | 10 | 12 | 2 |
| Precise but incomplete | 6 | 0 | 6 |
| Highly incomplete with false leads | 6 | 6 | 6 |
| Irrelevant | 0 | 12 | 12 |

The precise six-signal row makes it possible to compare a narrow, accurate list against a broad list containing all 12 signals and 12 nulls. Also compare rows with the same number of covered signals and different numbers of favored nulls, and rows with the same number of favored nulls and different coverage.

For a prespecified $G$, the part of the Theorem 4(a) bound that depends on the set and on $L$ is

$$
s+|G\setminus S|+
\left(|S\setminus G|+\frac{|S\cap G|}{L^2}\right)\log p.
$$

At $L=\sqrt{\log p}$, each overlooked signal contributes $\log p$ and each favored null contributes one inside this expression. Each favored signal contributes one. Study whether broader coverage is worth the increased risk of false selections. Where $G$ is chosen using the fitting response, Theorem 4(b) instead charges a $\log p$ factor for each favored null. Keep response-selected sets separate from the external-list experiment.

Compare marginal directions with oracle-correct signal directions, using the same convention for null directions in both. Use marginal directions for unknown signs and recompute them inside each training fold. For each magnitude configuration include the matching $\tau=0$ fit. This separates the effect of favoring predictors from the incremental value of direction guidance.

Repeat a smaller subset of the comparisons at $p\in\{250,500,1000,2000\}$. Report predictive and coefficient error, false positives inside and outside $G$, and recovery of favored and overlooked signals. A smaller bound need not improve realized prediction or selection. The theorem uses a specific calibration of $\zeta$ and assumptions on $\tau$ and the design. Treat ordinary CV performance as an empirical investigation. If studying the theorem's calibration directly, report it as a separate experiment.

## 5. The Rashomon region

**Question.** Among models with comparable validation loss, can SUNI reduce sign reversals while retaining genuine effects? How do these choices affect out-of-sample prediction and false positives?

| Setting | $n$ | $p$ | $s$ | SNR | Construction |
|---|---:|---:|---:|---:|---|
| `mixD_snr5` | 500 | 60 | 38 | 5 | Designed Gaussian blocks with weak independent signals. |
| `p16_Computers_dense_norm1_n250_snr1` | 250 | 9 | 9 | 1 | Gaussian predictors with the Computers correlation matrix and a fixed dense normal coefficient draw. |
| `p12_equity_premium_macro_prior_unif1_n100_snr5` | 100 | 12 | 11 | 5 | Gaussian predictors with the equity-premium correlation matrix and theory-signed uniform coefficient magnitudes. |

Computers and equity premium use correlation matrices estimated from real data. BostonHousing2 and CPS1985 in Studies 3–4 retain the actual observed rows. In all four cases the outcomes used to evaluate true coefficient signs are simulated. Keep applications with observed outcomes separate.

### 5A. Controlled example at moderate SNR

The [mixD generator](../linear_sign_rashomon/sign_rashomon_settings.R) combines two four-variable conflict blocks with equicorrelation 0.5 and coefficients $2(1,1,1,-1)$, three five-variable collinear blocks with equicorrelation 0.95 and coefficients $(1,0.5,0.5,0.5,0.5)$, and 15 independent weak signals of size 0.4. The remaining 22 predictors are independent nulls. Rescale to unit signal variance. The weak independent signals make increasing baseline shrinkage costly.

Historical results over 200 replicates from the [same-grid summaries](../linear_sign_rashomon/results/summary_long.csv) are below. The adaptive path is the univariate SUNI grid's $\tau=0$ column. Both 1-SE comparisons below use the study's shared baseline tolerance.

| Selection | RPE | Correct signals | Reversed signals | False positives |
|---|---:|---:|---:|---:|
| Adaptive path, CV min | 0.134 | 33.22 | 1.70 | 11.81 |
| Adaptive path, 1-SE | 0.196 | 27.14 | 0.12 | 2.11 |
| SUNI, anchored 1-SE | 0.199 | 31.20 | 0.07 | 8.03 |

At similar prediction error to the adaptive path's 1-SE selection, anchored SUNI kept about four more correctly signed signals and six more false positives. Both 1-SE choices cost prediction error relative to the CV minimum.

The [coefficient transitions](../linear_sign_rashomon/results/sign_fate.csv) for `mixD_snr5`, method `plain_anch1`, are particularly important. Of the 340 reversed signals at the matched adaptive path's minimum, 315 became zero, 12 recovered their true nonzero sign and 13 remained reversed. The independently fitted adalasso_uni has a slightly different path and reversal count. Keep the denominators separate.

For context, the [full baseline panel](../sign_baseline_panel/results/rashomon_rows.csv.gz) gives mean RPE 0.114 for lasso at its CV minimum in this design. Report this competitive baseline alongside the comparison of sign-selection rules.

### 5B. Real-correlation examples and confirmation

The [screen and pilot](../linear_sign_rashomon/semisynth/README.md) examined 3,372 configurations and selected 16 for a pilot with 20 fresh replicates each. Preserve the selected correlation matrices and coefficient draws from [pilot_designs.rds](../linear_sign_rashomon/semisynth/results/pilot_designs.rds). Confirm the two named designs above with at least 200 fresh replicates per design, avoiding screen replicates 1–20 and pilot replicates 101–120. Disclose that the designs were selected through screening.

**Computers pilot, 20 replicates.** See the [pilot tables](../linear_sign_rashomon/semisynth/results/pilot_tables.md).

| Method | RPE | Reversed | Omitted |
|---|---:|---:|---:|
| Adaptive lasso, univariate, CV min | 0.046 | 1.05 | 0.35 |
| Adaptive path, 1-SE | 0.120 | 0.05 | 3.85 |
| SUNI, anchored 1-SE | 0.063 | 0.10 | 2.45 |
| SUNI with true directions, anchored 1-SE | 0.042 | 0.00 | 1.40 |

The Computers pilot is exploratory. The adaptive endpoint reached the smallest $\zeta$ in 45% of pilot fits. Test an extended grid using the [follow-up design](../linear_sign_rashomon/followup/README.md), which used 150 $\zeta$ values down to $10^{-6}\zeta_{\max}$. Check both endpoints and report the fraction of boundary selections.

### Selection rules and figure

- Reproduce the original empirical region using the smaller CV minimum of the plain grid's $\tau=0$ and $\tau=\infty$ endpoints, plus one SE at that reference. Keep the same cutoff when comparing the constrained paths and the two-dimensional search. See [analyze_suni](../linear_sign_rashomon/sign_rashomon_lib.R).
- Distinguish membership in that region, the study's anchored selection, the package's own CV minimum and sign-guided 1-SE selection, and each baseline's own 1-SE fit. Report the independently fitted adaptive lasso as well as the matched $\tau=0$ path.
- A grid member chosen using true signs or test error is an oracle diagnostic. Keep such results separate from practical CV choices. Check predictive differences on independent outcomes or with population risk.
- For every baseline reversal, track recovery to a correct nonzero sign, deletion and continued reversal. Also count newly introduced errors, correctly signed effects lost, and false positives. A coefficient set to zero counts as an omission.
- Plot validation loss, population prediction error, reversals, correctly retained signals and false positives over the grid. Outline the CV-eligible region and mark the endpoints, minimum and practical 1-SE selections. Include replicate-level summaries so the conclusions do not depend on a single illustrative surface.

## Common fitting and evaluation protocol

Run the same core methods in all five groups. Add externally supplied guides for the designated experiments. Reuse a method's results across prior variants when its inputs and training folds are identical.

| Family | Methods |
|---|---|
| Lasso | `lasso` |
| Adaptive lasso | `adalasso_lasso` and `adalasso_uni` |
| uniLasso | LOO and non-LOO |
| Asymmetric lasso | `asymLASSO` |
| SUNI with data-derived guides | Univariate (`beta = NULL`), lasso, elastic net, ridge and relaxed lasso |
| SUNI with supplied guides | Study-specific directions, relevance weights, or both |

[fit_methods_tuned.R](../linear_tuned/fit_methods_tuned.R) provides the closest existing panel, including asymLASSO. Add the relaxed-lasso guide. Consult [data_prior_weights](../data_prior_weights/README.md) for older pilot comparisons and verify all defaults against the current source.

### Replication and tuning

1. Aim for 200 paired replicates per new setting initially. Use 500 when differences are small or sign events rare. Keep existing 500-replicate results where compatible. If new methods cover only a subset, report paired comparisons on the common replicate IDs.
2. Use the same training data and ten CV folds for all methods in a replicate. Refit response-derived guides and adaptive weights on the training part of each fold, with inner CV as needed. Preserve the published uniLasso implementation and document any differences in first-stage CV handling.
3. Fit SUNI with `method = "zeta_tau"` and `standardize = FALSE`. Each fold reuses the same numerical full-data $\zeta$ and $\tau$ grid for that fit. Recompute any response-derived components of supplied guides inside the fold. The [robustness helper](../sign_prior_robustness/robust_lib.R) illustrates this for direction-only inputs.
4. Prespecify the prior controls and grid construction before evaluating performance. The original linear_tuned study used a rectangular grid. The robustness and primary Rashomon studies used the negative-threshold grid. Record and test these differences before combining results. Check whether a short path drives an apparent loss.
5. Report CV-minimum performance for the core comparison and both CV-minimum and 1-SE choices for prior and Rashomon studies where defined. State how each SE is computed. The historical baseline panel used fold-level SEs for several methods and per-observation SEs for SUNI. Use a common reference and SE convention for a shared-tolerance comparison.
6. For each supplied guide, include the corresponding $\tau=0$ fit with the same baseline weights. This isolates gains from the extra sign penalty. Distinguish this fit from independent adaptive-lasso implementations with different pilots or path grids.
7. Save replicate-level criteria, selected penalties, grid boundary flags, warnings, failures and method timings. Retain coefficient-level sign transitions for Studies 3–5. Store enough configuration and seed information to regenerate the data and folds.

### Metrics

For synthetic Gaussian designs with zero true intercept and known population covariance $\Sigma$, evaluate excess relative prediction error as

$$
\mathrm{RPE} =
\frac{\hat\gamma_0^2+
(\hat\gamma-\gamma^*)^\top\Sigma(\hat\gamma-\gamma^*)}{\sigma^2}.
$$

When evaluation uses held-out rows, average squared differences between predictions and the true conditional mean, divided by $\sigma^2$. Include the true intercept when computing the conditional mean. Label exact population and finite-test estimates separately. The manuscript's existing noisy-response definition adds one in expectation, so reconcile it with the package definition before moving results into the paper. See [compare_linear.R](../compare_linear.R).

Also report the following.

- Coefficient squared error and relative squared error $\|\hat\gamma-\gamma^*\|_2^2/\|\gamma^*\|_2^2$. State when errors are on standardized predictor scales.
- Correctly signed, omitted and reversed **active** coefficients. Their counts must sum to $s$. Overall sign accuracy can be dominated by correctly estimated zeros.
- False positives, selected support size and, where informative, exact signed support recovery. Exact recovery requires every null coefficient to be zero.
- Sign-penalty choices, including zero, interior, saturated, and cases already sign-compatible at zero. Report supplied-sign violations separately from disagreement with the truth.
- Paired mean differences and Monte Carlo standard errors, with the number of successful common replicates. Separate Monte Carlo uncertainty across simulations from the within-replicate CV standard error.

## Suggested presentation

| Study | Main paper | Supplement |
|---|---|---|
| Benchmark | Prediction table and estimation/selection table | Original ten settings and extra covariance designs |
| Sensitivity | One multi-panel figure for SNR, $n,p,s$ | Complete method comparisons and interactions |
| Robustness | Deterioration with sign errors and a misleading-relevance example | All incorrect, mixed and irrelevant prior scenarios |
| Informative priors | Direction-coverage figure and Theorem 4 table or heatmap | Additional $L,p$ and prior-quality combinations |
| Rashomon | One region figure and one transition table | Additional designs, tolerances and grid checks |

Prioritize Study 4 when planning new computation. Earlier benchmarks often put univariate SUNI close to adalasso_uni at the CV minimum. The main scientific opportunity is to quantify the separate value and cost of predictor relevance, direction guidance and the freedom to choose among comparably predictive models.

## Checklist for the package project

- [ ] Inventory archived scenarios, replicate IDs, settings, methods and metric definitions. Identify exact matches and missing fits.
- [ ] Freeze the comparison panel, prior controls, random seeds, grid definitions, evaluation metrics and selection rules.
- [ ] Verify a small sample of regenerated data, folds and archived results before launching larger jobs.
- [ ] Complete the seven benchmarks and the 102 sensitivity settings, deduplicating common baselines.
- [ ] Complete the robustness and informative-prior experiments, including equal-magnitude and $\tau=0$ controls.
- [ ] Confirm the two selected real-correlation designs on fresh replicates and check path endpoints.
- [ ] Produce reproducible paired summaries, figures, failure counts and a record of which rows were reused or rerun.

For additional context, consult the [simulation narrative](../paper_notes/linear_sign_rashomon.md), [baseline table generator](../sign_baseline_panel/report_tables.R), [robustness review](../sign_prior_robustness/REVIEW_FINDINGS.md) and [Rashomon review](../linear_sign_rashomon/REVIEW_FINDINGS.md).
