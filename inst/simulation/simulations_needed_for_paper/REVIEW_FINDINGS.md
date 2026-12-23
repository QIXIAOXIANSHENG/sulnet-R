# Review of the five Gaussian simulation studies

**Follow-up.** This is the original review. The [numerical checks and revised results](NUMERICAL_CHECKS.md) describe the corrections, additional refits and remaining limitations.

Reviewed 21 December 2026 against [the plan](README.md), [the implementation notes](IMPLEMENTATION.md), the study scripts, the package at `4a46968`, and the local results. I treated extra generating settings as intentional. The separate binomial plan is outside this review.

**Verdict.** The generators, pairing, guide construction, and main prediction and sign metrics check out. I would keep the simulations. Before using the tables in the paper, fix the Study 5 transition counts and the common τ = ∞ labels, and check numerical accuracy when attributing small changes to sign information. The existing scripts, archived files, and production results are unchanged. The [review folder](review/) contains independent diagnostics and corrected counts.

## What needs correction

### 1. Study 5 understates how many correct signals are lost and gained

[Study 5 summary, lines 153–174](study5_rashomon/linear/summarize.R#L153) takes the positive and negative parts of the change in the **number** of correctly signed signals per replicate. A lost signal and a different newly correct signal in the same replicate cancel. The README asks for individual transitions. Compare the two sign vectors on the active set first, then sum. This changes **56 of 66** rows of [sign_fate.csv](study5_rashomon/linear/results/sign_fate.csv), including the `correct_lost` column in the Markdown tables.

Totals for mixD on the main grid, over 200 replicates relative to the plain τ = 0 minimum, illustrate the difference.

| Selection | Reported lost | Actual lost | Reported gained | Actual gained |
|---|---:|---:|---:|---:|
| Adaptive path 1-SE | 1,216 | 1,273 | 0 | 57 |
| Anchored SUNI 1-SE | 414 | 478 | 11 | 75 |

The net differences and mean correct counts are unchanged. For anchored SUNI the **340 baseline reversals** still split into **12 recovered, 315 omitted and 13 still reversed**. The 75 gains include 63 previously omitted signals. There were 71 new wrong nonzero selections, comprising one new reversal and 70 new false positives. These are transitions from the matched adaptive path, distinct from the independently fitted adaptive lasso.

[Corrected transition table](review/study5_transitions.csv) includes all original rows, the original lost and gained counts for comparison, and the new error breakdown. I verified the other transition totals against the saved coefficient vectors. No refitting is needed.

### 2. The common selector sometimes calls τ = 0 a τ = ∞ fit

[The common selector, lines 298–320](common/linear/paper_lib.R#L298) assigns the first column to `tauInf` and the last to `tau0`. When the full-data saturation threshold is zero for every ζ, the package [returns one rectangular column at τ = 0](../../../R/utilities.R#L337). Then both labels use that same column. [The edge flags](common/linear/summary_lib.R#L89) also count it as both endpoints.

Of 184,800 SUNI fits summarized by this helper, **3,667** had a single zero column. The counts by study are 550, 8, 1,819, 567, and 723. Each fit is counted only in its home study. This applies to the rectangular core panel in Study 5. The separate negative-threshold Rashomon analysis retains both endpoints.

Even when the full-data solution already satisfies the signs, some training folds can disagree. In CPS1985 replicate 8, `max_sp:true`, the saved `tauInf` row has τ = 0, ζ index 50 and CV loss 0.1980460. Explicitly supplying `tau = c(Inf, 0)` reproduced that zero endpoint, while the constrained endpoint chose index 54 with CV loss 0.1976307.

Use the actual penalty values for the two flags. Mark the constrained CV comparison unavailable when the fitted grid has no infinite endpoint, or refit those cases with both endpoints on the same ζ path. This issue affects the interpretation of the endpoint comparison. The recorded package minimum and 1-SE results remain the choices on the grid actually used. See [counts by setting](review/tau_counts.csv).

### 3. Study 4B has numerical differences at the sign-free control

[The two-level construction](study4_informative_priors/linear/tasks.R#L150) correctly keeps the absolute guides fixed between marginal and oracle directions. At τ = 0 their objectives coincide. Counting the shared L = 1 fit once per direction and replicate gives **16,800 pairs**. Every pair chose the same ζ index and CV losses agreed within `2.3e-16`. Yet 199 pairs differed in selected support size, 102 differed in RPE by more than 0.001, and five differed by more than 0.01. All five were at p = 2,000. The largest absolute difference in a group mean was 0.000725.

The largest individual difference was B6, p = 2,000, replicate 76, L = 1, at the smallest ζ. The two saved RPEs were 1.149907 and 1.042051, with 272 and 280 selected predictors. Refitting this single penalty pair directly with `eps = 1e-15` and `maxit = 1e6` gave 1.057357 and 201 selected predictors for **both** sign choices. The maximum slope optimality residual divided by ζ fell from 0.165 and 0.117 to 0.00049. This checks one fixed penalty, without redoing CV. The [solver](../../../src/suniZTNET.f90#L236) stops on coordinate changes relative to the null deviance and uses preceding grid fits as starting values.

For a strict comparison, compute one accurate τ = 0 control per distinct magnitude configuration and share it across directions. Check nearby selected cells with a tighter tolerance before interpreting small effects, especially at p = 2,000. The [flagged pairs](review/study4_tau0_flags.csv) include differences above 0.001 in RPE or any difference in support size. Study 3 and 4A direction-only τ = 0 fits also have small numerical discrepancies. I found no evidence that the intended signs were leaking into the τ = 0 objective.

### 4. Two Study 5 conventions need to be distinguished

- **Reference reversals.** [Lines 131–149](study5_rashomon/linear/summarize.R#L131) use the plain grid's indicator of any baseline reversals for both variants, while [the analysis](study5_rashomon/linear/rashomon_orig/sign_rashomon_lib.R#L213) builds each variant's own set of reversed coefficients. With each variant's own baseline, the prior denominator on the main grid is 165 for mixD and 105 for equity premium, compared with the reported 164 and 104. On the long grid it is 165 and 107, compared with 164 and 106. Computers is unchanged. [Recomputed conditional summaries](review/study5_region_checks.csv) use each variant's own baseline and keep the shared loss cutoff. If a common baseline is preferred, use the same coefficient indices throughout.
- **Shared tolerance.** [The table introduction](study5_rashomon/linear/summarize.R#L271) describes all 1-SE rules as sharing one reference. The anchored and adaptive-path rules use the better plain endpoint. The package `cv.1se` uses the 2-D minimum and its own SE. All anchored and adaptive-path 1-SE choices passed the shared cutoff. The plain package 1-SE choice exceeded it on the long grid for mixD replicate 155. Label the package rule separately and mark every true-direction fit as oracle-assisted. The `orc_tw` rules minimize bad twists, with additional tie breaks, which differs from minimizing reversals. See [selection and boundary checks](review/study5_selection_checks.csv).

## What the run covers

All 132 registered study settings have exactly their expected 200 replicate IDs, giving **26,400 successful task files**. This count includes repeated data under different studies or grids. All 11 core methods were present where expected, including the reused references. Recorded failures contain warnings and no fit errors. The long-grid code [suppresses warnings](study5_rashomon/linear/tasks.R#L63), so its warning history cannot be reconstructed from these files.

| Study | Task settings | Files | Checks |
|---|---:|---:|---|
| 1 | 12 | 2,400 | B1, B2 and Models 1–10. B3 and B7 are M5 and M10. B4–B6 come from Study 2. |
| 2 | 102 | 20,400 | Six baselines and 24 changes each in SNR, n, p and s. Checked block indices, signal variance, noise scaling and conflict sets, including s = 20 and 32. |
| 3 | 5 | 1,000 | B4, B6, B6c and the same CPS1985 rows under two grids. Checked all ten corruption scenarios, shared priors, counts and held-out scoring. |
| 4 | 10 | 2,000 | Four coverage designs and six two-level designs. Checked nested coverage, targeted signals, Boston labels, favored sets, and the L = 1 reuse. Maximum standardized ratio error was below `3e-15`. |
| 5 | 3 | 600 | mixD replicates 101–300 and the two screened real-correlation designs with fresh replicates 1001–1200. The long grid preserves the entire original plain CV surface in every replicate. |

I checked every setting directory against the runner. The [older matched run](study2_sensitivity/linear/archived/run_audit.csv) has 240 settings with 500 replicates. The [new Study 2](study2_sensitivity/linear/results/settings.csv) has 78 overlapping settings and 24 new sparsity settings. Its sweeps change one factor at a time. The new summaries do not cover every factorial combination or apply every prior experiment to every generator. Additional historical settings are useful separate evidence. The study summaries filter to the IDs returned by `study_settings()`, so any future settings also need to be registered there.

## Other checks and reporting limits

- **Generation and reuse.** Regenerated replicate 1 of all 102 sensitivity settings. The 78 overlaps reproduced the original X, y and folds exactly. Checked the mappings from Studies 3 and 4 back to Study 2. Regenerated the original M1–M4 caches and four M5 replicates. M5 has sample SNR 1 in all 200 draws. B7 uses the original [population signal SD](../linear_tuned/linear_tuned_simulation.R#L216), as the implementation notes explain. All 4,000 lasso and elastic-net default-guide comparisons matched their archived default variants in support and finite-test RPE to within `1.1e-14`.
- **Real designs.** The real-row and pilot design caches match their original files by MD5. The real-row source is [sign_prior_robustness/real_designs.rds](../sign_prior_robustness/real_designs.rds). The shared README adds an extra `results/` to that path. CPS1985 and BostonHousing2 use 267 and 253 training rows respectively. The generic n, p and SNR fields in their task rows are placeholders ignored by the generator. Replace them before exporting setting metadata. Git ignores the seven required design caches in `common/linear/data/`. Include them or a reconstruction procedure when sharing the project.
- **CV and selection.** SUNI and the adaptive lassos refit response-derived stages inside training folds. The calls to [published uniLasso 2.11](common/linear/paper_lib.R#L380) preserve its behavior. In both modes it builds the first-stage features once before `cv.glmnet`. LOO omits the observation in its own feature construction, but other observations from the validation fold can still enter. Document this exception to the common fold-refitting claim. The 1-SE tolerances also differ across method families. For `max_sp`, use `viol` for supplied-sign violations. The common `n_twist` also counts disagreements on predictors exempt from the sign penalty.
- **Empty first stages.** In Study 2, 128 lasso pilots selected no predictors. [The adaptive lasso fallback](common/linear/paper_lib.R#L167) returns the training mean for both rules, leaving 256 CV means and SEs missing. These are scored intercept-only predictions. Report the fallback count when presenting CV diagnostics.
- **Theorem 4.** [The L = 1 bound column](study4_informative_priors/linear/summarize.R#L53) uses the equivalent empty-set representation, while the selection metrics still use the labeled G. This is defensible and documented. Literal substitution of the labeled G in the README formula adds the number of favored nulls. Label the column as the empty-set reference when comparing bounds. CV performance is an empirical comparison.
- **Grid limits.** On the [long grid](study5_rashomon/linear/results/grid_end.csv), the τ = 0 minimum still hit the smallest ζ in 38% of Computers and 23.5% of equity-premium replicates. The 2-D minimum hit it in 32.5% and 38%, respectively. In Study 1 M4, CV chose the smallest ζ in 200 of 200 replicates for the relaxed guide and 199 of 200 for each of the lasso and elastic-net guides. Report boundary rates and test a longer path before claiming the optimum is interior.

## Verification record

- Read all 26,400 original RDS files and checked their setting, replicate ID, status and recorded package versions. Independently recalculated prediction and coefficient errors, support, exact recovery and active sign counts from stored coefficients for the common and supplied-guide panels. Maximum discrepancies were below `2.3e-13` for population RPE and `1.3e-12` for finite-test RPE.
- Rebuilt the five summaries in a temporary directory. All 44 uncompressed CSVs agreed after allowing row ordering and line endings. All six compressed tables agreed line by line after decompression, including reused references. Some Markdown entries differed in last-digit rounding. Independently checked 135,548 standard paired summary rows and all 252 special Study 5 paired rows. Paired means and Monte Carlo SEs agreed within `5e-13`.
- Refit nine tasks on Windows R 4.5.0 with sulnet 0.5.2, glmnet 5.2 and uniLasso 2.11. These were replicate 1 of B2, M5, clean conflict s = 32, CPS, Boston, and Study 4B B6 at p = 500, plus mixD 101 and both pilot designs at 1001. All support and sign counts agreed. The largest RPE difference was 0.0001033 for B2 ridge-guide CV minimum, with tied CV losses at two τ values.
- From this folder run `Rscript review/study5_checks.R` and `Rscript review/tau_checks.R` to rebuild the diagnostics. Add `replay` to the second command for the two targeted penalty checks with sulnet 0.5.2. These scripts write only to `review/`. They assume the saved replicate files are present.
