# Numerical follow-up to the Gaussian simulation review

[Complete tables](output/pdf/SUNI_tables.pdf) · [Figures](output/pdf/SUNI_figures.pdf) · [Page index](output/table_index.csv) · [Original review](REVIEW_FINDINGS.md)

The 21 December 2026 results cover the five Gaussian studies, including all 132 registered task settings. There are 26,400 original replicate files. Study 1 also displays three baselines from Study 2. Studies 3 and 4 reuse the relevant Study 2 controls. These comparisons share data and should remain paired. The binomial plan is separate.

## Reading the results

Start with pages 8–21 of the table book for the prediction comparisons and pages 22–43 for the numerical checks. The section bookmarks lead to the detailed results for each setting. Every current setting has 200 replicates. The common summaries include 6,933 setting-by-selection entries and 17,984 setting-by-contrast entries, counting displayed controls. The Study 5 rule analysis adds 33 rows per setting and grid, including three standalone baselines and 15 rules for each of the plain and true-direction fits. The historical appendix gives the earlier 240-setting matched study with 500 replicates per setting under sulnet 0.4.0. Its overlapping rows are kept separate. There is no new full factorial crossing of the prior studies with every generator.

The [summary audit](output/checks/summary_audit.csv) independently reconstructs the common summaries from the replicate CSVs. All 151,492 metric rows and 181,401 paired metric rows passed the checks on the mean, Monte Carlo SE and sample size. The estimates are descriptive. A small Monte Carlo SE does not account for selecting results after browsing the tables.

| Finding | Implication for the paper |
|---|---|
| Explicit hard constraints | 3,667 of 184,800 original SUNI fits had only a zero column. Recomputing the constrained endpoint changed the selected zeta index in 455 cases and support size in 161. Use the new endpoint comparisons. |
| Model 4 | For the relaxed guide, mean RPE at the CV minimum was 27.199, 0.866 and 0.842 on 100, 150 and 199 zeta values. The last value was selected in 200, 151 and zero replicates. The paired change from 150 to 199 was −0.0239 (SE 0.0064). The original path severely distorts that comparison. |
| Model 4 controls | At 150 zeta values the lasso and elastic-net guides also improved substantially. The univariate minimum was still at the final penalty in 43 of 200 runs. Only the relaxed guide was extended to 199. Its sign-free minimum still has very large RPE, averaging about 642 across replicates. Do not extrapolate the two-dimensional improvement to that control. |
| Study 4B | The 16,800 matched zero-penalty minima now agree exactly across directions. All 168,000 stored selections have a scaled slope optimality residual below 0.0001. Original CV choices were held fixed. Tiny CV differences are still subject to solver tolerance. |
| Studies 3 and 4A | The independently computed sign-free directions-only controls show small numerical discrepancies. The largest absolute difference in a group mean RPE was 0.000247 in Study 3 and 0.000107 in 4A. See the [control comparisons](output/checks/direction_controls.csv) before attributing small differences to directions. |
| Study 5 transitions | The corrected counts match the independent coefficient-level audit in all 66 previously reported rows. In mixD the anchored one-SE choice lost 478 correct signals and gained 75. Of 340 baseline reversals, 12 became correct, 315 were omitted and 13 stayed reversed. |
| Study 5 grid | Extending the plain adaptive path from 1e-6 to 1e-8 changed mean RPE by less than 0.00004 in each design. The final zeta was still selected in 3 mixD, 75 Computers and 30 equity premium replicates. The largest absolute RPE gaps from OLS within those groups were 0.0000135, 0.000000825 and 0.00145 respectively. The remaining boundary matters more for interpreting the penalty than for average prediction. |

Figure 3 compares the Model 4 grids. Figures 4–11 cover the four sensitivity sweeps. Figures 12–14 show incorrect labels, 15–20 cover the direction and relevance studies, and 21–27 show the Study 5 tradeoffs and one-SE region. Figure 28 checks the sign-free control.

## Numerical protocol

- The original `linear/results/reps/` files are intact. Argon used R 4.2.2, sulnet 0.5.2, glmnet 5.2 and uniLasso 2.11. Each of the 3,101 follow-up records in `linear/results/refined/` carries the source MD5 and package versions. Summaries prefer these records and reject mismatched sources. The 200 deepest Model 4 records are in `study1_benchmarks/linear/results/m4_deep/`. These large RDS directories are Git-ignored. Keep them with the original run.
- For collapsed grids the code fits explicit infinite and zero endpoints on the same zeta path. Only the constrained comparison is replaced. The main minimum, one-SE and sign-free choices stay as originally selected. A second zero path can differ slightly due to numerical starting values. The maximum absolute CV discrepancy at the original selected zero index was 0.000074. Every corrected infinite endpoint respects all applicable sign constraints. For `max_sp`, disagreement with an unsupplied fallback direction is permitted.
- Study 4B uses a direct full-data solve at each distinct selected penalty pair, with `eps = 1e-14` and up to two million iterations. Zero-penalty solutions are shared between directions at the same magnitudes and zeta. An additional active-set solve addressed 76 selections with residuals above 0.0001. It checked the signs, stationarity and that the objective did not increase. Their final maximum residual divided by zeta was 2.36e-11. In the previously flagged p = 2,000 replicate 76 the common L1 sign-free minimum now has RPE 1.058077 and 199 nonzero slopes. The former 1.057357 was a less accurate intermediate fit. CV surfaces and the original saturation thresholds were retained.
- Model 4 extensions preserve the original log spacing. Automatic tau grids can change as zeta extends. The 199-point relaxed path is a targeted follow-up prompted by the 150-point result. All 200 deepest grids were fully computed and recorded warnings for tiny guide weights raised to the package floor. These comparisons are exploratory and kept separate from the common benchmark.
- Study 5 adds a grid to 1e-8, using the same spacing and 20 negative-threshold positions. The earlier plain CV surface was verified to within 1e-7 on every replicate. The plain endpoint reference is shared across variants for anchored rules. Each variant uses its own adaptive minimum for sign transitions. Package one-SE uses its own two-dimensional minimum and SE. True directions and oracle rules use simulated truth. The original long path suppressed warnings. Its historical warning log cannot be recovered.
- Mean prediction errors exclude irreducible response noise. Test RPE uses held-out rows. The 128 empty lasso pilots in Study 2 give two missing CV selections each and a valid intercept-only prediction. The table reports CV sample sizes separately. Archive checks retain the original version-specific comparisons.

## Reproduction

Run from this directory using the study library. The reports additionally use data.table, R.utils, ggplot2, scales and pdfTeX. The historical appendix reads the original CSVs under `../linear_matched_sensitivity/results/main/`. The follow-up manifest is tied to the original 26,400-file run. With the refined records already present, start at the verification step. To reconstruct them from the original files, the first three commands also work locally with a single worker.

```sh
Rscript common/linear/refine_linear.R 1 1 1
Rscript review/polish_4b.R
Rscript common/linear/m4_deep.R 1 1 1

Rscript review/verify_refinements.R
Rscript review/m4_deep_summary.R
Rscript review/study5_ols.R
Rscript common/linear/summarize_linear.R
Rscript review/verify_summaries.R
Rscript common/linear/report_tables.R
Rscript common/linear/report_plots.R
```

On Argon the first pass used 16 shards of 64 slots and the final Model 4 pass used four shards of 50 slots. The jobs used a separate staging directory under `~/sulnet/paper_sims/refine_dec21`. The archives were checked by MD5 after transfer, then the 76 active-set refinements were applied locally with R 4.5.0. Local Study 4B records include this last step. The original Argon staging copy predates it. The CSVs in [output/checks](output/checks/) contain both the summary diagnostics and the underlying comparisons.
