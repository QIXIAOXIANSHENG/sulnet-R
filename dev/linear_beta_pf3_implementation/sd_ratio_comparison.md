# Prediction before and after the SD-ratio correction, including adaptive lasso

**No: in this simulation, adding the SD ratio slightly worsened prediction, and `adalasso_uni` predicted better than either version.** The correction increased mean exact test MSE by **0.00017873**, with a paired 95% Monte Carlo interval **[0.00016028, 0.00019718]**. The proposed `pf3` scaling did not close the gap to adaptive lasso. This is evidence about the specified simulation and tuning procedure, not a general argument against correcting the units.

This follow-up isolates the SD-ratio change using **the same 500 datasets, seeds 920001–920500, and the same balanced 10-fold assignments** as the preceding corrected-versus-proposed experiment. Every method is evaluated at its own ordinary minimum-CV-error tuning parameter; these are not truth-selected oracle pairs.

| CV-selected method | Mean CV MSE | Mean exact test MSE | Mean false positives | Exact signed support |
|---|---:|---:|---:|---:|
| `adalasso_uni` | 0.06264805 | **0.06311928** | **1.214** | **301/500 (60.2%)** |
| `suni2D`, before SD ratio | 0.06344169 | 0.06389991 | 5.868 | 2/500 (0.4%) |
| `suni2D`, after SD ratio | 0.06364060 | 0.06407864 | 7.234 | 0/500 |
| After SD ratio + proposed `pf3` | 0.06364131 | 0.06407965 | 7.172 | 0/500 |

All four methods retained both active variables with their correct signs in all 500 datasets. Their support errors were false positives. Lower MSE and fewer false positives are better.

| Paired comparison | Mean test-MSE difference | Paired 95% interval | Datasets with higher MSE |
|---|---:|---:|---:|
| After SD ratio minus before | +0.00017873 | [0.00016028, 0.00019718] | 455/500 |
| Before SD ratio minus `adalasso_uni` | +0.00078063 | [0.00073220, 0.00082906] | 490/500 |
| After SD ratio minus `adalasso_uni` | +0.00095936 | [0.00090822, 0.00101050] | 490/500 |
| After SD ratio + proposed `pf3` minus `adalasso_uni` | +0.00096037 | [0.00090903, 0.00101172] | 491/500 |

The SD correction also increased mean CV MSE by 0.00019891 (paired interval [0.00018735, 0.00021047]) and mean false positives by 1.366 (interval [1.210, 1.522]). Its total test-MSE increase is approximately 0.28%; because the noise floor is 0.0625, this corresponds to approximately 12.8% more error above that floor.

The test MSE is the exact conditional prediction risk under the known simulation distribution, including the irreducible noise variance 0.0625. It is not a selected CV score or an estimate from a finite random test sample. The confidence intervals are paired t intervals across the 500 independently generated datasets, with Monte Carlo SE equal to the SD of paired differences divided by sqrt(500).

## How the before/after comparison was controlled

The saved pre-correction installation, `sulnet 0.4.0`, was loaded from `linear_rashomon_setting/.runtime/library` in separate R processes. Its native first-stage output was checked to equal the old rule: supplied unit priors receive weights +m and −m, where m is the median absolute sample correlation.

The corrected results come from the installed `sulnet 0.4.1` fits already saved for those exact datasets. A comparison of all source hashes from the original experiment shows that **only DESCRIPTION and src/betaFIT.f90 changed**. The source change in `betaFIT` is the SD-ratio multiplication. Neither the current installation nor any original source file was edited or replaced for this comparison.

Both calibrations use the same frozen rectangular grid-construction rule, 85 zeta values by 87 tau values, with exact tau=0. Numerical endpoints are derived from each calibration's transformed design using the same KKT and saturation formulas. Their absolute grids therefore differ in the way required by their different weights; the search resolution and relative ranges are the same. Prior input is `c(1, -1, rep(0, 18))`, `pf3=1`, `standardize=FALSE`, `eps=1e-12`, and `maxit=10000000`.

First-stage fits are recomputed within every training fold. `adalasso_uni` uses the original marginal-slope magnitudes, with unrestricted coefficient signs and honest training-fold first-stage fits. Adding the SD multiplier to supplied priors does not alter that estimator. The proposed-pf3 row reuses the same matched results from the preceding experiment.

The data-generating process remains n=500, p=20, X1 and Z independent N(0,1), X2=X1+Z, and X3 through X20 independent N(0,1). The true slopes are (1, −0.3, 0, ..., 0), and independent Gaussian errors have SD 0.25.

## Why a necessary units correction can worsen prediction here

The SD correction is mathematically appropriate for interpreting the supplied prior values on a standardized-effect scale. It does not guarantee better predictive performance in any fixed set of measurement units.

In this population, sd(Y)=sqrt(0.6425), approximately 0.802, while sd(X1)=1 and sd(X2)=sqrt(2). The old unit-sign prior weights were

```text
X1: +m
X2: -m
```

The corrected population-scale approximation is

```text
X1: +0.802 * m
X2: -0.567 * m
```

Unspecified variables retain their univariate slope weights in both versions. Since the coefficient-scale L1 penalty is proportional to `zeta / abs(weight)`, at a fixed zeta this increases the supplied variables' L1 penalty factors by roughly 1.25 and 1.76, respectively. Retuning zeta can compensate globally but cannot remove the changes in relative weighting across predictors.

The broader issue remains the replacement of strong signal magnitudes by a much smaller median-correlation scale. Adaptive lasso preserves the observed marginal magnitudes instead. In this regime those magnitudes are informative even though X2's marginal sign is wrong; adaptive lasso permits the final coefficient to reverse sign. Consequently, correct oracle signs in `suni2D` do not automatically overcome the disadvantage from its changed adaptive magnitude weights.

The useful distinction is: **the SD ratio corrects the meaning and units of the weights; the median-based magnitude assignment determines additional statistical behavior.** A favorable error rate from the old, unit-dependent calibration is not a reason to describe that calibration as properly scaled. These results also do not imply the correction is worse in every design or under other predictor/response units.

## Numerical results and reproduction

All 500 archived-version fits completed with **zero fitting warnings or incomplete grids**. All 500 seeds and fold assignments were verified against the corrected-version results, and the frozen current fitting-file hashes were unchanged. R startup locale warnings and a package-build-version warning are recorded separately from fitting diagnostics.

Seven old-version CV minima reached the weakest zeta endpoint. A separate sensitivity check extended those paths by four decades and included exact zeta=0, retaining their tau grids. The largest change was 0.00003249 in CV MSE, 0.00000559 in test MSE, and 0.000180 in a coefficient. False positives, Hamming error, and exact support were unchanged. Combining these checks with the already completed corrected-version endpoint checks changes the mean after-minus-before test-MSE difference from 0.0001787290 to **0.0001787713**, with paired interval **[0.0001602997, 0.0001972429]**. The conclusion is unchanged; the main tables retain the frozen primary grids.

The scripts are [compare_before_sd.R](compare_before_sd.R) and [audit_before_sd.R](audit_before_sd.R). Numerical details are in [diagnostics.csv](sd_ratio_results/diagnostics.csv), [endpoint checks](sd_ratio_results/weak_endpoint/summary.csv), and [paired endpoint sensitivity](sd_ratio_results/weak_endpoint/paired_sensitivity.csv).

Reproduction commands from the repository root:

```powershell
Rscript dev/linear_beta_pf3_implementation/compare_before_sd.R run 1 500
Rscript dev/linear_beta_pf3_implementation/compare_before_sd.R summarize
Rscript dev/linear_beta_pf3_implementation/audit_before_sd.R
```

The script resumes existing files. Disjoint ranges can run in separate processes. It requires the preserved old local package installation and the completed corrected/proposed results. It loads only the old package in its own R process; it does not install or downgrade anything.

Outputs: [mean metrics](sd_ratio_results/mean_metrics.csv), [paired comparisons](sd_ratio_results/paired_summary.csv), [individual results](sd_ratio_results/replicate_metrics.csv), [individual paired differences](sd_ratio_results/paired_differences.csv), [source comparison](sd_ratio_results/source_comparison.csv), and [session information](sd_ratio_results/sessionInfo.txt). Exact seeds/folds and current-method provenance remain available in the [preceding comparison report](comparison_report.md).
