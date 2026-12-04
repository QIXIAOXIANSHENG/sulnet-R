# Which baseline comparisons are available?

This inventory covers the four baselines requested in the [sign-prior report](linear_sign_rashomon.md). **CV min** identifies the minimum-loss point on a path. A **1-SE fit** is a particular selected model. Its **1-SE cutoff** is the minimum CV loss plus the SE at that minimum. Testing a suni2D model against a cutoff requires its training CV loss and the reference cutoff on the same replicate and loss scale. Selected test errors alone cannot reconstruct either quantity.

| Data and experiment | Baselines originally available at CV min | Baseline 1-SE fits originally reported | Missing comparisons and additions in this revision |
|---|---|---|---|
| Fully synthetic mixS, mixN and mixD, including `mixD_snr5` | adalasso_uni and uniLasso, with a second leave-one-out uniLasso fit | Matched adalasso_uni path using the better-endpoint cutoff | Lasso and adalasso_lasso were absent. Standalone baseline 1-SE estimates were absent. The report checks the original grids against the shared cutoff and recovers coefficient SSE from the selected slopes for the main design. |
| Correlation-matrix pilot, including Computers | Same as the fully synthetic experiment in the 16-design follow-up | Same matched adalasso_uni path | Lasso and adalasso_lasso were absent. The initial screening stage fitted only adalasso_uni and uniLasso. For Computers the revision includes both suni2D grids, their CV minima, oracle rules, coefficient SSE and explicit cutoff checks. |
| Randomized wrong-prior study, including m1 at SNR 1, m6 at SNR 3, CPS and Boston | Lasso, adalasso_uni and uniLasso, including its leave-one-out version | The standalone baselines saved CV minima and their SEs. suni2D saved both selected cells. | adalasso_lasso and standalone baseline 1-SE *fits* were absent. The baseline cutoff can still be checked. The report uses the original CV surfaces and reconstructs coefficient SSE for the CV-minimum and suni2D 1-SE selections. |
| Actual-row semi-synthetic simulation, 17 Gaussian datasets × 6 designs each | All four | Lasso and adalasso_uni | Original outputs omitted 1-SE fits for adalasso_lasso and uniLasso. For **BostonHousing2 sparse / realistic** and **Auto fitted / strong** the revision replays all four paths, including those two previously unreported 1-SE selections. It measures each selected fit against each of the four baseline cutoffs on all 100 replicates. |
| Actual-row semi-synthetic simulation, five binary datasets × 6 designs each | All four | Lasso | The three other baselines lack saved 1-SE fits. The binomial adalasso fitting code saves its selected estimate and predictions, without a CV SE. |
| Observed outcomes, 17 Gaussian datasets | All four | adalasso_uni | Standalone lasso, adalasso_lasso and uniLasso 1-SE selections were absent from the benchmark summary. Prediction comparisons can pair the saved test errors across splits. |
| Observed outcomes, five binary datasets | All four | None of the four | The benchmark reports misclassification and deviance for the saved fits. HMDA has only 73 successful adalasso_uni splits. True coefficient SSE and true-sign recovery are undefined on observed outcomes. |

**Which datasets?** The Gaussian datasets are Auto, BostonHousing2, bwght, CASchools, ceosal2, Cigar, Computers, CPS1985, the two equity-premium datasets, GrowthData, HousePrices, Journals, pension401k, prostate, smoke and winequality_red. The binary datasets are CreditCard, HMDA, mroz, Pima and SwissLabor. The six generating designs per dataset cross fitted, sparse and theory-aligned coefficients with realistic and strong signal. [Dataset inventory](../../sign_prior_data/datasets.csv) · [Generating designs](../../sign_prior_data/simulation/results/sim_designs.csv)

**When is max_sp available?** The randomized robustness study fits max_sp as a separate grid when some predictors lack a supplied direction. When every predictor is labeled, restricting the penalty to labeled predictors gives the same objective as max, and the driver skips the duplicate grid. The 22-dataset semi-synthetic study also has supplementary signed-predictors-only fits. The observed-outcome benchmark includes marginal-weight and max-weight priors at both tuning choices. It has no separate max_sp fit. [Robustness driver](../sign_prior_robustness/robust_lib.R) · [Semi-synthetic variants](../../sign_prior_data/simulation/sim_lib.R) · [Observed methods](../../sign_prior_data/sign_data_lib.R)

**Original replicate locations on Argon.** Under `~/sulnet/`, the main study stores selected coefficient matrices and CV surfaces in `sign_rashomon/results/reps/`. The empirical-correlation pilot uses `sign_rashomon/semisynth/results/pilot/`. The randomized-prior study stores CV surfaces, selected indices, per-cell prediction risk and sign counts in `sign_robustness/results/reps/`; calculating coefficient SSE there requires regenerating the slopes. The actual-row simulation saves selected scores in `sign_data/results/sim_reps/`.

**Which questions still need a replay?** For the other 130 actual-row generating designs, the saved replicate records contain test risk and sign counts. The original fitting wrappers discarded the CV curves, thresholds and slope vectors before writing those records to Argon. Calculating coefficient SSE for the replicate fits or testing membership against the four baseline cutoffs requires refitting those designs. The 132-design table gives paired **test** risk comparisons between the available 1-SE selections. The actual-row study evaluated suni2D with the true signs supplied in fitting. It did not run the best-sign oracle that searches eligible cells on the mixD and Computers grids. Only CPS and Boston underwent deliberately randomized prior damage on actual predictor rows. The 22-dataset experiment separately measures performance where recorded theory directions disagree with a calibrated truth. [Original score fields](../../sign_prior_data/simulation/sim_lib.R) · [Original replicate writer](../../sign_prior_data/simulation/run_sim.R) · [Four-baseline replay](empirical_cv_checks.csv.gz)

**Audit files.** In the four-baseline replay, `cvm` is the selected fit's CV loss. For baseline rows, `minimum` and `se` give that baseline's minimum and SE. The four method-named Boolean columns test each cutoff. `best` tests the cutoff of the lowest-minimum baseline. For prior sensitivity, the summary identifies the reference, the chosen rule and the number of eligible replicates. Columns such as `rpe_in`, `correct_in` and `sse_in` average over eligible selections. `all_signals_in` counts replicates in which the selected fit qualified and correctly retained every true signal. False positives are allowed in that count. The truth-bound selection uses the known coefficients to establish what the grid can contain. The prior-agreement selection uses supplied labels and CV loss. [Sensitivity summary](prior_sensitivity_summary.csv) · [Original grid format](../sign_prior_robustness/robust_lib.R) · [Original Rashomon fits](../linear_sign_rashomon/sign_rashomon_lib.R)

The mixD and Computers audit supplies one row per replicate and candidate selection. `rev` counts all reversed signals. `bad_sig` and `bad_null` add to the historical bad-twist count. `budget` checks the better endpoint’s cutoff, and `adabudget` checks the matched adalasso_uni endpoint’s cutoff. In the randomized-prior summary, coefficient SSE is available for the original CV-minimum and 1-SE selections. The added prior-agreement and truth-bound rows use per-cell scores from the archived grids, which contain prediction loss and sign counts. [mixD and Computers replicate audit](controlled_sign_checks.csv.gz) · [Randomized-prior summary](prior_sensitivity_summary.csv)

<details>
<summary>Reproduce one m6 coefficient SSE from the saved selection</summary>

From the package root, start a fresh R session. This example uses the first replicate, 25% flipped labels, marginal weights and the original 1-SE cell. The fit gives coefficient SSE 6.197245. Averaging this calculation over the 200 replicates gives the corresponding entry in the report.

```r
study <- "inst/simulation/sign_prior_robustness"
source(file.path(study, "robust_lib.R"))
source(file.path(study, "robust_settings.R"))
glmnet::glmnet.control(fdev = 0, devmax = 1)
setting <- SETTINGS$m6
replicate_id <- 1L
d <- setting_data(setting, replicate_id)
labels <- make_priors(sign(d$beta), setting$seed + 5e5 + replicate_id)$flip25
prior <- sign_prior_fun(labels)(d$x, d$y)
fit <- do.call(sulnet::suni2D, c(list(x = d$x, y = d$y, beta = prior,
                                      prior.anchor = "median"), SUNI_COMMON))
rules <- read.csv(gzfile(file.path(study, "results/summary/rules.csv.gz")))
cell <- subset(rules, setting == "m6" & rep == replicate_id &
               fit == "flip25:sign" & rule == "cv1se")
stopifnot(nrow(cell) == 1L)
slopes <- as.numeric(fit$gamma[[cell$a]][, cell$k])
sum((slopes - d$beta)^2)
```

</details>
