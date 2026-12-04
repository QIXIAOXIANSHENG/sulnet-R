# Sign-prior data and simulation audit

The November 29, 2026 results support the main conclusion of the study. Supplying a correct sign prior helps most at suni2D’s 1-SE choice when marginal associations point in the wrong direction. The cleanest real-data examples improve on plain suni2D and bring prediction error back near the lasso’s. In the semi-synthetic study, the oracle’s sign recovery improves substantially, while the median improvement in total regression test MSE is 0.24%.

## What the study asks

Can domain knowledge about coefficient signs improve prediction and sign recovery when marginal and multivariable associations have different signs? The experiments compare plain suni2D, which uses marginal signs, with versions that use supplied signs. They also test how the answer changes with incomplete or incorrect priors, different first-stage weights, and the choice between the CV minimum and the package’s 1-SE rule. The 1-SE rule favors stronger sign enforcement among models within one standard error of the CV minimum, subject to the package’s shrinkage criterion. [Real-data study](README.md#real-data-comparison) · [Simulation design](simulation/README.md#design)

## What was done

- **Data and priors.** The folder curates 22 datasets, with 17 Gaussian regression and five binary classification datasets. Each predictor has a prior of `+1`, `-1`, or `0` for no supplied sign. The preparation script aligns priors with predictor columns and compares them with full-data marginal and multivariable coefficient signs. [Data construction](make_sign_data.R) · [Data preparation](prepare_sign_data.R) · [Dataset inventory](datasets.csv) · [Priors and rationales](sign_priors.csv)
- **Real-data benchmark.** Each dataset uses 100 random 50/50 train-test splits and shared 10-fold CV assignments. The study compares lasso, adaptive lasso, uniLasso, and suni2D variants. The sign-only variant recomputes its marginal weights within each training fold. The max-anchor variant also reduces relative shrinkage for predictors with supplied signs. The run used 30,300 fit tasks and produced 36,900 model rows, including the extra 1-SE selections. It records held-out error, support size, and violations of the supplied priors. [Fitting and scoring](sign_data_lib.R) · [Results](results/tables.md)
- **Semi-synthetic simulation.** The study keeps the real predictor rows and simulates responses from known coefficients. Each dataset contributes a fitted dense truth, a lasso-supported sparse truth, and a truth constructed to agree with the theory signs. Two signal levels and 100 replicates per design give 132 designs, 13,200 replicates, and 254,600 model rows. The simulation compares theory and oracle priors, tracks opposite-sign estimates and signals set to zero, and tests whether restricting the sign penalty to predictors with supplied signs helps. [Truth construction](simulation/make_sim_designs.R) · [Simulation and scoring](simulation/sim_lib.R) · [Results](simulation/results/sim_tables.md)

## Verification

- All 22 data files matched the metadata dimensions. Predictor columns aligned with the priors, values were finite, and binary targets were coded as 0 or 1.
- Recomputing `sign_check.csv` reproduced all 190 signed-predictor rows, including 18 disagreements with the marginal sign and 39 with the full-model sign. These are comparisons with fitted coefficients. True coefficient signs are known only in the simulation. [Sign checks](sign_check.csv)
- Recomputing the real-data and simulation summaries from the saved rows matched the reported numeric values within 4.6 × 10⁻¹² and 5.4 × 10⁻¹⁴, respectively. Result keys were unique, and the simulation checks found no negative primary errors or out-of-range wrong-sign counts or weights. [Real-data raw results](results/raw.csv) · [Real-data summary](results/summary.csv) · [Simulation replicate results](simulation/results/sim_replicates.csv.gz) · [Simulation summary](simulation/results/sim_by_design.csv)
- In fixed-prior smoke tests, the custom fold-wise CV wrapper reproduced native `cv.suni2D` CV losses and selected coefficients exactly for one Gaussian and one binomial example. The audit checked the saved outputs and ran these local smoke tests. A full rerun of the Argon jobs was outside the audit. [CV wrapper](sign_data_lib.R)

At the CV minimum, switching from plain to sign-only suni2D changed mean paired prediction error by at most about 0.34% outside GrowthData. The large real-data gains appeared at 1-SE, in datasets where the theory and marginal signs conflict. [Real-data results](results/tables.md)

| Dataset | Plain suni2D 1-SE | Sign-only suni2D 1-SE | Mean paired change |
|---|---:|---:|---:|
| BostonHousing2 | 1.103 | 0.992 | −9.9% |
| Cigar | 1.037 | 1.000 | −3.5% |
| SwissLabor | 1.033 | 0.997 | −3.3% |
| smoke | 1.025 | 0.999 | −2.6% |

The two model columns give mean test error relative to lasso. The paired change averages the relative difference between the two suni2D fits within each split.

In the simulation, true-sign max-anchor suni2D at 1-SE reduced pooled excess error by roughly 4–18% relative to lasso and averaged 0.00–0.03 opposite-sign estimates per replicate across family, truth, and signal-level groups. Prediction gains were smaller on the scale of total test error. Incorrect priors could increase error substantially at 1-SE. Restricting the sign penalty to predictors with supplied signs helped when the problem came from incorrect marginal signs on predictors without a prior, as in the pension401k theory-truth design. [Simulation results and caveats](simulation/README.md#results)

## Caveats for reporting

1. **The simulation README and tables count ties differently.** The README’s 60 and 14 wins for the oracle and theory max-anchor 1-SE models, respectively, are reproduced by assigning tied designs to the first minimum in the current row order. The generated tables count every model within the tie tolerance and give 71 and 16. Among eligible non-oracle models, the theory max-anchor 1-SE count moves from 38 to 40 when ties are included. State the convention wherever winner counts are quoted. [README results](simulation/README.md#the-three-questions) · [Table generator](simulation/summarize_sim.R)
2. **GrowthData uses a different noise estimate.** For its ridge-based fitted truth, the Gaussian noise scale is set to `sqrt(min(cv$cvm))`, the cross-validated prediction RMSE. The README’s residual-SD description applies to the OLS cases. [Simulation design code](simulation/make_sim_designs.R)
3. **The max anchor changes the weights.** Giving signed predictors the largest first-stage weight reduces their relative shrinkage. In the sparse oracle designs, this also gives the model information about which predictors carry signal. Use the sign-only comparison to isolate changes to the sign anchor. [Method definitions](simulation/README.md#methods)
4. **The priors were curated with some data inspection.** The Computers `premium` prior was changed to zero after looking at its full-data slopes. This makes the real-data exercise exploratory. [Prior construction notes](README.md#datasets-and-priors)
5. **Random row splits define the prediction task.** The equity data ignore time order, and the Cigar panel can have observations from the same state on both sides of a split. Forecasting future periods or predicting for unseen states would require different holdouts. [Split design](README.md#real-data-comparison)
6. **HMDA failures affect the adaptive-lasso comparisons.** `adalasso_uni` failed in 27 of 100 real-data splits and 96 simulation fits. `adalasso_lasso` failed once in the simulation. These model means use only successful fits, and paired simulation comparisons use replicates where both fits succeeded. [Real-data failures](results/tables.md#failed-fits-na-left-out-of-the-means) · [Simulation caveats](simulation/README.md#caveats)
