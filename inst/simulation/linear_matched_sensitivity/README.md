# Matched linear sensitivity study

This study compares marginal-sign aligned and marginal-sign conflict Gaussian
models under common SNR, sample-size and dimension grids.  It is separate from
`linear_sensitivity`; no earlier script or result is overwritten.

## Designs

There are three coefficient patterns, repeated in three independent active
blocks:

- `positive`: `(1, 1, 1, 1)`;
- `aligned`: `(1, 1, -1, -1)`, whose univariate slopes have the true signs;
- `conflict`: `(1, 1, 1, -1)`, whose negative coefficient has a positive
  univariate slope when the within-block correlation is 0.5.

Each pattern is studied under two covariance designs:

- `clean`: three equicorrelated four-variable active blocks, with every other
  variable independent;
- `correlated`: blocks of 10 equicorrelated variables, with the four signals
  in each of the first three blocks and six correlated null variables beside
  them.  Additional dimensions add entirely null blocks.

Each coefficient vector is scaled to population signal variance one.  Thus
`sigma = 1 / sqrt(SNR)` and every scenario has exactly the same population SNR.
Within a replicate, the scenarios use paired designs, errors and CV folds.

## Settings

- Baseline: `n = 200`, `p = 500`, `SNR = 3`.
- SNR: `0.1875, 0.375, 0.75, 1.5, 3, 6, 12, 24`.
- n: `75, 100, 150, 200, 300, 500, 800`.
- p: `50, 100, 250, 500, 1000, 2000`.
- Factorial: SNR in `{1, 3, 12}`, n in `{100, 200, 500}`, and p in
  `{250, 500, 2000}`.
- Target: 500 replicates of every unique setting.

There are 40 unique settings per scenario, six scenarios, and therefore
120,000 setting-replicate tasks.

## Methods

All fits use the same 10 folds and the CV minimum:

- `suni2D`: zeta-tau parameterization, `standardize = FALSE`,
  `lambda.factor = 1e-4`;
- `uniLasso` without and with LOO;
- lasso;
- adaptive lasso using univariate weights;
- adaptive lasso using a CV-lasso first stage and honest nested CV for the
  second stage.

For suni2D, every replicate saves the selected zeta and tau, `tau / zeta`, the
negative-to-positive penalty ratio, the location along the tau path, whether
the weakest or strongest tau is within one SE, the profiled CV loss over tau,
and how often fitted coefficients oppose the univariate sign prior.

## Criteria

Because the covariance is known, prediction error is computed exactly as

`{intercept^2 + (beta_hat - beta)' Sigma (beta_hat - beta)} / sigma^2`.

The saved criteria include RPE, RPE relative to the null, covariance-norm and
Euclidean estimation errors, relative SSE, support, TP, FP, TPR, FPR, FDP,
overall and active-set sign accuracy, recovery of negative coefficients, and
recovery of the specifically sign-conflicted coefficients.  First-stage lasso
screening and per-method time are also retained.

## Running locally

From this directory:

```sh
Rscript matched_sensitivity_simulation.R all 1 1 results/pilot
Rscript matched_sensitivity_simulation.R clean_conflict 1:500 10 results/main
```

The generators use only base-R `rnorm` and `sample`, and every task is seeded by
replicate, covariance design and sample size.  The same scripts and package
versions therefore reproduce the Argon data locally.

## Argon

The isolated remote directory is
`/old_Users/zchen190/sulnet/linear_matched_sensitivity`.  The package is
installed into the existing private library
`/old_Users/zchen190/sulnet/linear_sensitivity/Rlib`, pinned to Git commit
`3660e57d948a92ef961d4a646254cc0e7826556c` (the current GitHub `main` commit
when this study was created).

`argon/runjob_matched_sensitivity.txt` writes one atomic file per task and is
safe to resume.  Jobs on `all.q` are submitted with `-ckpt user -r y`, so an
evicted job is requeued and takes over its own interrupted task.

### Pilot and production run

The all-setting pilot was Argon job `6758763` on UI-DEVELOP on 15 November
2026.  All 240 setting-replicate tasks completed in 4.1 minutes on 40 workers:

- zero task failures, method failures, or warnings;
- 9,300.8 CPU seconds and 325 seconds scheduler wall time;
- 29.4 GB peak virtual memory for the whole 40-worker job;
- mean task time 38.1 seconds and maximum task time 213.1 seconds.

Replicate 1 of the clean-conflict setting with `n = 200`, `p = 50`, and
`SNR = 3` was rerun on Windows using R 4.5.0 and glmnet 4.1-10.  Every criterion
matched the Argon result (R 4.2.2, glmnet 5.2) to a maximum absolute difference
of `5.4e-16`.

`argon/submit_production.sh` copies the validated replicate 1 into the main
result directory without overwriting anything, then submits five 50-replicate
shards to UI and five to all.q.  The all.q jobs use `-ckpt user -r y`; all ten
jobs write to the same claim-safe result directory.  UI-HM is not requested,
because the worst-case measured memory fits the standard UI nodes.

The production run was submitted on 15 November 2026 as UI jobs
`6758778`--`6758782` and restartable all.q jobs `6758783`--`6758787`.  All ten
entered the running state with 40 slots and no startup errors.  UI recovery job
`6758818` is held until all ten shards leave the queue.  It scans all 120,000
tasks and computes only missing results, taking over any locks left by an
exited job.  Finalizer `6758820` waits for that repair pass, independently
requires all 120,000 result files, and then builds the 500-replicate audit,
CSV/RDS summaries, and PDF/PNG plots.

This two-layer recovery distinguishes an all.q eviction, which SGE normally
requeues because of `-ckpt user -r y`, from a true process exit, which may not
be requeued.  In the normal case the recovery pass finds nothing missing and
finishes immediately.  `argon/submit_production.sh` creates the complete shard,
repair, and finalization dependency chain automatically.

## Results

The production finalizer completed at 09:41 CST on 16 November 2026.  All 240
unique settings have exactly 500 replicates: there are zero missing replicates,
warnings, or failed method fits.  The mean setting-replicate task time was 79.3
seconds.  The local `results/main/settings` files retain the replicate-level
criteria and diagnostics in 240 compact aggregates; the 120,000 individual
task files remain on Argon rather than duplicating several gigabytes locally.

### Baseline performance

At the common baseline (`n = 200`, `p = 500`, SNR = 3), the lowest mean RPE
and relative coefficient SSE were as follows.  The suni2D columns are included
to show how close it is to the winning method.

| covariance and pattern | lowest RPE | suni2D RPE | lowest relative SSE | suni2D relative SSE |
|---|---:|---:|---:|---:|
| clean, all positive | uniLasso-LOO, 0.125 | 0.134 | AdaLasso-Uni, 0.129 | 0.129 |
| clean, aligned mixed signs | AdaLasso-Lasso, 0.236 | 0.906 | AdaLasso-Lasso, 0.061 | 0.233 |
| clean, sign conflict | AdaLasso-Uni, 0.459 | 0.460 | AdaLasso-Uni, 0.251 | 0.252 |
| correlated nulls, all positive | uniLasso-LOO, 0.155 | 0.167 | uniLasso-LOO, 0.189 | 0.191 |
| correlated nulls, aligned mixed signs | AdaLasso-Lasso, 0.190 | 0.704 | AdaLasso-Lasso, 0.050 | 0.172 |
| correlated nulls, sign conflict | AdaLasso-Lasso, 0.378 | 0.423 | AdaLasso-Lasso, 0.212 | 0.226 |

Across the 21 one-factor points in each scenario, uniLasso-LOO had the lowest
RPE at 18/21 clean-positive and 16/21 correlated-positive points.
AdaLasso-Lasso won 18/21 and 20/21 aligned-pattern RPE points.  The conflict
case is a real bias-variance competition: AdaLasso-Lasso won 9/21 clean and
12/21 correlated points, AdaLasso-Uni won 6/21 and 4/21, and uniLasso-LOO won
6/21 and 5/21.  The 27-point factorial grid gave the same qualitative result.

### Why AdaLasso-Lasso improves sharply with SNR

The improvement after the dashed baseline is not a plotting artifact.  Its
first-stage CV lasso undergoes a screening transition as the signal becomes
identifiable.  In the clean aligned design, first-stage TPR rises from 0.071
at SNR 0.1875 to 0.927 at SNR 1.5, 0.999 at SNR 3, and 1.000 at SNR 6.  In the
conflict design, the probability that the first stage selects the conflicted
coefficient with its correct negative sign rises from 0.003 to 0.205, 0.642,
and 0.977 at the same SNR values.  Once this happens, its adaptive weights are
very informative.

At the baseline, for example, AdaLasso-Lasso averages only 8.4 false positives
in the clean aligned design, versus 58.9 for suni2D, 58.2 for AdaLasso-Uni,
76.6 for uniLasso, and 78.1 for lasso.  This explains the large RPE and
estimation improvement.  At low SNR or very small `n`, however, the lasso
pilot is unreliable and the second stage cannot obtain this advantage.  At
very large `p`, marginal weights can also be more robust: at `p = 2000` in the
conflict designs, AdaLasso-Uni has RPE 0.686/0.685 (clean/correlated), suni2D
has 0.687/0.686, and AdaLasso-Lasso has 0.718/0.711.

### SNR, n, and p behavior

- Increasing `n` produces the expected strong improvement.  At `n = 800`,
  AdaLasso-Lasso has RPE about 0.024 in both aligned designs and 0.026 in both
  conflict designs.  The all-positive methods are closer, with RPE between
  approximately 0.023 and 0.029 for the leading methods.
- Increasing `p` increases both prediction and estimation error.  The increase
  is especially large for methods that need a stable high-dimensional first
  stage.  AdaLasso-Lasso remains strongest for the aligned pattern, whereas
  suni2D/AdaLasso-Uni become slightly preferable in the `p = 2000` conflict
  cases.
- Increasing SNR reduces relative coefficient SSE, but the reported RPE need
  not decrease monotonically because its denominator is the noise variance.
  A method with residual structural bias can have improving absolute
  estimation error but increasing error measured in shrinking noise units.
  In the clean conflict case, for example, uniLasso's relative SSE improves
  from 0.479 at SNR 3 to 0.362 at SNR 24, while RPE increases from 0.893 to
  4.724.  Its error relative to the null still improves from 0.298 to 0.197.
  This is expected behavior, not a simulation error.
- The correlated-null design changes magnitudes but preserves the method
  ordering and transitions.  The conclusions are therefore not driven by
  making all noise predictors independent.

### suni2D tau and the negativity penalty

For the zeta-tau parameterization, the penalty on a coefficient opposing its
univariate sign is `1 + tau/zeta` times the same-sign penalty.  At the baseline:

| pattern | tau strength, clean/correlated | penalty ratio, clean/correlated | weakest tau selected | conflicted coefficients opposing prior |
|---|---:|---:|---:|---:|
| all positive | 0.895 / 0.807 | 15.00 / 13.61 | 1.4% / 7.8% | not applicable |
| aligned mixed signs | 0.593 / 0.515 | 8.23 / 8.43 | 21.6% / 28.6% | not applicable |
| sign conflict | 0.058 / 0.020 | 1.50 / 1.22 | 94.0% / 97.8% | 75.1% / 83.3% |

This is the intended bridge behavior.  With no conflict, CV selects a sizable
extra penalty and fitted coefficients almost never oppose the marginal prior.
Under conflict it nearly removes the extra penalty and permits the required
sign reversals.  More information makes that decision sharper: at SNR 24 the
weakest tau is selected in 100.0%/97.6% of clean/correlated conflict fits and
the penalty ratio is only 1.013/1.022; at `n = 800`, essentially every
conflicted coefficient reverses the marginal prior.  Conversely, at SNR
0.1875 CV selects a strong penalty and almost no reversal because the data do
not reliably support paying the variance cost.  At `p = 2000`, CV again
becomes more conservative.

The CV surface also explains why tau is much more identifiable under conflict.
At the baseline, the strongest tau is within one SE of the minimum in only
48.6%/32.0% of conflict fits, versus 99--100% in the two no-conflict patterns.
When no fitted coefficient needs to oppose its prior, changing tau has little
effect and the surface is naturally flat.

In performance, suni2D is usually almost identical to AdaLasso-Uni: their
baseline mean RPE differs by at most 0.0018 and relative SSE by at most 0.0016.
That is substantively consistent with suni2D using the strong-penalty side when
the sign restriction is harmless and moving to the AdaLasso-Uni side when it
is not.  The main value demonstrated here is adaptation and a diagnostic of
sign conflict, rather than uniform risk improvement over both endpoints.
suni2D is also computationally expensive in the current implementation: at
the baseline it takes 38.5--64.6 seconds per fit, 55--84 times AdaLasso-Uni and
12--18 times AdaLasso-Lasso.

### Practical interpretation

There is no single winner in every information regime.  For all-positive
signals, uniLasso-LOO is the strongest prediction method and AdaLasso-Uni is
often best for Euclidean coefficient estimation.  For correlated mixed-sign
signals whose marginal signs are valid, AdaLasso-Lasso is the clear choice
once its pilot is estimable.  Under marginal-sign conflict, uniLasso-LOO can
win at very low information through variance reduction, AdaLasso-Lasso wins
most moderate/high-information settings, and AdaLasso-Uni is more robust when
`p/n` is extreme.  suni2D successfully learns which side is appropriate, but
at a substantial computational cost.

The main deliverables are:

- `results/main/matched_sensitivity_plots.pdf`: RPE, estimation, selection,
  sign recovery, and time line plots;
- `results/main/factorial_interactions.pdf`: joint SNR-by-n-by-p behavior;
- `results/main/suni_tau_plots.pdf`: selected tau, penalty, and CV behavior;
- `results/main/suni_linkage_plots.pdf`: paired suni2D differences from its
  endpoint methods;
- `results/main/figures`: individual PNG line plots;
- `results/main/analysis`: compact baseline, endpoint, factorial-winner, tau,
  first-stage transition, and audit tables produced by
  `analyze_matched_sensitivity.R`.

### Focused four-method report

`plot_four_method_comparison.R` extracts only suni2D, uniLasso, uniLasso-LOO,
and AdaLasso-Uni.  Its output is in `results/main/four_method_comparison`:

- `four_method_comparison.pdf` is the complete 138-page report: a cover, 34
  line-plot pages for every saved criterion and covariance design, and 102
  scenario-by-criterion table pages.  Each table contains the SNR, n, and p
  sweeps with entries formatted as mean (Monte Carlo SE).
- `four_method_comparison_plots.pdf` and
  `four_method_comparison_tables.pdf` provide the two sections separately.
- `four_method_summary_long.csv` preserves separate `mean`, `se`, and
  `n_reps` columns for all one-factor and factorial settings.
- `four_method_summary_wide.csv` has one row per criterion-setting and
  separate mean/SE columns for each of the four methods.

All entries use the completed 500 paired replicates.  Different line types
and open/filled markers distinguish suni2D and AdaLasso-Uni where their curves
nearly coincide.

