# Comparing the zeta-tau grid constructions

This folder tests the three grids described in
[../zeta_tau_rectangular_grid.md](../zeta_tau_rectangular_grid.md) by
simulation:

1. the rectangular grid (one tau sequence for every zeta),
2. the zeta-dependent grid of fractions of \(\tau_{\mathrm{sat}}(\zeta)\),
3. the zeta-dependent grid on the negative-threshold scale.

It asks two questions:

- **Ideal penalties.** How close does each grid's cross-validated choice get to
  the penalty pair with the smallest population prediction error?
- **Equivalence (Rashomon) set.** Take the better of the two baselines,
  adalasso_uni (the \(\tau=0\) row) and the uniLasso-type fit (the
  \(\tau=\infty\) row). How much of each grid lies within one standard error
  of that baseline's CV error? How many different sign patterns does that set
  contain?

## Design

The data come from the sign-conflict design of
`inst/simulation/linear_negativity_formal`:

- Equicorrelated predictors with \(\rho=0.3\).
- \(s-1\) coefficients equal to \(+1\) and one equal to \(-2\), rescaled to
  signal variance one, with \(\sigma^2=1/\mathrm{SNR}\).
- Every population marginal slope is positive. The \(-2\) coefficient is
  therefore a genuine marginal-sign conflict, which the \(\tau\) penalty has to
  allow.
- Ten folds are used.

| setting | n | p | s | SNR | replicates | role |
|---|---:|---:|---:|---:|---:|---|
| `conflict_p300` | 300 | 300 | 100 | 10,000 | 40 | sign conflict, high SNR |
| `conflict_p300_snr1e5` | 300 | 300 | 100 | 100,000 | 40 | sign conflict, very high SNR |
| `conflict_p1000` | 300 | 1000 | 100 | 10,000 | 30 | the formal study's baseline, largest tau effect |
| `control_snr10` | 300 | 300 | 100 | 10 | 40 | moderate SNR, where tau should not matter |

### First stage and zeta

- \(F=X\operatorname{diag}(w)\), where \(w\) holds the univariate
  least-squares slopes. This is the same as `betaFIT`, with no LOO and
  `standardize = FALSE`.
- The first stage is recomputed in every training fold.
- All grids share one full-data zeta sequence: 100 log-spaced values from
  \(\zeta_{\max}\) down to \(10^{-5}\zeta_{\max}\).

### Grids

| label | tau values per zeta | how CV folds use it |
|---|---|---|
| `rect21` | 0 plus 20 log values from \(\tau_{\max}\) down to \(10^{-3}\tau_{\max}\) | full-data grid reused |
| `frac21` | 0 plus 20 log fractions of \((1+\delta)\tau_{\mathrm{sat}}(\zeta_k)\), from 1 down to \(10^{-3}\); rows with \(\tau_{\mathrm{sat}}=0\) keep only 0 | full-data pairs reused |
| `neg21` | negative-threshold scale with \(M=20\): 0, 19 interior values, \(\infty\) | each fold builds its own rows from its own \(\tau_{\mathrm{sat}}\) |
| `neg21abs` | the same as `neg21` | full-data pairs reused; this ablation isolates the spacing from the per-fold alignment |
| `neg7` | negative-threshold scale with the recommended \(M=6\) | per-fold |

`rect21`, `frac21` and `neg21` have the same budget of 21 tau values per zeta.

### Solver

Every fit uses the stand-alone solver [zt_cd.c](zt_cd.c), not the `sulnet`
package. The package's Fortran solver only accepts a Cartesian product of zeta
and tau values, so it cannot fit a zeta-dependent pair list.

- It uses the same coordinate update and stopping rule as `suniZTNETpath`.
- It is solved tightly, with `eps = 1e-12`.
- It warm-starts along every zeta row, starting from the \(\tau=\infty\) fit at
  that zeta.
- \(\tau=\infty\) is a hard sign constraint, not a large finite tau.

Checks:

- Against `sulnet::suni2D(..., standardize = FALSE)` on a rectangular grid, the
  coefficients agree to about \(3\times10^{-6}\), which is within the
  convergence tolerance.
- The KKT value \(\tau_{\mathrm{sat}}\) behaves as derived: just above it the
  fit is the sign-constrained fit, and just below it a negative coefficient
  appears.

A pilot showed why the tight tolerance matters. With `eps = 1e-10` the oracle
RPE moved by about 7% at SNR \(10^4\).

### Ideal penalties

On the full data each replicate also fits a dense reference grid. For every
zeta it contains:

- every grid's tau values,
- 40 evenly spaced values in \((0,\tau_{\mathrm{sat}}]\),
- 16 log-spaced values from \(10^{-5}\tau_{\mathrm{sat}}\) to
  \(10^{-1.25}\tau_{\mathrm{sat}}\),
- 0 and \(\infty\).

The **ideal** pair minimizes the exact population RPE
\((a^2+(\gamma-\beta)^\top\Sigma(\gamma-\beta))/\sigma^2\) over this dense
set. The reported quantities are:

- **CV RPE**: the RPE of each grid's CV-minimum pair, refit on the full data.
- **CV RPE / ideal** and the share of replicates within 5% of the ideal.
- **Grid-oracle RPE / ideal**: the best RPE the grid contains at all. This
  measures coverage, separately from CV noise.
- **Paired differences**: the CV RPE minus the CV-selected \(\tau=0\) row, the
  \(\tau=\infty\) row, and the rectangular grid.
- **Location error**: \(|k-k^*|\) in zeta steps, and \(|s-s^*|\) in the common
  tau coordinate
  \(s=\log(1+\tau/\zeta)/\log(1+\tau_{\mathrm{sat}}/\zeta)\in[0,1]\), where 0 is
  the symmetric fit and 1 the sign-constrained fit.

### Equivalence set

The baseline is whichever of the CV-selected \(\tau=0\) and \(\tau=\infty\)
rows has the smaller CV error. Its threshold is that CV error plus one CV
standard error. For every grid, the set \(R\) holds the grid points whose CV
error is at or below the threshold. The following are computed from the
full-data fits:

- the number and share of points in \(R\), and the number of zeta rows and
  interior-tau points they occupy;
- the number of distinct sign patterns in \(R\);
- sign changes relative to the baseline model: a change of sign, including to
  or from 0, counted per model (maximum and mean) and as the number of
  variables changed in at least one model;
- the largest number of negative \(\theta_j\);
- whether some model in \(R\) has the correct negative sign on the conflict
  coefficient;
- the range of \(s\);
- the worst RPE in \(R\), relative to the ideal.

The row "tau = 0 and tau = inf rows only" applies the same calculation to the
two baseline paths alone.

## Files and running

- [zt_cd.c](zt_cd.c): the solver. Build it with `R CMD SHLIB zt_cd.c`.
- [grid_compare_lib.R](grid_compare_lib.R): design, grids, CV, metrics, and the
  claim-based task runner.
- [run_grid_compare.R](run_grid_compare.R): the driver. Call it as
  `Rscript run_grid_compare.R settings reps ncores out_dir build_dir`.
- [summarize_grid_compare.R](summarize_grid_compare.R): writes `tables.md` and
  `summary.rds`.
- [argon/](argon/): the job script, setup, submission, and smoke and speed
  checks. The Argon copy lives in `~/sulnet/zt_grid_compare`, separate from the
  installed `sulnet` package, which is never used.

Two notes:

- On a login node, set `OPENBLAS_NUM_THREADS=1`. Without it, R ran about 8
  times slower.
- `GC_SMOKE=1` shrinks the zeta path for a quick end-to-end check.

## Results

All 150 replicates finished on Argon on 2026-11-23. No fit hit the pass limit
and no warnings were raised. The full tables are in
[results/tables.md](results/tables.md), and the replicate files are in
`results/reps`.

The control setting uses a zeta path down to \(10^{-3}\zeta_{\max}\). At
\(10^{-5}\) the near-interpolating noise fits converged too slowly, and the
oracle moved by less than 1% between the two floors. The other settings use
\(10^{-5}\). The ideal pair falls on the last zeta in 7-10% of replicates, and
the CV choice in 2-15%.

### 1. Ideal penalties: the grids are indistinguishable

Mean population RPE of the CV-selected model. Parentheses give the paired
difference from the rectangular grid, with its SE.

| | conflict p = 300, SNR 1e4 | conflict p = 300, SNR 1e5 | conflict p = 1000 | control SNR 10 |
|---|---:|---:|---:|---:|
| ideal (dense grid) | 1.36 | 1.29 | 15.7 | 0.359 |
| rectangular (21) | 1.43 | 1.37 | 18.4 | 0.377 |
| fraction of tau_sat (21) | 1.43 (+0.003, 0.003) | 1.37 (-0.001, 0.005) | 18.6 (+0.19, 0.11) | 0.378 (+0.001, 0.0005) |
| neg. threshold M = 20, per fold | 1.43 (-0.002, 0.004) | 1.37 (+0.001, 0.008) | 18.6 (+0.12, 0.18) | 0.379 (+0.002, 0.001) |
| neg. threshold M = 20, full-data pairs | 1.43 (+0.003, 0.005) | 1.36 (-0.009, 0.006) | 18.5 (+0.02, 0.08) | 0.378 (+0.001, 0.0004) |
| neg. threshold M = 6, per fold | 1.44 (+0.006, 0.005) | 1.37 (-0.001, 0.007) | 18.8 (+0.37, 0.38) | 0.377 (+0.001, 0.001) |
| tau = 0 row (adalasso_uni) | 1.48 | 1.43 | 19.0 | 0.376 |
| tau = inf row (uniLasso-type) | 23.8 | 219 | 82.5 | 0.372 |

- **Coverage is not the bottleneck.** Every grid contains a point within about
  1% of the dense-grid ideal: grid-oracle/ideal is between 0.995 and 1.008.
  Values below 1 reflect solver tolerance, since the same pair solved from
  different warm starts differs slightly.
- **CV noise sets the gap to the ideal, equally for all grids.** The CV choice
  lands 5% above the ideal in the p = 300 settings and 18% above at p = 1000.
- **All grids beat the tau = 0 row under sign conflict.** The gain is 0.04-0.07
  RPE at p = 300 (3-4 SE) and 0.2-0.6 at p = 1000. In the control setting
  neither row matters, and every grid ties both rows.
- **Seven tau values per zeta (M = 6) do as well as 21.** Their CV RPE is the
  same within noise, at a third of the cost.

### 2. Equivalence set: the negative-threshold grid covers the most when the set is wide

Each cell gives (zeta, s) cells / distinct sign patterns / variables whose sign
changes in some model, averaged over replicates. A (zeta, s) cell is one zeta
row by one tenth of \(s\). Counting cells does not depend on how densely a grid
packs points.

| | p = 300, SNR 1e4 | p = 300, SNR 1e5 | p = 1000 | control SNR 10 |
|---|---:|---:|---:|---:|
| rectangular (21) | 124 / 161 / 75 | 81 / 139 / 73 | 191 / 420 / 257 | 185 / 144 / 74 |
| fraction of tau_sat (21) | 124 / 159 / 74 | 81 / 139 / 73 | 192 / 420 / 258 | 198 / 129 / 73 |
| neg. threshold M = 20, per fold | 133 / 166 / 74 | 83 / 125 / 73 | **231 / 446 / 274** | **251 / 218 / 75** |
| neg. threshold M = 20, full-data pairs | 129 / 163 / 75 | 80 / 122 / 74 | 199 / 383 / 260 | 246 / 213 / 74 |
| neg. threshold M = 6, per fold | 75 / 65 / 72 | 47 / 44 / 70 | 139 / 138 / 264 | 179 / 107 / 74 |
| tau = 0 and tau = inf rows only | 11 / 11 / 54 | 10 / 10 / 52 | 27 / 26 / 151 | 68 / 35 / 66 |

- **A narrow set at p = 300 under sign conflict: the grids tie.** The 1-SE set
  is a thin band, and every 21-value grid covers the same cells. The
  rectangular and fraction grids hold 15-25% more points there, but those
  points repeat cells the others already reach.
- **A wide set at p = 1000 and in the control: the negative-threshold grid with
  per-fold rows covers clearly more.**
  - At p = 1000 it covers 20% more cells, more sign patterns, larger sign
    changes (maximum 143 against 129), and more variables changed (274 against
    257).
  - In the control it covers 35% more cells and 50% more sign patterns.
  - The layout figures show why. The rectangular grid spends points above
    \(\tau_{\mathrm{sat}}\), where they repeat the sign-constrained fit, and
    near \(s=0\). The fraction grid compresses rows toward \(s=0\) when
    \(\tau_{\mathrm{sat}}<\zeta\). Neither reaches the near-sign-constrained,
    small-zeta corner that the negative-threshold rows cover evenly.
- **The p = 1000 gain comes from the per-fold alignment, not the spacing.** The
  full-data-pairs version behaves like the rectangular grid there. The wider
  set also admits worse members: the worst RPE in it is 2.6 times the ideal,
  against 1.9 for the rectangular grid.
- **Every 2-D grid adds a large set of near-equivalent models.** Compared with
  the two baseline paths alone, the equivalence set grows about tenfold, and up
  to about 40 (p = 300) or 140 (p = 1000) signs change relative to the baseline
  model. Some member always has the correct negative sign on the conflict
  coefficient.

### 3. Shape of the good region

In the two p = 300 conflict settings, the 1-SE set is a diagonal band in
(zeta, s) (see the layout figures). At p = 1000 the set is too wide to form a
band: the slopes below are +0.41 and +0.53. Along it the negative threshold \(\zeta+\tau\) is nearly
constant: regressing \(\log(\zeta+\tau)\) on \(\log\zeta\) within the set gives
a median slope of -0.07 (SNR 1e4) and -0.06 (SNR 1e5). Regressing
\(\log\tau\) alone gives slopes of -0.34 and -0.43
([band_slope.R](band_slope.R)). As zeta falls by two
decades, the good models keep about the same penalty on negative coefficients.

None of the three constructions is parameterized that way. A grid built from
pairs \((\zeta,\ \zeta^-)\), with \(\zeta^-\geq\zeta\) taken from the same
geometric sequence as zeta, would put its rows along the band. This is
untested.

### Takeaways

- For choosing the penalty, the construction does not matter in these
  settings. The fraction grid's extra machinery buys nothing over the
  rectangular grid. Seven values per zeta suffice.
- For exploring the equivalence set, the negative-threshold grid with per-fold
  rows is never worse. When the set is wide it reaches clearly more distinct
  sign patterns, at the price of also admitting somewhat worse models.

### Figures

- [results/cv_rpe_ratio.png](results/cv_rpe_ratio.png): CV-selected RPE over the
  ideal, by setting and grid.
- [results/layout_conflict_p300_b001.png](results/layout_conflict_p300_b001.png),
  [results/layout_conflict_p1000_b001.png](results/layout_conflict_p1000_b001.png),
  [results/layout_control_snr10_b001.png](results/layout_control_snr10_b001.png):
  grid points, the 1-SE set, the CV choice and the ideal pair in (zeta, s) for
  one replicate.
