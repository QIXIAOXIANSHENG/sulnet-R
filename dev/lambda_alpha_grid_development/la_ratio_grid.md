# Generating the la_ratio grid

This grid gives every ratio of the negative to the positive threshold its own
lambda sequence: \(\lambda_{km}=\zeta_k(1+r_m)\). It is the grid of
`design_compare/` (`build_grids` in `design_compare/la_lib.R`). It is built
from one zeta-tau calibration fit and fitted as a zeta-tau grid, with a
supplied tau matrix. Unit penalty factors are assumed (pf3 = pf1); see the
last section for pf3 = κ·pf1.

## Steps

1. **Calibration fit.** Fit the sign-constrained zeta-tau path on the full
   data:

   ```r
   cal <- suni2D(x, y, family = family, method = "zeta_tau", tau = Inf,
     lambda.factor = lambda.factor, nzeta = 100, ...)
   ```

   This gives the automatic zeta grid \(\zeta_1>\dots>\zeta_K\)
   (`cal$zeta`). It also gives the saturation values \(T_k\)
   (`cal$tau.sat`), the smallest tau at which the fit at \(\zeta_k\) is the
   sign-constrained fit.

2. **Rows.** Keep the rows with \(\zeta_k>0\) and a finite \(T_k\). \(T_k\)
   is NA when the sign-constrained fit at \(\zeta_k\) was not computed: the
   binomial path stopped early, the row exceeded pmax, or the pass limit was
   reached.

3. **Largest ratio.**
   \[
   r_{\max}=1+\max_k T_k/\zeta_k .
   \]
   If \(r_{\max}\le 1+10^{-12}\) (every \(T_k=0\)), set \(r_{\max}=2\).

4. **Ratios.** \(M=20\) values, geometric from 1 to \(r_{\max}\):
   \[
   r_m=r_{\max}^{(m-1)/(M-1)},\qquad m=1,\dots,M,
   \]
   with \(r_1=1\) set exactly. In lambda-alpha terms
   \(\alpha_m=r_m/(1+r_m)\), with \(\alpha_1=0.5\) exactly.

5. **Tau matrix.** One row per kept \(\zeta_k\) (decreasing) and one column
   per ratio, largest ratio first, so that every row is decreasing, as
   `suni2D` requires. Column \(j\) holds ratio \(r_{M+1-j}\):
   \[
   \tau_{kj}=\zeta_k\,(r_{M+1-j}-1),
   \]
   and the last column is set to exactly 0.

6. **Fit and CV.** Pass the matrix as it is:

   ```r
   fit <- suni2D(x, y, family = family, method = "zeta_tau",
     zeta = zeta, tau = tau, ...)
   cvfit <- cv.suni2D(x, y, family = family, method = "zeta_tau",
     zeta = zeta, tau = tau, foldid = foldid, ...)
   ```

   Every training fold refits the full-data zeta vector and tau matrix.

7. **Lambda-alpha labels.** Cell \((k,m)\) is
   \(\lambda_{km}=\zeta_k(1+r_m)\) and \(\alpha_m\). Its positive threshold
   is \(\lambda_{km}(1-\alpha_m)=\zeta_k\) and its negative threshold is
   \(\lambda_{km}\alpha_m=\zeta_k r_m\).

```r
la_ratio_grid <- function(cal, M = 20) {
  ok <- is.finite(cal$tau.sat) & cal$zeta > 0
  z <- cal$zeta[ok]
  t <- cal$tau.sat[ok]
  rmax <- 1 + max(t / z)
  if (!(rmax > 1 + 1e-12)) rmax <- 2
  r <- exp(seq(0, log(rmax), length.out = M))
  r[1L] <- 1
  alpha <- r / (1 + r)
  alpha[1L] <- 0.5
  tau <- outer(z, rev(r) - 1)          # columns: largest ratio first
  tau[, M] <- 0
  list(zeta = z, tau = tau, r = r, alpha = alpha,
    lambda = outer(z, 1 + r))          # K x M, column m = ratio r_m
}
```

The grid has \(K\times M\) cells. On the full data the first column
(\(r_{\max}\)) is at or above saturation in every row, so it reproduces the
calibration fit.

## Warm starts

The fit already uses the zeta-tau code (`itgrid = 3`), and its order needs no
change. Columns go one at a time, largest ratio first, with zeta decreasing
within each. The first column's fits give the saturation values. Each later
cell starts from the nearer of the two stronger neighbours already fitted
(`gridIndexZTauto`).

## Possible speed-ups

**1. Skip saturated cells.** A cell with \(\tau_{kj}\ge T_k\) has exactly the
fit of the first column at the same \(\zeta_k\). The solver's saturation value
is a KKT certificate computed from that fit. `gridIndexZTauto` already makes
such a cell copy its left neighbour, but the solver still runs one full pass
(all p predictors) to confirm it. Copying the stored fit and moving to the
next cell would save that pass. The condition goes in the cell loop of
`suniZTNETpath` and of the binomial path. It applies after the first column,
when the row's first-column fit was computed and has no negative coefficient.
That fit is then the sign-constrained fit. With a negative coefficient,
`tau.sat` equals the column's own tau and nothing would be skipped anyway.

Saturated cells in the full-data la_ratio fit, replicate 1 of each model of
the comparison (local data):

| model | \(r_{\max}\) | saturated cells after column 1 | full-data passes now | share of passes these cells cost |
| --- | --- | --- | --- | --- |
| lin1 | 51.7 | 1498 / 1900 (79%) | 10512 | 14% |
| lin4 | 10.8 | 1679 / 1900 (88%) | 4206 | 40% |
| lin6 | 17.2 | 875 / 1900 (46%) | 22815 | 4% |
| lin8 | 256.5 | 1062 / 1900 (56%) | 32180 | 3% |
| bin1 | 2.0 | 1900 / 1900 (100%) | 3414 | at least 56% |
| bin8 | 6.9 | 1431 / 1900 (75%) | 10262 | at least 14% |

Each fold computes its own saturation values from its own first column, so
the skip works there as well. Every skipped pass is a full sweep, so the time
saved can exceed the pass share. That still needs measuring. On bin1 every
\(T_k\) is 0, so all 20 columns repeat one path on the full data. The same
skip would speed up the default rectangular zeta-tau grid, whose columns above
saturation are also repeats.

**2. Build the grid inside the full-data fit.** Add a grid type
(`itgrid = 4`) to `ztgrid` that does steps 3 to 5 after the first column, as
`itgrid = 2` does for the negative-threshold grid. Before folds see the
matrix, set the first column to the finite \(\tau_{k1}=\zeta_k(r_{\max}-1)\).
On the full data this is the same fit, and it keeps tau = Inf out of the
grid. The folds keep `itgrid = 3`. This removes the separate calibration fit,
which took 0.7% to 2.9% of la_ratio's CV time in the comparison. The main
gain is one call instead of two.

## pf3 = κ·pf1

Write the grid in terms of the threshold ratio
\(\omega=(\zeta+\kappa\tau)/\zeta\) instead of r:

- \(\omega_{\max}=1+\kappa\max_k T_k/\zeta_k\);
- \(\tau_{kj}=\zeta_k(\omega-1)/\kappa\);
- \(\alpha=\omega/(\kappa+\omega)\);
- \(\lambda=\zeta(\kappa+\omega)/\kappa\).

With κ = 1 this is the grid above. Whether alpha then starts at \(1/(1+\kappa)\)
is open decision 2 in `lambda_alpha_grid.md`.
