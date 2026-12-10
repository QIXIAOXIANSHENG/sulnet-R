# Building a lambda–alpha grid from the zeta–tau path

I recommend a finite grid with one row per lambda and the same `nalpha` alpha values in every row. Use the existing zeta–tau path to set the range of the two axes, then fit their full Cartesian product. This gives each row the requested width, works with the current solvers, and lets a column have the same interpretation throughout the path. All columns are available for finite penalties, including a symmetric column at $\alpha=1/2$.

## What transfers exactly

With matching side factors (`pf1 = pf3` predictor by predictor), write the two scalar side penalties as $p_+=\zeta$ and $p_-=\zeta+\tau$. The product parameterization gives $p_+=\lambda(1-\alpha)$ and $p_-=\lambda\alpha$. The conversion for finite penalties with $p_++p_->0$ is therefore

$$
\lambda=2\zeta+\tau,\qquad
\alpha=\frac{\zeta+\tau}{2\zeta+\tau},\qquad
\zeta=\lambda(1-\alpha),\qquad
\tau=\lambda(2\alpha-1).
$$

Thus lambda is the sum of the two side penalties and alpha is the negative side's share. For example, $(\zeta,\tau)=(0.05,0.12)$ gives side penalties $(0.05,0.17)$ and $(\lambda,\alpha)=(0.22,17/22)$. The entire symmetric path $\tau=0$ lies at $\alpha=1/2$, with $\lambda=2\zeta$.

The factor condition matters in this package. The zeta–tau solver uses $\zeta\,\mathrm{pf1}_j+\tau\,\mathrm{pf3}_j$ on the negative side. The lambda–alpha solver uses $\lambda\alpha\,\mathrm{pf3}_j$ there. Under the displayed map their difference is $\zeta(\mathrm{pf1}_j-\mathrm{pf3}_j)$. With heterogeneous factor ratios, a single change of coordinates generally cannot match every predictor. I would limit the exact-grid option to matching effective factors and retain the native lambda–alpha fit for other factor choices. [Gaussian thresholds](../../src/suniLANET.f90) · [Binomial thresholds](../../src/suniLAlogNET.f90) · [Factor conventions](../../R/suni2D.r)

## Which boundaries to take

Use the geometric zeta sequence and the fitted saturation value $T_k=\mathrm{tau.sat}(\zeta_k)$ from the sign-constrained fit at each row. At fixed $\zeta_k$, the interval $0\leq\tau\leq T_k$ spans the symmetric fit through to a fit satisfying the hard sign constraint. Larger tau values give the same constrained solution on those data. The current `getla` and `getlalog` instead call `getzt` and `getztlog` directly, use their older score-based tau range to form alphas, and double zeta for lambda. Doubling zeta recovers exactly the symmetric column. The newer information comes from `ztsat` during the fit, followed by `ztgrid`. A prototype can read `zeta` and `tau.sat` from an existing fit. An automatic implementation needs only the constrained path to calibrate the bounds. [Grid routines](../../src/getlambda.f90) · [Existing grid design](../zeta_tau_grid_development/zeta_tau_rectangular_grid.md)

For positive zeta rows with known saturation, the smallest coordinate-wise box containing those intervals is

$$
\begin{aligned}
\lambda_{\min}&=2\min_k\zeta_k, &
\lambda_{\max}&=\max_k(2\zeta_k+T_k),\\
\alpha_{\min}&=\tfrac12, &
\alpha_{\max}&=\max_k\frac{\zeta_k+T_k}{2\zeta_k+T_k}.
\end{aligned}
$$

Take each maximum **after pairing** $T_k$ with its own $\zeta_k$. The row with the largest absolute $T_k$ can differ from the row with the largest relative asymmetry $T_k/\zeta_k$. The $\tau=\infty$ fit serves only to measure the finite $T_k$ during full-data calibration. Every candidate passed to the lambda–alpha solver and to CV has finite penalties. A missing $T_k$ from a stopped path should stay marked as unknown. Bounds estimated from completed rows describe those rows only.

## How I would place the points

1. **Lambda rows.** Place `nlambda` values geometrically from $\lambda_{\max}$ down to $\lambda_{\min}$. The values $2\zeta_k$ mark where the original symmetric path lies. If its strong endpoint $2\zeta_{\max}$ falls strictly inside the interval, it can replace the nearest interior lambda to preserve that endpoint at the same grid size.
2. **Alpha columns.** Write $r=\alpha/(1-\alpha)$ for the negative-to-positive penalty ratio. Space `nalpha` values geometrically from $r=1$ to $r_{\max}=1+\max_k(T_k/\zeta_k)$, and set $\alpha=r/(1+r)$. This gives the same resolution to a doubling from 1 to 2 as to a doubling from 10 to 20. Set the first alpha to exactly $1/2$. With a single requested column use $1/2$.
3. **Fit all pairs.** Each lambda row gets the complete alpha vector. A cell whose implied tau exceeds the saturation estimate still has valid finite penalties. Keep it in the grid. Removing cells after constructing the axes would give rows different lengths. Honor user-supplied axis values and pass the same two numerical vectors to every CV fold. The existing Gaussian, binomial and CV interfaces already accept this layout. [Gaussian path](../../R/suniLApath.r) · [Binomial path](../../R/suniLAlogpath.R) · [CV grid reuse](../../R/cv.suni2D.r)

If every calibration row has $T_k=0$, the reference path supplies no positive upper bound on asymmetry. The symmetric path alone then gives one column in every row. If a fixed width greater than one is requested even in this case, a simple explicit fallback is $r_{\max}=2$, giving $\alpha\in[1/2,2/3]$ in every row. That factor of two is a spacing convention. Repeating $1/2$ would collapse to a single column when the package deduplicates a supplied alpha vector.

## Fit order and warm starts

Visit lambda rows from largest to smallest. Within each row, visit alpha from $1/2$ to its largest value. For a cell $(\lambda_i,\alpha_j)$, the natural warm start is the fitted cell directly above it, $(\lambda_{i-1},\alpha_j)$. If $\lambda_i=q\lambda_{i-1}$, both side penalties shrink by exactly $q$ and their ratio stays fixed. At a fixed lambda, moving right in alpha weakens the positive penalty and strengthens the negative one. This makes the vertical path a natural default even though the cell to the left was fitted more recently. On the first row, start each alpha from the solver's cold initialization and solve it. At large alpha, even the largest lambda can leave the positive side weakly penalized.

The current `gridIndexLA` already uses this visit order. For each later cell it searches earlier lambda rows for a predecessor at least as strongly penalized on *both* sides, then minimizes squared distance in the two log penalties (for the proposed grid with $\lambda>0$ and $\alpha<1$). The cell directly above is always eligible geometrically. I would keep this rule in the package. For a simpler implementation, use the vertical predecessor alone. For either policy, seed only from a successfully computed cell and retain the solver's full predictor checks. If the chosen cell was skipped, try an available stronger lambda at the same alpha, then use a cold start if needed. [Grid traversal](../../src/auxiliary.f90) · [Gaussian initialization](../../src/suniLANET.f90) · [Binomial initialization and stopping](../../src/sunilogpath.f90)

On the seeded example below, I compared the package traversal with fitting a separate decreasing-lambda path per alpha. Both policies completed the 24-by-6 grid with identical linear predictors and the same total passes, 1,112 for Gaussian and 2,194 for binomial. On a 6-by-24 grid over the same bounds, the package used 1,185 Gaussian passes versus 1,206 for the vertical rule, and 2,980 binomial passes versus 2,964. These are solver pass counts on one dataset. They give little reason to change the current traversal for the proposed grid.

## A numerical check and a decision criterion

I checked three supplied $(\zeta,\tau)$ pairs, $(0.05,0)$, $(0.05,0.12)$ and $(0.10,0.30)$, against their converted lambda–alpha fits using the repository's R paths and native library. The largest absolute differences across slopes and intercepts were approximately $1.1\times10^{-16}$ for Gaussian fits and $1.7\times10^{-16}$ for binomial fits. Both used unit factors, a supplied prior of eight ones, `prior.scale = "raw"`, `prior.anchor = "none"`, `standardize = FALSE` and `eps = 1e-13`. The data for both checks were generated in R as follows.

```r
set.seed(917)
x <- matrix(rnorm(96 * 8), 96, 8)
eta <- 0.9 * x[, 1] - 1.3 * x[, 2] + 0.5 * x[, 3]
y_gaussian <- eta + rnorm(96)
y_binomial <- rbinom(96, 1, plogis(eta))
```

On the same example I built 24 zeta rows with `lambda.factor = 0.01`, took their saturation bounds, and crossed 24 log-spaced lambdas with six log-spaced ratios. Both solvers computed all 144 finite cells. The last column counts cells whose implied $\lambda(1-\alpha)$ fell outside the original zeta range.

| Family | Original minimum zeta | Maximum alpha | Zeta at minimum lambda and maximum alpha | Cells outside zeta range |
| --- | ---: | ---: | ---: | ---: |
| Gaussian | 0.010447 | 0.98936 | 0.00022236 | 56 / 144 |
| Binomial | 0.0016216 | 0.98817 | 0.00003838 | 55 / 144 |

The Gaussian corner gives a zeta about $1/47$ of the reference minimum. This follows from the shape of the grid. At $\lambda_{\min}=2\zeta_{\min}$ the symmetric cell already reaches $\zeta_{\min}$, so every $\alpha>1/2$ in that row gives a smaller positive penalty. I would keep those cells in the first version to preserve both the symmetric path's weak endpoint and equal row widths. If they consume too much of the budget, reduce the common upper ratio for *all* rows and compare the two grids on the same folds. This adjusts the amount of asymmetry explored while preserving the shape.

For that comparison I would use paired validation losses and the frequency with which CV selects the largest alpha or smallest lambda. Frequent selection at the largest alpha is a reason to retain the wider ratio range. Concentration at the symmetric end would support spending more columns near $r=1$. The existing sign-conflict and control designs provide two different settings for that check. [Grid comparison designs](../zeta_tau_grid_development/grid_compare/README.md)
