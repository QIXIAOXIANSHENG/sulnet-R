# Building a lambda-alpha grid from the zeta-tau grid

Design note, 2026-12-07. Nothing here is implemented or tested. It assumes the
zeta-tau machinery as it is now: `getzt`/`getztlog` build the zeta grid, the ZT
solvers fit the sign-constrained column (tau = Inf) first, `ztsat` gives the
saturation values and `ztgrid` fills in the other columns
(`src/getlambda.f90`, `src/suniZTNET.f90`, `src/suniZTlogNET.f90`). The
background is in `dev/zeta_tau_grid_development/zeta_tau_rectangular_grid.md`.

## 0. Summary

- With unit factors (and, more generally, with \(\operatorname{pf3}\)
  proportional to \(\operatorname{pf1}\)) lambda-alpha and zeta-tau describe the
  same fits: \(\zeta=\lambda(1-\alpha)\) and \(\zeta+\tau=\lambda\alpha\). So no
  new theory is needed, and every grid boundary the zeta-tau code already
  computes carries over. I agree with the starting idea.
- The alpha bounds carry over directly. \(\alpha=1/2\) is \(\tau=0\), and the
  largest useful alpha follows from the saturation values \(\tau_{sat}(\zeta)\).
  Alpha should be spaced uniformly in \(\operatorname{logit}\alpha\), not
  linearly.
- The lambda bounds do not carry over to a single lambda vector. At a fixed
  lambda, raising alpha lowers the positive threshold \(\lambda(1-\alpha)\).
  So a rectangle in \((\lambda,\alpha)\) is a sheared parallelogram in
  \((\zeta,\tau)\). Each alpha column then covers a different range of
  positive thresholds. This is the "alpha > 0.5 only lowers the effective
  zeta" effect reported in `inst/simulation/binomial_tuned/README_tuned.md`.
- Recommendation: share alpha across the grid and let lambda depend on alpha,
  \(\lambda_{km}=\zeta_k/(1-\alpha_m)\). glmnet handles its elastic-net alpha
  the same way. Every row is then a zeta-tau row, and the grid is a zeta-tau
  grid with a constant-ratio tau matrix
  \(\tau_{km}=\zeta_k(r_m-1)\). The existing ZT solvers can fit it through one
  new `ztgrid` mode. LA then inherits the sign-constrained column, the
  saturation values, the warm starts, the CV refit of the full-data matrix and
  the zeta-tau 1-SE rule.
- Sum-rate is the same family (sum \(=\lambda\), rate
  \(=\alpha/(1-\alpha)\)), so whatever is chosen for LA also gives the SR grid.

## 1. The correspondence

Thresholds of coefficient \(j\), as in the native coordinate updates:

| parameterization | positive threshold | negative threshold |
| --- | --- | --- |
| zeta-tau | \(\zeta\operatorname{pf1}_j\) | \(\zeta\operatorname{pf1}_j+\tau\operatorname{pf3}_j\) |
| lambda-alpha | \(\lambda(1-\alpha)\operatorname{pf1}_j\) | \(\lambda\alpha\operatorname{pf3}_j\) |
| sum-rate | \(\frac{s}{1+\omega}\operatorname{pf1}_j\) | \(\frac{s\omega}{1+\omega}\operatorname{pf3}_j\) |

### Unit factors

Write \(\zeta^-=\zeta+\tau\) for the negative threshold and
\(r=\zeta^-/\zeta\) for the threshold ratio. Then

\[
\zeta=\lambda(1-\alpha),\quad \zeta^-=\lambda\alpha,\qquad
\lambda=\zeta+\zeta^-=2\zeta+\tau,\quad
\alpha=\frac{\zeta^-}{\zeta+\zeta^-},\qquad
r=1+\frac{\tau}{\zeta}=\frac{\alpha}{1-\alpha}=\omega,\quad s=\lambda .
\]

- \(\tau=0\iff\alpha=1/2\iff\omega=1\): the lasso.
- \(\tau=\infty\) at a fixed \(\zeta\) is the limit \(\alpha\to1\),
  \(\lambda\to\infty\) with \(\lambda(1-\alpha)=\zeta\) held fixed. It has no
  finite lambda-alpha coordinates. The lambda-alpha cell \(\alpha=1\) at a
  finite lambda is a different and much less useful limit: \(\zeta=0\), so the
  positive side is unpenalized. That is the case `suni2D` refuses when
  \(n<p\).
- \(\alpha=\zeta^-/(\zeta+\zeta^-)\) is the probability
  \(P(\theta_j>0)\) under the asymmetric Laplace prior that the zeta-tau note
  already mentions, and \(\operatorname{logit}\alpha=\log r\). The
  negative-threshold zeta-tau grid already spaces this quantity uniformly.

### Geometry

Use the coordinates \((\log\zeta,\log r)\):

- a zeta-tau row (fixed \(\zeta\)) is a vertical line;
- a lambda-alpha column (fixed \(\alpha\)) is a horizontal line, a ray of
  fixed ratio;
- a lambda-alpha row (fixed \(\lambda\)) is the curve
  \(\log\zeta=\log\lambda-\log(1+r)\). As alpha grows along it, zeta falls.

So along a fixed-lambda row the fit keeps changing even after the sign
constraint has saturated: it slides down the sign-constrained path because
zeta keeps falling. A lambda-alpha row mixes two things, the strength of the
sign penalty and the overall amount of shrinkage. A fixed-zeta row separates
them.

### Penalty factors

- If \(\operatorname{pf3}=\kappa\operatorname{pf1}\) for one constant
  \(\kappa\), the map is still exact. The ratio is \(r=\kappa\omega\) in
  lambda-alpha and \(r=1+\kappa\tau/\zeta\) in zeta-tau, so
  \(\zeta=\lambda(1-\alpha)\) and \(\tau=\zeta(\kappa\omega-1)/\kappa\). The
  lasso is then \(\alpha=1/(1+\kappa)\), not \(1/2\). Because `suni2D` requires
  \(\alpha\ge1/2\), the lasso cannot be reached when \(\kappa>1\). When
  \(\kappa<1\), \(\alpha=1/2\) has a lighter negative side than positive side
  (\(\tau<0\)), which is outside zeta-tau. Standardization multiplies
  \(\operatorname{pf1}_j\) and \(\operatorname{pf3}_j\) by the same
  \(\operatorname{sd}(F_j)\), so \(\kappa\) is unchanged. `ztkappa` returns
  \(\kappa\) exactly in this case.
- If the ratios \(\operatorname{pf3}_j/\operatorname{pf1}_j\) differ, there is
  no exact map. In lambda-alpha, \(\alpha=1/2\) is then not the lasso for any
  column whose ratio differs from 1. A column with \(\operatorname{pf3}_j=0\)
  has an unpenalized negative side at every alpha, which is why
  `sign.penalty = "prior"` is refused for LA. Zeta-tau is the parameterization
  that stays meaningful there. An automatic LA grid could at most use
  \(\kappa_{\mathrm{ref}}\) approximately, as the negative-threshold grid does.

## 2. What the zeta-tau machinery already provides

1. The zeta grid \(\zeta_1=(1+10^{-9})\zeta_{\max}>\dots>\zeta_K=\epsilon\zeta_{\max}\)
   (`getzt`/`getztlog`, \(\epsilon\) = `lambda.factor`).
2. The sign-constrained path \(\widehat\theta^+(\zeta_k)\), the tau = Inf
   column, which the solver fits first.
3. \(\tau_{sat}(\zeta_k)\) from `ztsat`, and from it the saturation ratio
   \[
   r_{sat}(\zeta_k)=1+\kappa\,\tau_{sat}(\zeta_k)/\zeta_k ,
   \qquad
   \alpha_{sat}(\zeta_k)=\frac{r_{sat}(\zeta_k)}{\kappa+r_{sat}(\zeta_k)} .
   \]

Together these define the region where fits differ:

\[
\mathcal R=\{(\zeta,r):\ \zeta_K\le\zeta\le\zeta_1,\ 1\le r\le r_{sat}(\zeta)\}.
\]

Above \(\zeta_1\) every fit with \(r\ge1\) is zero. To the right of
\(r_{sat}(\zeta)\) the fit is \(\widehat\theta^+(\zeta)\). Below \(\zeta_K\)
lies the region the zeta path deliberately leaves out. So the boundaries a
lambda-alpha grid needs are \(\zeta_1\), \(\zeta_K\), \(r=1\) and the curve
\(r_{sat}(\zeta)\), and all of them are already computed.

Expected shape (to check on data): \(r_{sat}(\zeta_1)=1\). As zeta falls,
\(\tau_{sat}\) stays roughly bounded, because a column in sign conflict keeps
a gradient of roughly fixed size, while zeta shrinks. So \(r_{sat}\) grows
roughly like \(1/\zeta\), and \(\max_k r_{sat}(\zeta_k)\) is usually reached at
\(\zeta_K\). It may be \(10^2\) to \(10^4\).

## 3. What the current `getla` grid does

`getla` calls `getzt` with both factors equal to \(\epsilon\), so it still uses
the old \(|z-t|\) tau grid that zeta-tau no longer uses. `getla`, `getsr` and
their binomial versions are its last users. From it:

- \(\lambda_k=2\zeta_k\) for every alpha.
- `maxa = MAX(0.5, min_a/(max_l + max_a))` is always 0.5, because the second
  argument is at most \(\epsilon\).
  `mina` \(=1/(1+\epsilon\min(1,|z-t|/\max(z,t)))\). The names are swapped:
  `mina` is the largest alpha. With univariate priors (\(t=0\)) it is
  \(1/(1+\epsilon)=0.9999\) for \(\epsilon=10^{-4}\). The upper end of alpha
  is set by `lambda.factor`, not by the data.
- Alpha is spaced linearly. With the defaults (`nalpha = 20`,
  \(\epsilon=10^{-4}\)) the ratios \(r=\alpha/(1-\alpha)\) are

  | alpha | 0.5 | 0.526 | 0.553 | ... | 0.737 | ... | 0.921 | 0.947 | 0.974 | 0.9999 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | r | 1 | 1.11 | 1.24 | ... | 2.80 | ... | 11.7 | 18.0 | 36.9 | \(10^4\) |

  Half of the columns have \(r<2.8\), and the final step from 36.9 to
  \(10^4\) covers 61% of the log-ratio range.
- Because lambda is the same for every alpha, column alpha covers the positive
  thresholds \([2(1-\alpha)\epsilon\zeta_{\max},\ 2(1-\alpha)\zeta_{\max}]\).
  At \(\alpha=0.974\) the top is \(0.053\zeta_{\max}\). The larger positive
  thresholds that this column skips would mostly repeat sign-constrained
  fits, which columns with smaller alpha reach (Section 4). The real cost is
  at the bottom. At \(\alpha=0.9999\) the positive thresholds run from
  \(2\times10^{-4}\) down to \(2\times10^{-8}\) of \(\zeta_{\max}\), which is
  nearly unpenalized. This matches the README_tuned observation in binomial
  model 1.
- The 1-SE rule in `getmin2D` (still open) prefers the largest alpha, then the
  largest lambda. At a fixed lambda a larger alpha lowers zeta, so "largest
  alpha" does not mean "most regularized".
- `getsr` uses the same bounds, \(\omega\in[1,1/\epsilon]\), and the same
  \(\lambda=2\zeta\), but it spaces the rates logarithmically. That is the
  spacing recommended below.

## 4. The proposal as stated: a rectangle with zeta-tau bounds

The alpha bounds transfer exactly:

\[
\alpha_{\min}=\tfrac12\ (\tau=0),\qquad
\alpha_{\max}=\frac{r_{\max}}{1+r_{\max}},\quad
r_{\max}=(1+\delta)\max_k r_{sat}(\zeta_k).
\]

At positive threshold \(\zeta_k\), every \(\alpha\ge\alpha_{\max}\) gives
\(\widehat\theta^+(\zeta_k)\).

The smallest lambda box that contains \(\mathcal R\) is, with unit factors,

\[
\lambda_{\min}=2\zeta_K,\qquad
\lambda_{\max}=\max_k\bigl(2\zeta_k+\tau_{sat}(\zeta_k)\bigr),
\]

the largest lambda at which some row still reaches its saturation point
(`dev/lambda_alpha_grid_development/lambda_alpha_grid_design.md`). A column
does not need to start from an all-zero fit. The cells a larger
\(\lambda_{\max}\) would add, at high alpha and large zeta, have
\(r\ge r_{sat}(\zeta)\) and only repeat the sign-constrained fit
\(\widehat\theta^+(\zeta)\). An earlier version of this note used
\(\lambda_{\max}=(1+r_{\max})\zeta_1\) for that reason and overstated the
waste.

Cells inside the box but outside \(\mathcal R\) are of three kinds:

- zero fits above \(\zeta_1\) at small alpha, which occur only when
  \(\lambda_{\max}>2\zeta_1\);
- cells with \(r\ge r_{sat}(\zeta)\), which repeat
  \(\widehat\theta^+(\zeta)\) and are cheap with warm starts;
- cells whose positive penalty \(\lambda(1-\alpha)\) is below \(\zeta_K\). In
  the lowest row the positive penalty falls to
  \(2\zeta_K/(1+r_{\max})\), which is \(\zeta_K/47\) in the design note's
  Gaussian example, where 56 of 144 cells lay below the zeta range. These
  are new fits beyond the zeta path, and with p > n they can be slow and
  close to unpenalized on the positive side.

Two further points:

- The positive thresholds \(\lambda_k(1-\alpha_m)\) do not fall on the zeta
  grid. So `tausat`, the warm-start rule `gridIndexZTauto` and `get1seZT`
  cannot be reused without interpolating in zeta.
- The cells below \(\zeta_K\) can be masked (skipped and set to NA, which CV
  already handles), at the cost of a mask in `suniLANET`/`suniLAlogNET`.

Verdict: this works with the current solvers and keeps lambda and alpha as two
shared vectors. Its costs are the cells below the zeta path and the lack of
alignment with the zeta grid.

## 5. Recommended: shared alpha, lambda depending on alpha

Use the same alpha values in every row, and give each alpha its own lambda
path that runs over the zeta-tau zeta grid:

\[
\alpha_m=\frac{r_m}{\kappa+r_m}\quad(\text{shared}),\qquad
\lambda_{km}=\frac{\zeta_k}{1-\alpha_m}=\zeta_k\,\frac{\kappa+r_m}{\kappa}.
\]

With unit factors, \(\alpha_m=r_m/(1+r_m)\) and \(\lambda_{km}=\zeta_k(1+r_m)\).

### Properties

- Every row is a zeta-tau row. All cells of row \(k\) have positive threshold
  \(\zeta_k\), and moving along the row changes only the negative threshold.
  Every column is an ordinary one-parameter path with fixed asymmetric
  factors.
- The top row is zero in every column, because
  \(\zeta_1\ge\) the largest positive score and
  \(r\zeta_1\ge\zeta_1\ge\) the largest negative score. It is exactly the
  entry point of every column when the largest positive score is at least
  the largest negative score. That holds for univariate-slope priors, whose
  scores \(q_j\) are nonnegative. Otherwise the high-alpha columns start with
  a few repeated zero rows.
- The bottom row has positive threshold \(\zeta_K=\epsilon\zeta_{\max}\) in
  every column, so no column goes below the zeta path. The "alpha = 1 at a
  finite lambda" problem disappears.
- In zeta-tau coordinates, \(\tau_{km}=\zeta_k(r_m-1)/\kappa\), a
  constant-ratio tau matrix. It completes the family of zeta-tau grids:

  | grid | down a column | within a row |
  | --- | --- | --- |
  | rectangular | tau constant | geometric tau up to \(\tau_{\max}\), plus Inf |
  | negative threshold | position constant | ratio geometric from 1 to \(r_{sat}(\zeta_k)\), plus Inf |
  | lambda-alpha (this) | ratio (alpha) constant | ratio geometric from 1 to \(r_{\max}\) |

- Cells with \(r_m\ge r_{sat}(\zeta_k)\) repeat \(\widehat\theta^+(\zeta_k)\).
  The rectangular zeta-tau grid has the same duplication above
  \(\tau_{sat}(\zeta_k)\). Such cells are cheap, because the warm start copies
  the fit just computed.

### Grid choices

- **Alpha columns** (`nalpha` = \(M\)). There are two variants.
  1. _With a sign-constrained column._ Column 1 is \(\alpha=1\), fitted as the
     hard constraint (native tau code \(-1\)). In this grid, \(\alpha=1\) in row
     \(k\) is the limit \(\lambda\to\infty\) with \(\lambda(1-\alpha)=\zeta_k\),
     which is \(\widehat\theta^+(\zeta_k)\). The other \(M-1\) columns are
     \(r_j=r_{\max}^{\,j/(M-1)}\), \(j=M-2,\dots,0\): from one step below
     \(r_{\max}\) down to \(r=1\) (the lasso). This mirrors the rectangular
     zeta-tau grid (Inf, values below \(\tau_{\max}\), then 0) and your
     2026-11-28 decision to keep a real Inf column, so that CV folds refit
     the hard constraint.
  2. _All finite._ \(r_j=r_{\max}^{\,j/(M-1)}\), \(j=M-1,\dots,0\). By the KKT
     conditions, the column \(\alpha_{\max}\) equals the tau = Inf column on
     the full data. Folds refit \(\alpha_{\max}\) as a finite value and may
     not saturate.

  Variant 2 was chosen on 2026-12-07: lambda-alpha has no tau = Inf case
  (Section 8). Variant 1 would have given \(\alpha=1\) a new meaning (the
  sign-constrained fit instead of "no positive penalty") and an `Inf` lambda
  entry.
- **\(r_{\max}\)**: \((1+\delta)\max_k r_{sat}(\zeta_k)\) with
  \(\delta=10^{-6}\), as for \(\tau_{\max}\). If
  \(\max_k r_{sat}=1\), tau has no effect and the grid collapses to
  \(\alpha=1/2\), as the rectangular zeta-tau grid does when
  \(\tau_{\max}=0\).
- **Spacing**: uniform in \(\log r=\operatorname{logit}\alpha\), for the three
  reasons given for the negative-threshold grid: thresholds are scale
  parameters, entry and exit points of negative coefficients spread roughly
  log-uniformly, and \(\operatorname{logit}\alpha\) is the log-odds of the
  prior sign. A shared alpha has a cost. A row with a small \(r_{sat}\) uses
  only the first few columns. With \(r_{\max}=10^3\) and \(M=20\) the step is
  \(\times1.44\), so a row with \(r_{sat}=3\) gets
  \(r\in\{1,1.44,2.07,2.98\}\) before saturating. The rectangular zeta-tau
  grid pays the same price. If it matters, raise `nalpha`, or use the
  row-dependent grid of Section 6. Capping \(r_{\max}\) to ignore the smallest
  zeta rows is possible, but I would not do it by default.

### Implementation sketch (reuse first)

1. **`ztgrid`**: add `itgrid = 4`, "constant ratio". After column 1
   (tau = Inf) and `ztsat`, set
   `rmax = (1 + margin) * MAXVAL(1 + kappa*tausat(k)/uzeta(k))` over the rows
   with `satok(k) == 1`. Fill `utau(k, 1) = -1` (variant 1) and
   `utau(k, l) = uzeta(k)*(r_l - 1)/kappa` for `l = 2, ..., ntau`, with
   `r_l = rmax**(DBLE(ntau - l)/DBLE(ntau - 1))`, so that the last column is
   \(\tau=0\). Return `rmax` in the `taumax` slot. The Gaussian and binomial
   ZT solvers both call `ztgrid`, so one branch serves both families.
   `gridIndexZTauto` already handles any tau matrix that comes with
   saturation values.
2. **`suniLApath`/`suniLAlogpath`, automatic grid**: call the ZT path with
   `itgrid = 4` and relabel the result:
   `alpha = r/(kappa + r)` (reverse the columns to increasing alpha),
   `lambda` = the nlambda by nalpha matrix \(\zeta_k(\kappa+r_m)/\kappa\)
   (`Inf` in the \(\alpha=1\) column). Keep `zeta`, `tau`, `tau.sat` and
   `kappa` in the object.
3. **Supplied grids**: a supplied lambda vector and alpha vector is a true
   lambda-alpha rectangle, so it stays on `suniLANET`/`suniLAlogNET`. A
   supplied alpha vector with an automatic lambda becomes the constant-ratio
   matrix for those alphas and is fitted with `itgrid = 3`. It needs no
   saturation values.
4. **`cv.suni2D`**: the folds refit the full-data \((\zeta,\tau)\) matrix
   through the existing `zt.rows` path (`itgrid = 3`), which follows the rule
   that every fold refits the same penalty values. Select with `get1seZT` on
   \((\zeta,\tau)\) and report \((\lambda,\alpha)\). This also closes the open
   LA 1-SE item.
5. **`coef`/`predict`**: map \((\lambda,\alpha)\) to
   \((\zeta=\lambda(1-\alpha),\ \tau=\zeta(\kappa\omega-1)/\kappa)\) and use
   `coefZTrows`. The \(\alpha=1\) column has to be addressed by zeta (or row).
6. **Code that would become dead**: `getla`, `getlalog`, `getsr`, `getsrlog`
   and the tau half of `getzt`/`getztlog`. `gridIndexLA`/`gridIndexSR` stay
   for supplied rectangles.

For the binomial family the coordinate updates are already shared:
`sunilogpath` uses `ppos*pf` and `pneg1*pf + pneg3*pf3` for all three
parameterizations, so the binomial LA and ZT fits already differ only in how
the cells are labelled.

## 6. Alternative: LA as a view of the negative-threshold zeta-tau grid

In lambda-alpha coordinates, row \(k\) of the negative-threshold grid has
alpha from \(1/2\) to \(\alpha_{sat}(\zeta_k)\), uniform in logit, plus the
tau = Inf column (\(\alpha=1\), \(\lambda=\infty\)). It is a lambda-alpha grid
with row-dependent alpha. Every cell lies in \(\mathcal R\) and no cell is a
duplicate. It needs no new code beyond relabelling. The drawback is that alpha
is not shared: there is no column of fixed "sign confidence", and CV surfaces
can only be plotted by position, as now. Use this if lambda-alpha is meant
only as a reporting coordinate.

## 7. Sum-rate

Sum-rate is the same family: sum \(=\lambda\) and rate
\(\omega=\alpha/(1-\alpha)=r/\kappa\). Whatever grid is chosen for LA gives
the SR grid by relabelling. I suggest one builder for both, with SR as a
relabelled LA, or retiring the automatic SR grid.

## 8. Decisions

Made (2026-12-07):

- Zeta-tau stays the main parameterization. Lambda-alpha is a second view in
  which each alpha column fixes the ratio of the negative to the positive
  penalty.
- Lambda-alpha has no tau = Inf case: every candidate has finite penalties,
  and the hard-constraint fit is used only to calibrate the bounds (Section 5,
  variant 2).
- Sum-rate will probably be removed.

Open:

1. The lambda axis: the shared-lambda rectangle of Section 4 (the design in
   `lambda_alpha_grid_design.md`) or lambda by alpha (Section 5). The timing
   and cv.min comparison is in `design_compare/README.md`. Over 6 models x 30
   replicates, lambda by alpha was 1.5 to 3 times faster (4 to 9 times at a
   tight tolerance), with the same cv.min error on four models. On bin1 the
   rectangle was worse through its cells below the zeta path. On lin4 its
   apparent advantage was a solver-convergence effect.
2. With \(\operatorname{pf3}=\kappa\operatorname{pf1}\) and \(\kappa\ne1\):
   start alpha at the lasso point \(1/(1+\kappa)\), which means relaxing the
   \(\alpha\ge1/2\) check, or keep \(\alpha\ge1/2\).
3. With non-proportional \(\operatorname{pf3}\): make the automatic LA grid an
   error, or approximate it with \(\kappa_{\mathrm{ref}}\).
4. For Section 5, the output shape: `lambda` as an nlambda by nalpha matrix plus a `zeta`
   vector, like `fit$tau` for the negative-threshold grid.

## 9. Checks before adopting

- **Equivalence.** With unit factors, and again with \(\kappa=2\), fit the
  same cells with `suniLANET` (one alpha at a time with its lambda vector)
  and with the ZT route. The coefficients should agree to solver tolerance.
- **Endpoints.** The top row is zero in every column. The bottom row has
  positive threshold \(\zeta_K\). In variant 2, the \(\alpha_{\max}\) column
  equals the tau = Inf column on the full data.
- **\(r_{sat}\) profile.** On a few simulated and real data sets, check where
  the maximum occurs and how large it is. This sets `nalpha` and decides
  whether a cap is needed.
- **Selection.** Rerun a subset of the `linear_tuned` and `binomial_tuned`
  models with the new LA grid against the rectangular and negative-threshold
  zeta-tau grids. I expect cv.min to tie, as in `grid_compare`, and LA to stop
  trailing in binomial model 1.
- **Timing.** Compare CV wall time with the zeta-tau grids.
