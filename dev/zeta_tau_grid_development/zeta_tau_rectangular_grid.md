# Building zeta-tau grid

## Building a rectangular zeta-tau grid

This note describes a practical automatic grid for the Gaussian `zeta_tau`
parameterization. It assumes that the solver receives the transformed design
matrix \(F=X\operatorname{diag}(w)\), after applying the same centering and
standardization used during fitting, and solves

\[
\frac{1}{2n}\lVert y-F\theta\rVert_2^2
+\zeta\sum_j\operatorname{pf1}_j|\theta_j|
+\tau\sum_j\operatorname{pf3}_j(-\theta_j)_+
+\frac{\lambda_2}{2}\sum_j\operatorname{pf2}_j\theta_j^2,
\]

with the intercept left out of the notation. Thus coefficient \(j\) has
positive-side threshold \(\zeta\operatorname{pf1}_j\) and negative-side
threshold \(\zeta\operatorname{pf1}_j+\tau\operatorname{pf3}_j\); these are the
thresholds of the coordinate update in `suniZTNETpath`. With unit factors
(\(\operatorname{pf1}=\operatorname{pf3}=1\)) a positive coefficient has
penalty \(\zeta\) and a negative coefficient has penalty \(\zeta+\tau\), and
every formula below reduces to that case. The factors are used exactly as the
solver receives them; when \(F\) is standardized they act on the standardized
columns. Excluded or constant columns should be removed before calculating the
grid, and every maximum over \(j\) below runs over the remaining columns.

Two column sets appear repeatedly:

- \(P=\{j:\operatorname{pf1}_j>0\}\), the columns with a zeta penalty. A column
  with \(\operatorname{pf1}_j=0\) is unpenalized at \(\tau=0\), apart from the
  quadratic term, and is present in every model.
- \(S=\{j:\operatorname{pf3}_j>0\}\), the columns whose negative side carries
  the tau penalty. Columns outside \(S\) are unaffected by tau.

For a fit with residual \(r\), write \(g_j=F_j^\top r/n\). A coefficient that
is zero satisfies the KKT conditions exactly when

\[
-(\zeta\operatorname{pf1}_j+\tau\operatorname{pf3}_j)\le g_j\le
\zeta\operatorname{pf1}_j .
\]

The quadratic term does not enter this condition because its gradient vanishes
at zero.

### 1. Build the zeta sequence

Fit the baseline model: the intercept, when one is fitted, and the columns
with \(\operatorname{pf1}_j=0\), using their quadratic penalty, while every
column in \(P\) is held at zero. With no unpenalized columns, the baseline
residual \(r^{(0)}\) is the centered \(y\) (or \(y\) itself without an
intercept). Calculate

\[
q=\frac{F^\top r^{(0)}}{n}, \qquad
\zeta_{\max}=\max_{j\in P}\frac{|q_j|}{\operatorname{pf1}_j}.
\]

At \(\tau=0\), this is the smallest zeta for which every column in \(P\) is
zero. Increasing tau only widens the zero interval above, so it is also a
common upper endpoint that remains valid for all \(\tau\geq0\). (The one
exception is a column with \(\operatorname{pf1}_j=0\),
\(\operatorname{pf3}_j>0\) and a negative baseline coefficient: tau shrinks
that coefficient and so changes the baseline residual, and the first rows at
positive tau may then contain a few nonzero coefficients. This is harmless for
the search.) When the baseline contains only the intercept and the weights are
univariate least-squares coefficients computed from the same data, each
\(q_j\) is nonnegative in exact arithmetic, but using the absolute value also
supports user-supplied weights and unpenalized columns.

Choose a lower ratio \(\epsilon_\zeta\), then construct a decreasing log-uniform
sequence:

\[
\zeta_k=\zeta_{\max}
\exp\left\{\frac{k}{K-1}\log(\epsilon_\zeta)\right\},
\qquad k=0,\ldots,K-1.
\]

A useful initial choice is \(K=100\) and
\(\epsilon_\zeta=10^{-3}\). Use a larger lower ratio if the weakest penalties
produce saturated or unstable fits. Add a small relative margin to
\(\zeta_{\max}\), such as multiplying it by \(1+10^{-9}\), if the first fitted
model must be exactly zero despite floating-point rounding.

### 2. Find the meaningful tau upper endpoint

For every \(\zeta_k\), fit the corresponding sign-constrained problem, which is
the \(\tau=\infty\) limit:

\[
\widehat\theta^+(\zeta_k)=
\arg\min_{\theta_j\geq0\ (j\in S)}
\left\{
\frac{1}{2n}\lVert y-F\theta\rVert_2^2
+\zeta_k\sum_j\operatorname{pf1}_j|\theta_j|
+\frac{\lambda_2}{2}\sum_j\operatorname{pf2}_j\theta_j^2
\right\}.
\]

Only the columns in \(S\) are constrained; the others keep both signs. With
unit factors and \(\lambda_2=0\) this is the nonnegative lasso. Using its
residual \(r_k\), calculate

\[
g_k=\frac{F^\top r_k}{n},
\qquad
\tau_{\mathrm{sat}}(\zeta_k)
=\max_{j\in S}\left[
\frac{-g_{kj}-\zeta_k\operatorname{pf1}_j}{\operatorname{pf3}_j}
\right]_+.
\]

This follows from the KKT conditions. A column of \(S\) that is zero in
\(\widehat\theta^+(\zeta_k)\) satisfies the asymmetric-penalty conditions once
\(-g_{kj}\le\zeta_k\operatorname{pf1}_j+\tau\operatorname{pf3}_j\); a positive
column has \(g_{kj}\geq\zeta_k\operatorname{pf1}_j\), so its term is zero; and
columns outside \(S\) already satisfy their own conditions. Once
\(\tau\geq\tau_{\mathrm{sat}}(\zeta_k)\), the asymmetric-penalty solution at
that zeta is therefore \(\widehat\theta^+(\zeta_k)\). Increasing tau further
cannot produce a new fit at that zeta. If \(S\) is empty,
\(\tau_{\mathrm{sat}}\equiv0\) and tau has no effect at all.

The preliminary sign-constrained path is therefore used only to locate where
the tau direction saturates. It must use the same transformed design,
intercept handling, standardization, exclusions, \(\operatorname{pf1}\),
\(\operatorname{pf2}\) and \(\lambda_2\) as the main solver, with the sign
constraint applied to the columns in \(S\) only.

### 3. Build one rectangular tau sequence

Set a common upper endpoint across all zeta values:

\[
\tau_{\max}=(1+\delta)
\max_k\tau_{\mathrm{sat}}(\zeta_k),
\]

where \(\delta\) is a small numerical margin, for example \(10^{-6}\) or
\(10^{-4}\). Then construct

\[
\mathcal T=\{0\}\cup
\left\{
\tau_{\max}
\exp\left(\frac{\ell}{L-1}\log\epsilon_\tau\right):
\ell=0,\ldots,L-1
\right\}.
\]

Sort the result in decreasing order if that is the solver's required path
order. A useful initial choice is \(L=20\) positive values and
\(\epsilon_\tau=10^{-3}\), plus the exact value zero. The zero value must be
added explicitly because a logarithmic sequence cannot contain it; it gives
the ordinary symmetric lasso endpoint.

Because tau multiplies \(\operatorname{pf3}\), rescaling
\(\operatorname{pf3}\) by a constant \(c\) rescales \(\tau_{\max}\) and the
whole tau sequence by \(1/c\) and leaves the fitted models unchanged.

If \(\tau_{\max}=0\), all fitted sign-constrained solutions already satisfy the
unconstrained KKT conditions at \(\tau=0\); this includes the case of an empty
\(S\). In that case use only \(\mathcal T=\{0\}\); repeated positive tau values
provide no additional solutions.

In R-like pseudocode:

```r
zeta_sequence <- function(F, y, pf1, pf2, lambda2, K = 100L,
                          zeta_min_ratio = 1e-3) {
  n <- nrow(F)
  P <- pf1 > 0
  # intercept and pf1 = 0 columns fitted, columns in P held at zero
  r0 <- baseline_residual(F, y, free = !P, pf2 = pf2, lambda2 = lambda2)
  q <- drop(crossprod(F, r0)) / n
  zeta_max <- max(abs(q[P]) / pf1[P]) * (1 + 1e-9)
  exp(seq(log(zeta_max), log(zeta_max * zeta_min_ratio), length.out = K))
}

saturation_path <- function(F, y, zeta, pf1, pf2, pf3, lambda2) {
  n <- nrow(F)
  S <- pf3 > 0
  tau_sat <- numeric(length(zeta))
  if (!any(S)) return(tau_sat)          # tau has no effect
  for (k in seq_along(zeta)) {
    # tau = infinity: theta_j >= 0 for j in S, other columns unconstrained
    fit <- fit_sign_constrained(F, y, zeta = zeta[k], pf1 = pf1, pf2 = pf2,
                                lambda2 = lambda2, nonneg = S)
    g <- drop(crossprod(F, fit$residual)) / n
    tau_sat[k] <- max(pmax((-g[S] - zeta[k] * pf1[S]) / pf3[S], 0))
  }
  tau_sat
}

make_zt_grid <- function(F, y, pf1 = rep(1, ncol(F)),
                         pf2 = rep(1, ncol(F)), pf3 = rep(1, ncol(F)),
                         lambda2 = 0, K = 100L, L = 20L,
                         zeta_min_ratio = 1e-3,
                         tau_min_ratio = 1e-3,
                         endpoint_margin = 1e-6) {
  zeta <- zeta_sequence(F, y, pf1, pf2, lambda2, K, zeta_min_ratio)
  tau_sat <- saturation_path(F, y, zeta, pf1, pf2, pf3, lambda2)

  tau_max <- (1 + endpoint_margin) * max(tau_sat)
  if (tau_max == 0) {
    tau <- 0
  } else {
    tau_positive <- exp(seq(log(tau_max),
                            log(tau_max * tau_min_ratio),
                            length.out = L))
    tau <- c(tau_positive, 0)
  }

  list(zeta = zeta, tau = tau,
       zeta_max = zeta[1], tau_max = tau_max,
       tau_sat = tau_sat)
}
```

The production implementation should handle the degenerate cases
\(\zeta_{\max}=0\) and empty \(P\) separately because `log(0)` is undefined.
The first means the baseline score contains no information for constructing a
regularization path; the second means no column carries a zeta penalty.

### 4. Diagnose and refine the grid

After fitting or cross-validation, inspect the selected grid cell and the
profiled validation loss.

- If the selected zeta is the smallest zeta and validation loss is still
  improving, reduce \(\epsilon_\zeta\) and extend the zeta path downward.
- If the selected positive tau is the smallest positive tau and its behavior
  differs materially from \(\tau=0\), reduce \(\epsilon_\tau\) or add more
  values near zero.
- If the selected tau is \(\tau_{\max}\), verify the KKT calculation and retain
  the endpoint. Values above it should reproduce the sign-constrained fit
  rather than improve the search.
- If many adjacent tau values give identical coefficients, reduce their number
  or concentrate values below the observed saturation region.
- If the validation minimum lies between widely spaced cells, insert values
  around that neighborhood and refit rather than making the entire initial
  grid much denser.

For cross-validation, generate the common rectangular grid once from the full
data and reuse exactly that grid in every fold so validation losses refer to
the same penalty pairs. If fold-specific preprocessing is used, each training
fold must still reconstruct its own \(F\) without using its validation
responses. A small endpoint margin helps with fold-to-fold numerical variation,
but the grid should also be checked for boundary selections.

## Building a zeta-dependent tau grid

A rectangular grid is unnecessary if the fitting routine can accept an
explicit list of \((\zeta,\tau)\) pairs. The saturation value calculated in
Step 2 already supplies a separate meaningful tau scale for every zeta. Use
that scale directly instead of replacing it with one global
\(\tau_{\max}\). The penalty factors enter only through
\(\tau_{\mathrm{sat}}(\zeta_k)\), which is computed as in Step 2.

Choose a common sequence of dimensionless fractions

\[
u_0=0, \qquad
u_\ell=\exp\left\{
\frac{\ell-1}{L-1}\log(\epsilon_u)
\right\},
\quad \ell=1,\ldots,L,
\]

where the positive values run from 1 down to \(\epsilon_u\). For example, use
\(L=20\) and \(\epsilon_u=10^{-3}\). For each \(\zeta_k\), define

\[
T_k=(1+\delta)\tau_{\mathrm{sat}}(\zeta_k),
\qquad
\tau_{k\ell}=u_\ell T_k.
\]

The resulting search points are

\[
\mathcal G=
\left\{(\zeta_k,\tau_{k\ell}):
k=1,\ldots,K,\;\ell=0,\ldots,L\right\}.
\]

This grid has the following interpretation for every zeta row:

- \(u=0\) is the symmetric lasso, \(\tau=0\).
- Small positive \(u\) values inspect the region close to the symmetric lasso.
- \(u=1\) reaches slightly beyond the KKT saturation point and therefore gives
  the sign-constrained solution \(\widehat\theta^+(\zeta_k)\), which is the
  nonnegative lasso with unit factors.

When \(T_k=0\), every fraction produces \(\tau=0\). Retain only one pair
\((\zeta_k,0)\) for that row.

R-like code for constructing the pair list after `zeta` and `tau_sat` have
been calculated is:

```r
make_zeta_dependent_pairs <- function(zeta, tau_sat, L = 20L,
                                      u_min = 1e-3,
                                      endpoint_margin = 1e-6) {
  stopifnot(length(zeta) == length(tau_sat),
            L >= 2L, u_min > 0, u_min < 1)

  # Descending positive fractions followed by the exact symmetric endpoint.
  u_positive <- exp(seq(log(1), log(u_min), length.out = L))
  u <- c(u_positive, 0)
  tau_limit <- (1 + endpoint_margin) * pmax(tau_sat, 0)

  rows <- vector("list", length(zeta))
  for (k in seq_along(zeta)) {
    if (tau_limit[k] == 0) {
      rows[[k]] <- data.frame(
        zeta_index = k,
        fraction_index = length(u),
        zeta = zeta[k],
        tau = 0,
        tau_fraction = 0
      )
    } else {
      rows[[k]] <- data.frame(
        zeta_index = k,
        fraction_index = seq_along(u),
        zeta = zeta[k],
        tau = tau_limit[k] * u,
        tau_fraction = u
      )
    }
  }

  grid <- do.call(rbind, rows)
  rownames(grid) <- NULL
  grid$grid_index <- seq_len(nrow(grid))
  grid
}
```

The solver interface must consume `grid$zeta` and `grid$tau` pairwise. Passing
their unique values to an interface that forms a Cartesian product would
recreate a much larger rectangular grid and would not implement this scheme.
Store fitted coefficients, intercepts, convergence status, and validation loss
against `grid_index`, while retaining `zeta_index` and `fraction_index` for
reshaping and plotting.

For warm starts, process zeta in decreasing order. Within each zeta row, the
code above processes tau from the saturated sign-constrained endpoint down to
zero. At a new pair, initialize from an already fitted pair whose thresholds
\(\zeta\operatorname{pf1}_j\) and
\(\zeta\operatorname{pf1}_j+\tau\operatorname{pf3}_j\) are at least as strong
for every column when one is available. Because the factors are nonnegative, a
pair whose zeta and tau are both at least as large always qualifies. Otherwise
use the nearest completed pair or a zero start.

For cross-validation, construct this pair list once from the full-data
preprocessing and reuse the exact same `(zeta, tau, grid_index)` rows in every
fold. Compare validation losses by `grid_index`. Because tau differs across
zeta rows, use `tau_fraction` when plotting the second grid direction; equal
fractions represent equal positions between the symmetric and sign-constrained
endpoints, whereas the absolute tau values are not shared across rows.

## Building a zeta-dependent grid on the negative-threshold scale

This scheme uses the same zeta sequence (Step 1) and the same saturation
values \(\tau_{\mathrm{sat}}(\zeta_k)\) (Step 2). It differs from the fraction
grid above in four ways:

1. It spaces the negative-side threshold \(\zeta+\tau\) logarithmically,
   starting at \(\zeta\), instead of spacing tau as a fraction of
   \(\tau_{\mathrm{sat}}\).
2. Every zeta row has the same number of positions, including rows where tau
   has no effect.
3. \(\tau=\infty\) is an explicit endpoint, solved as a hard sign constraint.
4. Cross-validation folds are aligned by grid position, and each fold computes
   its own saturation values.

### Key idea with unit factors

With unit factors the negative-side threshold is \(\zeta^-=\zeta+\tau\). At
\(\zeta_k\) the fits differ only for
\(\zeta^-\in[\zeta_k,\ \zeta_k+\tau_{\mathrm{sat}}(\zeta_k)]\). Space
\(\zeta^-\) geometrically over that interval with \(M\geq2\) steps:

\[
\rho_k=\left(1+\frac{\tau_{\mathrm{sat}}(\zeta_k)}{\zeta_k}\right)^{1/M},
\qquad
\tau_{km}=\zeta_k(\rho_k^{m}-1),\quad m=0,\ldots,M-1,
\qquad
\tau_{kM}=\infty .
\]

Position \(m=0\) is the symmetric lasso and \(m=M\) is the sign-constrained
fit. The finite value at \(m=M\) would be \(\tau_{\mathrm{sat}}(\zeta_k)\)
itself, which gives the same full-data fit as \(\infty\), so \(\infty\)
replaces it.

There are three reasons to use the logarithmic scale for \(\zeta^-\):

- \(\zeta^-\) is a threshold, like \(\zeta\), and thresholds are scale
  parameters. This is the same reason the zeta sequence is log-uniform.
- Suppose a negative coefficient entered the path at \(\zeta_e\). It is pushed
  back to zero roughly when \(\zeta+\tau\approx\zeta_e\). This is exact only
  under the unit-slope assumption used by strong rules, so it is a heuristic.
  Entry points are spread roughly log-uniformly, so log spacing of \(\zeta^-\)
  puts about the same number of sign-pattern changes between neighbouring
  positions. Spurious negatives entered recently, are small, and leave within
  about one zeta step. Genuine sign conflicts leave near
  \(\tau_{\mathrm{sat}}\). The useful tau lies between these two scales, and
  log spacing resolves both of them.
- The penalty \(\zeta\theta^++\zeta^-\theta^-\) corresponds to an asymmetric
  Laplace prior with \(P(\theta_j>0)=\zeta^-/(\zeta+\zeta^-)\). Thus
  \(\log(\zeta^-/\zeta)\) is the logit of the prior probability that the sign
  of \(w_j\) is right, and equal steps in a logit are the natural resolution
  for a probability that approaches one.

In practice this differs from the fraction grid as follows:

- When \(\tau_{\mathrm{sat}}(\zeta_k)\ll\zeta_k\), we have
  \(\log(1+\tau/\zeta_k)\approx\tau/\zeta_k\), so the positions are nearly
  evenly spaced on \([0,\tau_{\mathrm{sat}}]\). The Gaussian fit changes
  linearly in tau there. The fraction-grid points near
  \(\epsilon_u\tau_{\mathrm{sat}}\) are therefore practically symmetric-lasso
  fits.
- When \(\tau_{\mathrm{sat}}(\zeta_k)\gg\zeta_k\), the positions are geometric
  in tau from about \(\zeta_k(\rho_k-1)\) up to \(\tau_{\mathrm{sat}}\). The
  lower end is tied to \(\zeta_k\), the scale on which newly entered negative
  coefficients are removed, rather than to a fixed fraction of
  \(\tau_{\mathrm{sat}}\).

Tau affects prediction much less than zeta does, and a two-dimensional grid
makes the minimum cross-validation loss more optimistic. A small \(M\) is
therefore usually sufficient, for example \(M=6\): the two endpoints plus five
interior values.

### Fixed row length and exact endpoints

- When \(\tau_{\mathrm{sat}}(\zeta_k)=0\), we have \(\rho_k=1\), every finite
  position is \(\tau=0\), and the sign-constrained fit equals the symmetric
  lasso. All \(M+1\) positions are then the same fit. The solver can fit the
  row once and copy the result. Keeping the row, instead of dropping it, makes
  the grid rectangular in the indices \((k,m)\). The existing
  `(nzeta, ntau)` storage then carries over with a zeta-dependent tau matrix.
- Solve \(\tau=\infty\) as the hard constraint \(\theta_j\geq0\) for
  \(j\in S\), not as a large finite tau. Represent it by a flag rather than by
  `Inf` inside the threshold product. \(\infty\cdot\operatorname{pf3}_j\) is
  undefined when \(\operatorname{pf3}_j=0\), and IEEE arithmetic returns `NaN`.
- Because both endpoints appear in every fold, the symmetric fit
  (\(\tau=0\)) and the sign-constrained fit (\(\tau=\infty\)) are always among
  the candidates. This holds even in folds whose saturation point differs from
  the full-data value.

### Cross-validation by grid position

Use the full-data zeta sequence in every fold, as glmnet does with lambda. In
each training fold:

1. Fit the sign-constrained path at those \(\zeta_k\).
2. Compute that fold's own \(\tau_{\mathrm{sat}}(\zeta_k)\) and \(\rho_k\).
3. Build that fold's own row \(\tau_{km}\).

Compare validation losses by \((k,m)\), not by absolute \((\zeta,\tau)\).
Cross-validation then estimates the risk of the rule "fit at \(\zeta_k\) and
at position \(m\) between the symmetric and sign-constrained fits". The final
model applies the same rule to the full data, using the full-data saturation
values.

Absolute full-data tau values are not used because \(\tau_{\mathrm{sat}}\) is a
maximum over columns, and it varies between folds more than \(\zeta_{\max}\)
does. An absolute full-data tau can fall beyond a fold's saturation point,
which only repeats that fold's sign-constrained fit. It can also fall short of
it, so the fold never reaches its own sign-constrained fit. Use \(m\) as the
second axis when plotting.

### Path order

For each \(\zeta_k\) in decreasing order:

1. Fit \(\tau=\infty\), warm-started from the \(\tau=\infty\) fit at
   \(\zeta_{k-1}\).
2. Compute \(\tau_{\mathrm{sat}}(\zeta_k)\) from its gradient and build the row.
3. Sweep \(m=M-1,\ldots,0\), warm-starting each fit from the previous one in
   the row.

The first step of the sweep starts from the \(\tau=\infty\) fit, which is
exactly the solution at \(\tau_{\mathrm{sat}}(\zeta_k)\). The grid is built
during the fit, so no separate pilot path is needed.

### Penalty factors

Column \(j\) has threshold ratio

\[
\frac{\zeta\operatorname{pf1}_j+\tau\operatorname{pf3}_j}
{\zeta\operatorname{pf1}_j}=1+\kappa_j\frac{\tau}{\zeta},
\qquad
\kappa_j=\frac{\operatorname{pf3}_j}{\operatorname{pf1}_j}.
\]

A single scalar tau can make this ratio geometric for every column only when
\(\kappa_j\) is common to all columns. The spacing is therefore set for a
reference ratio \(\kappa_{\mathrm{ref}}\):

\[
\rho_k=\left(1+\frac{\kappa_{\mathrm{ref}}\,\tau_{\mathrm{sat}}(\zeta_k)}
{\zeta_k}\right)^{1/M},
\qquad
\tau_{km}=\frac{\zeta_k}{\kappa_{\mathrm{ref}}}(\rho_k^{m}-1),
\quad m=0,\ldots,M-1,
\qquad
\tau_{kM}=\infty,
\]

with \(\tau_{\mathrm{sat}}\) from Step 2. The finite sequence still ends at
\(\tau_{\mathrm{sat}}\), because
\(\rho_k^M-1=\kappa_{\mathrm{ref}}\tau_{\mathrm{sat}}/\zeta_k\).

For a column with ratio \(\kappa_{\mathrm{ref}}\), the negative threshold runs
geometrically from its positive threshold up to the saturation level. For any
other column, \(\kappa_j/\kappa_{\mathrm{ref}}\) only moves the point where the
spacing turns from nearly even in tau (\(\kappa_j\tau\lesssim\zeta_k\)) to
geometric (\(\kappa_j\tau\gtrsim\zeta_k\)). The geometric step is the same for
every column.

Choose \(\kappa_{\mathrm{ref}}\) from the factors alone, so that it is the same
in every fold:

\[
\kappa_{\mathrm{ref}}=\operatorname{median}
\{\operatorname{pf3}_j/\operatorname{pf1}_j : j\in S\cap P\}.
\]

- Unit factors give \(\kappa_{\mathrm{ref}}=1\) and the unit-factor formulas.
- If \(\operatorname{pf3}=c\,\operatorname{pf1}\) for all columns, then
  \(\kappa_{\mathrm{ref}}=c\) and the spacing is exact for every column.
- If \(S\cap P\) is empty, no sign-penalized column has a zeta penalty, so
  there is no positive threshold to measure against. Tau is then a pure scale
  parameter, and the fraction grid of the previous section is the appropriate
  spacing.

\(\operatorname{pf3}\) can carry per-column trust in the sign of \(w_j\), for
example in transfer learning, where it reflects how reliable each source sign
is. A larger \(\operatorname{pf3}_j\) raises column \(j\)'s prior log-odds that
its sign is correct at every position \(m>0\).

R-like code for one row set, given `zeta` and `tau_sat`:

```r
make_negative_threshold_pairs <- function(zeta, tau_sat, pf1, pf3, M = 6L) {
  stopifnot(length(zeta) == length(tau_sat), M >= 2L)
  ratio_set <- pf3 > 0 & pf1 > 0
  if (!any(ratio_set)) {
    stop("no column has both pf1 > 0 and pf3 > 0; use the fraction grid")
  }
  kappa_ref <- median(pf3[ratio_set] / pf1[ratio_set])

  m <- (M - 1L):0L                       # decreasing tau within a row
  rows <- vector("list", length(zeta))
  for (k in seq_along(zeta)) {
    rho <- (1 + kappa_ref * max(tau_sat[k], 0) / zeta[k])^(1 / M)
    rows[[k]] <- data.frame(
      zeta_index = k,
      position = c(M, m),
      zeta = zeta[k],
      tau = c(Inf, zeta[k] / kappa_ref * (rho^m - 1)),
      sign_constrained = c(TRUE, rep(FALSE, M))
    )
  }

  grid <- do.call(rbind, rows)
  rownames(grid) <- NULL
  grid$grid_index <- seq_len(nrow(grid))
  grid
}
```

The rows with `sign_constrained = TRUE` must be fitted with the hard
constraint, not by passing `Inf` to the threshold product. Cross-validation
with fold-specific rows:

```r
zeta <- zeta_sequence(F_full, y_full, pf1, pf2, lambda2)    # full data
for (f in seq_along(folds)) {
  tau_sat_f <- saturation_path(F_train[[f]], y_train[[f]], zeta,
                               pf1, pf2, pf3, lambda2)    # Step 2 on fold
  pairs_f <- make_negative_threshold_pairs(zeta, tau_sat_f, pf1, pf3, M)
  # fit pairs_f; store validation loss by (zeta_index, position)
}
# choose (k*, m*); refit on the full data with its own tau_sat
```
