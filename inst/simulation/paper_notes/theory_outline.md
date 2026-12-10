# Theory outline for suni2D (sketch)

4 December 2026

This is a plan for the theory section, not a set of proofs. Every result is a sketch: the assumptions are stated loosely, rates hold up to constants, and "with high probability" (w.h.p.) is left unquantified. The citations were written from memory and need checking. The basic-inequality argument behind Theorem 1 has been sketched but not checked line by line; the cone step when $r_j>1$ needs the most care.

The results build on each other. Part I says what the estimator is. Part II gives one estimation bound that holds for any prior. Part III computes that bound's inputs for each source of prior. Part IV covers signs, Part V tuning and robustness, and Part VI the comparison with uniLasso and adalasso_uni. Two extensions are in the appendix.

## How the results connect

```
L1 → L2 → P1                          what the estimator is
L3 + L4 → T1                          one bound for any prior
T1 + L5 → T2    univariate prior
T1 + L6 → T3    priors from established methods
T1 + L7 → T4    user-supplied priors
T1 + L2 + L8 → T5 → T6, T7   signs
T1 + L9 + L10 → T8 → P2, P3  tuning and robustness
T2 + T7 + T8 + P2 → T9       separation from uniLasso and adalasso_uni
T1 → T10 (fixed p), T11 (binomial)     appendix
```

| Planned direction | Results |
|---|---|
| 1. Univariate prior: convergence rate, possibly faster through the signal sizes | T2 |
| 2. Priors from lasso, ridge, elastic net, relaxed lasso: convergence rate | T3 |
| 3. Sign consistency for $(\zeta,\tau)$ in the grid; wrong-sign variables go to 0 | T5, T6, T7 |
| 4. User prior that is mostly right: rate and signs | T4 (rate), T5 and T6 (signs) |
| 5. Arbitrary user prior: still converges, signs no better than the baseline | T8, P2, P3 |
| Not in the original plan | P1, T9, T10, T11 |

## Setup and notation

- Model: $y = X\gamma^* + \varepsilon$, with sub-Gaussian noise of scale $\sigma$ and columns of $X$ normalized.
- Support: $S = \operatorname{supp}(\gamma^*)$, $s = |S|$, and $N = S^c$ the null predictors.
- Prior: $\beta$ from any source (univariate slopes, a first-stage estimator, or the user), with prior directions (signs) $d_j = \operatorname{sign}(\beta_j)$, and $d_S$ the subvector on $S$. The letter $s$ is kept for the sparsity level $|S|$.
- Signals split by whether the prior sign is right:
  - $S_+ = \{j\in S : d_j = \operatorname{sign}\gamma^*_j\}$ (right);
  - $S_- = \{j\in S : d_j = -\operatorname{sign}\gamma^*_j\}$ (wrong).
- Relative weight of a signal, with $\beta$ on the standardized scale:
  $$r_j = \frac{\max_{k\in N}|\beta_k|}{|\beta_j|},$$
  which compares signal $j$ with the most favoured null.
- Wrong-sign total: $W(\gamma) = \sum_j (d_j\gamma_j)_-/|\beta_j|$, where $(t)_- = \max(-t,0)$.
- Error vector: $\Delta = \hat\gamma - \gamma^*$.

All results are for `standardize = FALSE`. `standardize = TRUE` is the special case where every $|\beta_j|$ is equal, so $r_j \equiv 1$.

## Part I: What the estimator is (no probability)

### Lemma 1 (change of variables)

With $\gamma_j = \beta_j\theta_j$, the zeta-tau problem becomes (penalty factors left out)
$$\min_\gamma\ \frac{1}{2n}\lVert y - X\gamma\rVert_2^2 + \zeta\sum_j \frac{|\gamma_j|}{|\beta_j|} + \tau\, W(\gamma).$$

So the size $|\beta_j|$ sets an adaptive-lasso weight, and the sign $d_j$ decides which side of zero gets the extra penalty $\tau$.

Special cases:
- $\tau = 0$ is the adaptive lasso with weights $1/|\beta_j|$ (Zou 2006).
- $\tau = \infty$ is the sign-constrained lasso.
- The leave-one-out univariate $\beta$ with $\tau = \infty$ is uniLasso (Chatterjee, Hastie & Tibshirani 2025).
- `standardize = TRUE` makes all weights equal, so only the signs of $\beta$ matter.

Scale invariance: $(\beta,\zeta,\tau)$ and $(c\beta, c\zeta, c\tau)$ give the same fit, so only the relative sizes of the prior matter.

Proof: substitute $\theta_j = \gamma_j/\beta_j$; then $(\theta_j)_- = (d_j\gamma_j)_-/|\beta_j|$.

### Lemma 2 (optimality conditions, saturation, uniqueness)

Uses L1.

- Optimality conditions: for $\hat\gamma_j = 0$,
  $$d_j\, X_j^\top(y - X\hat\gamma)/n \in \bigl[-(\zeta+\tau)/|\beta_j|,\ \zeta/|\beta_j|\bigr].$$
  The interval is lopsided because $\tau$ penalizes only one side of zero.
- At each $\zeta$ there is a finite saturation value $\tau_{sat}(\zeta)$. It has an exact formula from the sign-constrained fit, and the package already returns it as `tau.sat`. For every $\tau \ge \tau_{sat}(\zeta)$ the fit is the sign-constrained fit.
- The solution is unique when the predictors are in general position, as for the lasso (Tibshirani 2013).

### Proposition 1 (the $\tau$ path as a trade-off)

Uses L1 and L2.

- For fixed $\zeta$, the wrong-sign total $W(\hat\gamma(\tau))$ never increases as $\tau$ grows, and the $\zeta$-penalized loss never decreases. $W = 0$ once $\tau \ge \tau_{sat}(\zeta)$.
- Each fit has the smallest wrong-sign total among all $\gamma$ whose $\zeta$-penalized loss is no larger than its own.
- So moving along $\tau$ traces the trade-off between fitting the data and agreeing with the prior's signs. This is the formal version of the Sign-Rashomon idea (see `linear_sign_rashomon.md`).

Proof: an exchange argument between two values of $\tau$, and the definition of a minimizer.

## Part II: One bound that holds for any prior

### Lemma 3 (noise bounds)

By sub-Gaussian concentration, w.h.p.:
- $\lVert X^\top\varepsilon/n\rVert_\infty \le \lambda_0 \asymp \sigma\sqrt{\log p/n}$;
- $\lVert X_S^\top\varepsilon/n\rVert_2 \lesssim \sigma\sqrt{s/n}$, because $S$ is fixed.

### Lemma 4 (restricted eigenvalue)

- Assume $X$ has restricted-eigenvalue constant $\kappa$ on the cone $\lVert\Delta_N\rVert_1 \le c\sqrt{s}\,\lVert\Delta_S\rVert_2$, where $c$ grows with $1 + \max_{j\in S} r_j$.
- Then the error vector of Theorem 1 lies in that cone.
- For random designs the condition holds w.h.p. (Raskutti, Wainwright & Yu 2010; Rudelson & Zhou 2013).

### Theorem 1 (master bound, with $\beta$ treated as fixed)

Uses L3 and L4.

If $\zeta \ge 2\lambda_0 \max_{k\in N}|\beta_k|$, then for every $\tau\in[0,\infty]$:
$$\lVert\hat\gamma - \gamma^*\rVert_2 \lesssim \kappa^{-1}\Bigl[\sigma\sqrt{s/n} + \zeta\,\lVert 1/\beta_{S_+}\rVert_2 + (\zeta+\tau)\,\lVert 1/\beta_{S_-}\rVert_2\Bigr].$$

- The prediction error $\lVert X\Delta\rVert_2^2/n$ is of the same order.
- A second bound compares $\hat\gamma$ with $\gamma^*$ after setting $\gamma^*_{S_-}$ to zero. Its price is the approximation error $\lVert X_{S_-}\gamma^*_{S_-}\rVert_2/\sqrt{n}$. Use whichever bound is smaller.
- If $S_-$ is empty, also
  $$\tau\, W(\hat\gamma) \lesssim \kappa^{-1}\bigl(\sigma\sqrt{s/n} + \zeta\lVert 1/\beta_S\rVert_2\bigr)^2,$$
  so the wrong-sign total shrinks like $1/\tau$.
- Why the first term is $\sqrt{s/n}$ and not $\sqrt{s\log p/n}$: the noise on the signals is bounded by $\lVert X_S^\top\varepsilon/n\rVert_2$, and $S$ is fixed. The $\log p$ factor enters only through the $\zeta$ needed to keep the nulls out.
- No sample splitting is needed: the noise bound does not involve $\beta$. A prior estimated from the same data only needs w.h.p. control of $S_-$ and $r_j$.

**Corollary 1.1 (rate).** Taking $\zeta = 2\lambda_0\max_{k\in N}|\beta_k|$ gives
$$\lVert\hat\gamma - \gamma^*\rVert_2^2 \lesssim \frac{\sigma^2}{\kappa^2}\Bigl[\frac{s}{n} + \frac{\log p}{n}\Bigl(\sum_{j\in S_+} r_j^2 + \bigl(1+\tau/\zeta\bigr)^2\sum_{j\in S_-} r_j^2\Bigr)\Bigr].$$
- $r_j \approx 1$ (uninformative prior): the lasso rate, $s\log p/n$.
- $r_j \lesssim 1/\sqrt{\log p}$ (informative prior): the oracle rate, $s/n$.

**Corollary 1.2 (what $\tau$ costs).**
- $S_-$ empty: the bound is the same for every $\tau$, including $\infty$.
- $S_-$ not empty:
  - $\tau \le c\zeta$ costs a factor of $(1+c)^2$;
  - $\tau \to \infty$ costs about $\lVert\gamma^*_{S_-}\rVert_2^2$, plus spillover into predictors correlated with those signals.

## Part III: What each kind of prior feeds into Theorem 1

### Lemma 5 (univariate prior)

Random design with sub-Gaussian rows and $\Sigma_{jj} = 1$.

- W.h.p. $\max_j|\beta_j - \beta^*_j| \lesssim \sqrt{\log p/n}$, where $\beta^* = \Sigma\gamma^*$ (Fan & Lv 2008).
- So a strong signal is in $S_+$ exactly when its marginal sign matches its partial sign, $\operatorname{sign}((\Sigma\gamma^*)_j) = \operatorname{sign}(\gamma^*_j)$. Call this **marginal faithfulness**.
- For the nulls, $\max_{k\in N}|\beta_k| \lesssim \max_{k\in N}|\Sigma_{kS}\gamma^*_S| + \sqrt{\log p/n}$.
- If nulls are nearly uncorrelated with signals (partial orthogonality; Huang, Ma & Zhang 2008), this is $\lesssim \sqrt{\log p/n}$.

### Lemma 6 (priors from established estimators)

General statement: if $\lVert\beta - c\gamma^*\rVert_\infty \le \delta$ for some $c > 0$ and $\min_{j\in S}|\gamma^*_j| > 2\delta/c$, then
- $S_-$ is empty;
- $\max_{k\in N}|\beta_k| \le \delta$;
- $r_j \le 2\delta/(c|\gamma^*_j|)$.

$c \ne 1$ is allowed because of the scale invariance in L1; ridge shrinkage is one example.

Cases:
- **Lasso:** $\delta \asymp \lambda$ under incoherence (Wainwright 2009; Lounici 2008).
- **Relaxed lasso:** least squares on the selected support (Meinshausen 2007; Belloni & Chernozhukov 2013).
- **Elastic net:** under the elastic irrepresentable condition (Jia & Yu 2010).
- **Ridge with a small penalty:** close to HOLP. W.h.p. $\min_{j\in S}|\beta_j| \gg \max_{k\in N}|\beta_k|$ (Wang & Leng 2016), so $r_j \to 0$. Sign agreement on $S$ still needs checking.

The theory has to follow one package detail:
- With `prior.control$zero = "univariate"` (the default), nulls the first stage sets to zero fall back to their univariate slopes. The null side of $r_j$ is then the same as in L5.
- With `zero = "exclude"`, if the first stage keeps every signal ($S \subseteq \operatorname{supp}(\beta)$), Theorem 1 applies to the reduced problem. That is the classical two-stage adaptive lasso (Zhou, van de Geer & Bühlmann 2009).

### Lemma 7 (user-supplied priors)

After the anchor rescaling, the accounting is direct:
- $S_-$ is the set of signals given the wrong sign.
- Null side: $\max_{k\in N}|\beta_k| = \kappa_{anchor}\max_{k\in N}|p_k|/\operatorname{med}|p|$ for nulls that were given a prior, and the univariate slopes of L5 for the rest.
- With `sign.penalty = "prior"`, $\tau$ acts only on $T = \{j : \text{a prior was supplied}\}$, so $S_- \subseteq T$.

Optional random-error model: each signal's sign is wrong with probability $\pi$, and each null gets a prior of size $m$ with probability $q$. Then $|S_-| \sim \operatorname{Bin}(s,\pi)$.

### Theorem 2 (univariate prior)

Uses T1 and L5.

- Assume marginal faithfulness, partial orthogonality and $\min_{j\in S}|(\Sigma\gamma^*)_j| \gtrsim \log p/\sqrt{n}$. Then the rate is the oracle $\sigma^2 s/n$, for every $\tau\in[0,\infty]$.
- Without partial orthogonality but with $r_j$ bounded: the lasso rate.
- Without faithfulness, $S_-$ is the set of signals with conflicting signs:
  - the rate holds for $\tau \lesssim \zeta$;
  - $\tau = \infty$ pays $\lVert\gamma^*_{S_-}\rVert_2^2$ (this feeds T9).
- Weak point of the univariate prior: a signal whose marginal correlation cancels out has a very large $r_j$ and is effectively dropped. Better first-stage priors (T3) fix this.
- At $\tau = 0$ this recovers Huang, Ma & Zhang (2008). What is new is that it holds for every $\tau$.

### Theorem 3 (priors from established methods)

Uses T1, L6 and L1.

- $S_-$ is empty, so the rate holds for every $\tau$.
- With exclusion and screening: the oracle rate.
- With the univariate fallback, the null side is the same as in T2. Any gain over the univariate prior then comes only from signals whose marginal sign or size is bad. This prediction can be checked against the data-derived prior runs (Section 6 of `linear_sign_rashomon.md`).

### Theorem 4 (user prior that is mostly right; estimation)

Uses T1 and L7. The rate holds if both of these do:

1. Wrong signs fall only on weak signals, $\lVert\gamma^*_{S_-}\rVert_2^2 \lesssim \sigma^2 s\log p/n$, for any $\tau$ up to $\infty$. Alternatively $\tau \lesssim \zeta$, with any $S_-$.
2. No null gets an oversized prior, so $r_j = O(1)$.

$\tau$ cannot fix condition 2: such a null enters on the side its prior favours, where only $\zeta$ penalizes it. This explains the noise:max failure in the robustness study.

Corollary: the random-error model gives an expected bound and a phase diagram in $(\pi, q m)$.

## Part IV: Signs

### Lemma 8 (gradient bound)

From T1 and its cone:
- $\lVert X^\top(y - X\hat\gamma)/n\rVert_\infty \le \lambda_0 + \lVert\Delta\rVert_1 =: G$;
- $\lVert\Delta\rVert_1 \lesssim \sqrt{s}\,\lVert\Delta\rVert_2\,(1 + \max_j r_j)$.

### Theorem 5 (agreeing with the prior costs nothing)

Uses L2, L8 and T1.

- Let $\tau_j = |\beta_j|\,G - \zeta$. For $\tau \ge \tau_j$, coefficient $j$ cannot take the sign opposite its prior.
- Hence $\tau_{sat}(\zeta) \le \tau_0 := \max_j \tau_j$ w.h.p. The saturated region ($\tau \ge \tau_{sat}$, which gives the sign-constrained fit) therefore starts at a finite $\tau$ of known order and lies inside the grid.
- In that region, with $S_-$ empty:
  - there are no sign errors on $S$;
  - selected nulls carry their prior sign;
  - the rate of Theorem 1 still holds.
- Agreeing with the prior holds there by construction. The content of the theorem is that it costs nothing. Sign consistency with respect to the truth comes from the prior's own sign accuracy (L5–L7), and the second stage keeps it while improving estimation. No irrepresentable condition or beta-min is needed.
- Below $\tau_{sat}$:
  - the wrong-sign total is bounded by the $1/\tau$ bound of Theorem 1;
  - prior-opposite signs disappear coordinate by coordinate as $\tau$ passes each $\tau_j$.

### Theorem 6 (a signal with a wrong prior is zeroed, not flipped)

Uses T5 and L2. For $j\in S_-$:

1. If $\tau \ge \tau_j$ and $|\gamma^*_j|$ exceeds its cross-term $|\Sigma_{j,-j}\Delta_{-j}| + \lambda_0$ (signal $j$ dominates its correlated neighbours), then $\hat\gamma_j = 0$ rather than flipped.
2. If $\tau \lesssim |\beta_j||\gamma^*_j| - \zeta$ (minus noise), then $\hat\gamma_j$ has the correct sign: a strong signal overrides a wrong prior.

This formalizes "wrong-sign variables go to 0" and the robustness-study finding that mislabeled signals are zeroed and rarely flipped.

### Theorem 7 (exact sign recovery under a one-sided irrepresentable condition)

Method: primal-dual witness (Wainwright 2009; Zhao & Yu 2006) with the lopsided interval of L2.

Assumptions:
- $S_-$ is empty;
- beta-min;
- for each null $j$, with $v_j = \Sigma_{jS}\Sigma_{SS}^{-1}g_S$ and $g_S = \zeta\, d_S/|\beta_S|$:
  $$-(1-\alpha)\frac{\zeta+\tau}{|\beta_j|} < d_j v_j < (1-\alpha)\frac{\zeta}{|\beta_j|}.$$

Conclusion: $\operatorname{sign}(\hat\gamma) = \operatorname{sign}(\gamma^*)$ w.h.p.

- At $\tau = 0$ the condition is the weighted irrepresentable condition of the adaptive lasso.
- As $\tau$ grows the lower bound drops out, so only violations in the prior's direction matter.
- The condition is strictly weaker than the adaptive lasso's. This is the main sign result that does not follow trivially from the constraint.

**Proof note for T7.** The margin above needs to dominate sampling noise. Even with an orthogonal design, unit weights and $\tau=0$, the displayed condition holds with $v_j=0$, yet a null enters whenever $|X_j^\top\varepsilon/n|>\zeta$. For the sample argument, use the empirical Gram matrix in $v_j$ and let $P_S$ project onto the columns of $X_S$. When the restricted fit retains the correct active signs, its residual score on null $j$ is exactly $v_j+X_j^\top(I-P_S)\varepsilon/n$. Require these scores to stay strictly inside the oriented L2 intervals (multiply each score by $d_j$), simultaneously over the nulls. On $S$, beta-min must cover both the shrinkage bias and the active-set noise. This identifies the tuning requirement for turning the population example in T9(b) into a high-probability recovery result.

## Part V: Tuning and robustness

### Lemma 9 (the grid covers the theoretical penalties)

- $\zeta$ range (`standardize = FALSE`, univariate prior):
  - $\zeta_{max} \asymp \max_j \operatorname{cor}_j^2$;
  - $\zeta^* \asymp \sigma\sqrt{\log p/n}\,\max_{k\in N}|\operatorname{cor}_k|$, which is $\asymp \log p/n$ under partial orthogonality;
  - so $\zeta^*/\zeta_{max} \asymp (\log p/n)/\max_j\operatorname{cor}_j^2$. This justifies the default `lambda.factor = 1e-4` $= 0.01^2$.
- $\tau$ range:
  - both the rectangular and the negative-threshold grids contain $0$ and $\infty$;
  - every distinct fit has $\tau\in[0,\tau_{sat}(\zeta)]$;
  - by T5, $\tau_{sat} \le \tau_0$.
- For other priors, the scaling of L1 and the anchor carry this over.

### Lemma 10 (cross-validation picks a near-best candidate)

For $M = n_\zeta n_\tau$ candidates and a sub-Gaussian loss, w.h.p.
$$R(\hat\gamma_{\hat c}) \le (1+\delta)\min_c R(\hat\gamma_c) + C(\delta)\,\sigma^2\,\frac{\log M}{n_{val}}.$$

- References: Lecué & Mitchell (2012) for hold-out; Chetverikov, Liao & Chernozhukov (2021) for K-fold CV of the lasso.
- Caveat: the priors are refit in each fold, while the grid comes from the full data (folds refit the same $\zeta$ and $\tau$ values).

### Theorem 8 (safety net under any prior)

Uses L9, L10 and T1.

For any prior, even a random one, cross-validated suni2D has risk at most
$$(1+\delta)\min\{\text{best } \tau = 0 \text{ fit},\ \text{best } \tau = \infty \text{ fit},\ \text{best grid fit}\} + C\log M/n_{val}.$$

- The $\tau = 0$ column is the adaptive lasso with the prior's **sizes** as weights:
  - it equals adalasso_uni only when the prior supplies signs on top of univariate sizes (for example `beta` $= d_j|\operatorname{cor}_j|$ with `prior.anchor = "none"`);
  - it is the plain lasso when `standardize = TRUE`;
  - with `standardize = FALSE` and `prior.anchor = "max"`, random sizes give random weights, which can do worse than adalasso_uni.
- With a bad prior there is no sign guarantee beyond what the $\tau = 0$ fit gives. With a good prior the result inherits T2–T4.

### Proposition 2 (cost of a wrong prior at large $\tau$)

Uses the second bound of T1 and L2.

- For $\tau \ge \tau_{sat}$: $\lVert\hat\gamma - \gamma^*\rVert_2^2 \gtrsim \sum_{j\in S_-}(\text{partial variance of } X_j)\,\gamma_j^{*2}$, minus the statistical error.
- With random signs ($\pi = 1/2$) this is $\gtrsim (s/2)\gamma_{min}^2$.
- Together with T8, this explains why CV at the minimum picks a small $\tau$ under a wrong prior (cv.min stays stable), and why the 1-SE rule is risky.

### Proposition 3 (the 1-SE rule as a tolerance; heuristic)

Uses P1 and L10.

- The largest-$\tau$ fit within one SE of the minimum CV risk is the fit that agrees most with the prior's signs within that tolerance.
- Correct prior: it lands in the region of T5.
- Wrong prior: it zeroes a mislabeled signal when $(\text{partial variance})\,\gamma_j^{*2} \lesssim \mathrm{SE} \asymp \sigma^2/\sqrt{n_{val}}$, roughly $|\gamma^*_j| \lesssim n^{-1/4}$. This can be tested against the robustness study.

## Part VI: Comparison with competitors

### Theorem 9 (cases where suni2D beats the competitors)

**(a) Against uniLasso.** Uses T2, P2 and T8.
- uniLasso ($\tau = \infty$ with univariate $\beta$) is inconsistent whenever some signal's marginal and partial signs differ. It converges to the sign-constrained projection, with error at least some $c > 0$.
- Cross-validated suni2D is consistent, because $\tau = 0$ and $\tau \lesssim \zeta$ are in the grid.

**(b) Against adalasso_uni.** Uses T7.
- Some designs violate the weighted irrepresentable condition only in the direction opposite the prior.
- There adalasso_uni recovers the signs with probability at most 1/2, because the condition is necessary (Wainwright 2009).
- suni2D with large $\tau$ and a correct prior recovers them w.h.p.

Both parts have explicit examples with $p = 3$. Part (b) matches the designs of `linear_sign_rashomon`.

## Appendix

### Theorem 10 (fixed-$p$ oracle property)

- Assume $\beta \to \beta^*$ with $\operatorname{sign}(\beta^*_S) = \operatorname{sign}(\gamma^*_S)$ and $\beta_N = O_p(n^{-1/2})$. An OLS prior, or a univariate prior under orthogonality, qualifies.
- Assume $\zeta\sqrt{n} \to 0$ and $n\zeta \to \infty$.
- Then for every $\tau\in[0,\infty]$:
  - selection is consistent;
  - $\sqrt{n}(\hat\gamma_S - \gamma^*_S) \to N(0, \sigma^2\Sigma_{SS}^{-1})$, as in Zou (2006).
- Otherwise the limit is the penalized population projection, which is what drives T9(a).
- A useful warm-up for intuition before the high-dimensional results.

### Theorem 11 (binomial)

- Theorem 1 holds under restricted strong convexity of the logistic loss (Negahban et al. 2012; van de Geer 2008), with a bound on the score $X^\top(y - \mu^*)/n$ in place of L3.
- L5 has an analogue for univariate logistic slopes. Caveat: the slopes blow up under separation; the package skips non-converged slopes when it computes the anchor.
- T5–T7 carry over through the optimality conditions.

## Suggested split between main text and appendix

- **Main text:** L1–L4, T1, T2, T3, T5, T6, T8, T9.
- **Appendix:** P1–P3, L5–L10 proofs, T4, T7, T10, T11.

## References to check

- Belloni, A. and Chernozhukov, V. (2013). Least squares after model selection in high-dimensional sparse models. *Bernoulli*.
- Chatterjee, S., Hastie, T. and Tibshirani, R. (2025). Univariate-guided sparse regression (uniLasso).
- Chetverikov, D., Liao, Z. and Chernozhukov, V. (2021). On cross-validated Lasso in high dimensions. *Annals of Statistics*.
- Fan, J. and Lv, J. (2008). Sure independence screening for ultrahigh dimensional feature space. *JRSS-B*.
- Huang, J., Ma, S. and Zhang, C.-H. (2008). Adaptive Lasso for sparse high-dimensional regression models. *Statistica Sinica*.
- Jia, J. and Yu, B. (2010). On model selection consistency of the elastic net when p ≫ n. *Statistica Sinica*.
- Lecué, G. and Mitchell, C. (2012). Oracle inequalities for cross-validation type procedures. *Electronic Journal of Statistics*.
- Lounici, K. (2008). Sup-norm convergence rate and sign concentration property of Lasso and Dantzig estimators. *Electronic Journal of Statistics*.
- Meinshausen, N. (2007). Relaxed Lasso. *Computational Statistics & Data Analysis*.
- Negahban, S., Ravikumar, P., Wainwright, M. and Yu, B. (2012). A unified framework for high-dimensional analysis of M-estimators with decomposable regularizers. *Statistical Science*.
- Raskutti, G., Wainwright, M. and Yu, B. (2010). Restricted eigenvalue properties for correlated Gaussian designs. *JMLR*.
- Rudelson, M. and Zhou, S. (2013). Reconstruction from anisotropic random measurements. *IEEE Transactions on Information Theory*.
- Tibshirani, R. J. (2013). The lasso problem and uniqueness. *Electronic Journal of Statistics*.
- van de Geer, S. (2008). High-dimensional generalized linear models and the lasso. *Annals of Statistics*.
- Wainwright, M. (2009). Sharp thresholds for high-dimensional and noisy sparsity recovery using ℓ1-constrained quadratic programming (Lasso). *IEEE Transactions on Information Theory*.
- Wang, X. and Leng, C. (2016). High dimensional ordinary least squares projection for screening variables. *JRSS-B*.
- Zhao, P. and Yu, B. (2006). On model selection consistency of Lasso. *JMLR*.
- Zhou, S., van de Geer, S. and Bühlmann, P. (2009). Adaptive Lasso for high dimensional regression and Gaussian graphical modeling. arXiv.
- Zou, H. (2006). The adaptive lasso and its oracle properties. *JASA*.

## Review notes and suggested priorities

For the main text I would use L1–L2 and P1 to introduce the estimator and its path, then develop **T1 with a univariate-prior corollary, T7 on exact recovery, and P2 on the prediction cost of a wrong sign**. These answer three questions raised by the simulations. When do the first-stage magnitudes improve estimation? When does a finite sign penalty change which predictors are selected? How much can a wrong sign cost when correlated predictors can compensate for it?

### T1–T4. Estimation with correct and incorrect priors

- **Correct signs on the active set.** This is the most promising version of T1. The extra sign penalty vanishes at the truth and is nonnegative at the fit. The same basic inequality can therefore cover the whole path through the hard constraint. Keep the individual ratios $r_j$ in the bound. They explain how separation between signal and null magnitudes can improve the rate toward $s/n$. An upper bound of the same order across $\tau$ still leaves room for finite-sample errors to differ.
- **Incorrect signs on the active set.** Moving a mislabeled signal toward zero can save $(\zeta+\tau)/|\beta_j|$ per unit of movement, while a null entering on its favored side costs only $\zeta/|\beta_k|$. The resulting cone can widen with $(1+\tau/\zeta)r_j$ for $j\in S_-$. L4 currently assumes a width controlled by the $r_j$ alone. First pursue $\tau/\zeta$ bounded, where this factor can be absorbed into the cone constant. For large $\tau$, compare with a sign-feasible approximation and account for its prediction error as in the P2 suggestion below.
- **Rates and probability.** Give separate rates for the prediction norm $\|X\Delta\|_2/\sqrt n$ and its square. Specify the confidence level for the active-set score in L3. For fixed $s$, the scale $\sigma\sqrt{s/n}$ gives an $O_p$ statement under the stated noise assumptions. Probability tending to one generally needs a growing multiplier or an explicit confidence term.
- **First-stage estimators.** One univariate corollary and one corollary in terms of the effective weights used in the fit would cover the main mechanisms. With univariate fallback, the largest null weight can come from either a first-stage false positive or a null assigned its marginal slope. With exclusion, retaining every signal can still leave many heavily weighted nulls. An oracle rate needs a quantitative condition on the retained nulls or the reduced model size. For ridge, separation in magnitude also needs a separate sign argument.

### T5–T7 and T9(b). What a finite sign penalty can improve

Move T7 into the main text. At saturation T5 guarantees agreement for retained coefficients. Exact signed-support recovery additionally requires keeping the signals and excluding the nulls. T7 identifies the direction in which a null's residual score can violate the symmetric adaptive-lasso condition and still allow recovery. For L2 and P1, keep the exact saturation threshold and monotonicity of total weighted disagreement at fixed $\zeta$. Individual coefficients in a correlated design need their own argument, as does the claim in T6 that a mislabeled signal will be set to zero.

**A three-predictor example for T9(b).** Take centered, unit-variance predictors with $\operatorname{Cor}(X_1,X_2)=0$, $\operatorname{Cor}(X_1,X_3)=1/2$, and $\operatorname{Cor}(X_2,X_3)=-1/2$. Let $\gamma^*=(9,1,0)$. The population univariate slopes are $(9,1,4)$, and both fits use those same slopes. At small positive $\zeta$, the restricted fit on the two active predictors keeps both coefficients positive. Its residual score on $X_3$ is $-4\zeta/9$. The symmetric interval at zero is $[-\zeta/4,\zeta/4]$, so that restricted fit fails the null-coordinate optimality condition. At $\tau=\zeta$, the interval is $[-\zeta/2,\zeta/4]$ and the score falls strictly inside it. This gives a population example of exact signed-support recovery at finite $\tau$ with a strict margin on both comparisons. A sampling statement would additionally need a tuning sequence and control of score and weight fluctuations.

**A small risk comparison worth adding.** Under an orthogonal design, hold $\zeta$ and the prior magnitudes fixed and supply the signs externally. Increasing $\tau$ leaves an estimate on its favored side unchanged and shrinks an estimate on its opposite side toward zero. For a correctly labeled signal this weakly decreases squared coefficient error for each realization, with a strict decrease whenever an opposite-side estimate moves. For a mislabeled signal the same shrinkage can erase a genuine effect. With same-data univariate signs and orthogonal predictors, each sign already agrees with its coordinate score, and the entire $\tau$ path is flat. This identifies a setting where external signs can improve on the symmetric fit even though univariate signs have no effect. Related work derives asymmetric soft thresholding and discusses adaptive weights and model-selection consistency. [Kawaguchi et al., *Sign-based Shrinkage Based on an Asymmetric LASSO Penalty*](https://pmc.ncbi.nlm.nih.gov/articles/PMC8880910/)

### P2 and T4. The cost of enforcing a wrong sign

Start with one wrong hard constraint and let every other coefficient adjust freely. In the centered population linear model, write $\Pi_{-j}X_j$ for the best linear prediction of $X_j$ from the other predictors. If the residual variance is positive, the best feasible coefficient on $j$ is zero and the excess mean squared prediction error is exactly

$$
(\gamma_j^*)^2\,\operatorname{Var}(X_j-\Pi_{-j}X_j).
$$

This is the best achievable prediction error above the true model under that constraint. A penalized fit may incur additional shrinkage error. Every feasible fit also incurs at least $(\gamma_j^*)^2$ in squared coefficient error on coordinate $j$. This distinction explains how losing an effect can visibly harm coefficient recovery while barely changing prediction. For several wrong signs, use the joint prediction distance to the feasible sign region. Correlated predictors can compensate for several restrictions at once, so summing the single-sign costs requires extra assumptions. This joint distance gives T4 a way to describe a “mostly right” prior that accounts for signal strength and correlation.

### T8–T11. Tuning, comparisons and extensions

- **L9, L10 and T8.** The grid contains a $\tau=0$ candidate with the same prior magnitudes. Turning off the sign penalty still leaves any poor magnitude weights in place. A fixed positive `lambda.factor` can eventually put the theoretical $\zeta$ below the grid. The implementation also constructs its grid from the full response, refits priors in the training folds, and reports a full-data fit. A near-best-risk guarantee for that procedure needs to account for each step. I would keep the main comparisons at explicitly specified tuning values and treat performance at the CV choice as empirical. [K-fold implementation](../../../R/cv.suni2D.r) · [Chetverikov et al., *On cross-validated Lasso in high dimensions*](https://arxiv.org/abs/1605.02214)
- **P3 and the 1-SE rule.** The implemented rule filters to cells within tolerance whose two effective thresholds are at least those at the CV minimum. It ranks eligible cells by their fraction of saturation, then favors smaller $\zeta$ and finally larger $\tau$ in a tie. P1 orders disagreement along a fixed-$\zeta$ path only. A claim about minimum disagreement across this two-dimensional set, or an $n^{-1/4}$ cutoff for dropping a signal, would need additional analysis. [1-SE selection in the package](../../../R/utilities.R)
- **L1 and T9(a).** Published uniLasso trains its second stage on observation-specific leave-one-out predictions. The full-sample univariate $\tau=\infty$ endpoint of suni2D shares the marginal-sign constraint and uses a different training design. A persistent marginal-sign conflict can still give a coefficient-error lower bound for both procedures. Positive residual predictor variance also gives a prediction-error lower bound through P2. Pair that with a consistent explicitly tuned finite-$\tau$ fit to keep the comparison independent of T8. [Chatterjee, Hastie and Tibshirani, *Univariate-Guided Sparse Regression*](https://hdsr.mitpress.mit.edu/pub/3i97j340/release/4)
- **T10 and T11.** The fixed-$p$ oracle calculation is plausible for ideal adaptive weights. The package floors nonzero standardized weights at $10^{-5}$ times the largest magnitude. Distinguish the theoretical unfloored estimator when an argument relies on null weights tending to zero relative to signals. For binomial outcomes, start with an estimation result under adequate logistic curvature. Exact sign recovery and uniform control of the fitted marginal logistic slopes, particularly near separation, are separate proof tasks. [Weight-floor implementation](../../../src/betaFIT.f90)

## Addendum: Kawaguchi et al. (2021) and the asymmetric lasso

Added 4 December 2026, after reading the full paper ([PDF in this folder](Sign-based%20Shrinkage%20Based%20on%20an%20Asymmetric%20LASSO%20Penalty.pdf)).

Notation: in the paper $\beta$ is the coefficient vector and $\tau$ a skewness parameter. Below they are written $b$ and $\tau_K$, with penalty level $\lambda_K$ and $c = 2\tau_K - 1$, so that $\beta$ (our prior) and $\tau$ (our sign penalty) keep their meaning.

### What the paper does

- **Citation:** Kawaguchi, E. S., Darst, B. F., Wang, K. and Conti, D. V. (2021). Sign-based shrinkage based on an asymmetric LASSO penalty. *Journal of Data Science* 19(3), 429–449. doi:10.6339/21-JDS1015.
- **Estimator (their eq. 4):** minimize the negative log-likelihood plus $\lambda_K\sum_j(|b_j| + c\,b_j)$.
  - The positive side gets weight $2\tau_K\lambda_K$ and the negative side $2(1-\tau_K)\lambda_K$. The two always sum to $2\lambda_K$.
  - One skewness parameter $\tau_K\in(0,1)$ is shared by all coefficients: a single preferred direction for the whole model, no coefficient-specific signs, no adaptive weights.
  - $\tau_K = 1/2$ is the lasso.
- **Motivation:** MAP estimation under an asymmetric Laplace prior with $\Pr(b_j < 0) = \tau_K$.
- **Fitting and tuning:**
  - IRLS with cyclic coordinate descent;
  - a 2D grid search with CV over $\lambda_K$ and $\tau_K\in[0.05, 0.95]$;
  - a conservative $\lambda_{max} = \max_j\max\{|r_j|/(2\tau_K),\ |r_j|/(2(1-\tau_K))\}$.
- **Theory:**
  - the closed form under an orthogonal design, $\hat b_j = S(\hat b_j^{ols} - \lambda_K c,\ \lambda_K)$ (their eq. 5), with a case-by-case discussion of bias and sparsity;
  - Lemma 2.1, a slow-rate prediction bound (examined below);
  - no fast rates, no restricted-eigenvalue analysis, no sign or selection consistency, and no analysis of wrong signs.
- **Simulations and data:**
  - When all effects point the same way, it selects small effects better than the lasso.
  - With mixed signs it is about the same as the lasso.
  - Recoding columns so the expected effects point the same way (their Section 3.3) clearly helps.
  - The TCGA BRCA1 example shows a small gain in predicted $R^2$.
- **Open questions in their Discussion:**
  - Zhao–Yu-type selection consistency "under certain assumptions on $\tau$" (conjectured);
  - an adaptive asymmetric lasso, whose oracle property "will require additional conditions".

### Relation to sulnet and suni2D

- **asymLASSO is a special case of sulnet.**
  - Up to the $1/n$ in the loss, their $(\lambda_K, \tau_K)$ are the lambda-alpha coordinates of sulnet with $\alpha = 1 - \tau_K$, lambda $= 2\lambda_K$, every $|\beta_j| = 1$ and one common sign.
  - Recoding the columns by known directions (their Section 3.3) is $F_j = d_jX_j$.
  - So asymLASSO on recoded columns is suni2D with a sign-only prior, in lambda-alpha coordinates.
- **suni2D goes further in three ways:**
  1. Coefficient-specific signs come from univariate, first-stage or theory priors, without manual recoding. The authors say such recoding "may be difficult for practitioners".
  2. Adaptive magnitudes $1/|\beta_j|$, which they propose as future work.
  3. The zeta–tau path and grid. With unit weights and recoded columns, every finite pair $\zeta > 0$, $\tau \ge 0$ has an asymLASSO counterpart, $\lambda_K = \zeta + \tau/2$ and $\tau_K = \zeta/(2\zeta+\tau)$ (see the clarifications below). So the model family is not new, and saturated pairs give the sign-constrained fit in either parametrization. The difference is the path:
     - zeta–tau holds the favored-side threshold at $\zeta$ while $\tau$ raises only the cost of a reversal;
     - it includes $\tau = \infty$, and it places its grid using $\tau_{sat}(\zeta)$;
     - their published grid, $\tau_K \in [0.05, 0.95]$ at each $\lambda_K$, reaches a saturated fit only when $\tau_{sat}(\zeta) \le 18\zeta$ (the value $\tau_K = 0.05$ corresponds to $\tau = 18\zeta$) and the matching $\lambda_K$ is on its grid;
     - moving $\tau_K$ toward 0 at fixed $\lambda_K$ lowers the favored-side penalty toward zero, which is the case the sulnet documentation warns against ($\alpha = 1$).
- **Not new in our paper:**
  - the asymmetric $\ell_1$ penalty;
  - sign-based shrinkage as an idea;
  - asymmetric soft thresholding under an orthogonal design;
  - the asymmetric-Laplace motivation;
  - 2D cross-validation;
  - IRLS with coordinate descent.

  The related-work section, and every "to our knowledge" sentence, needs to reflect this.
- **New, and partly answering their open questions:**
  - the oracle property and fast rates for an adaptive asymmetric lasso with coefficient-specific signs (T1, T10);
  - a generalized, one-sided version of the selection consistency they conjecture (T7);
  - the wrong-sign analysis (T4, T6, P2);
  - the separation from uniLasso and adalasso_uni (T9).

### Their Lemma 2.1 as printed does not hold

**As printed** (p. 434). With loss $\tfrac12\lVert y - Xb\rVert_2^2$ and $\varepsilon = y - Xb$: on the event $A = \{\lambda_K(1 + |c|) \ge \lVert\varepsilon^\top X\rVert_\infty\}$,
$$\lVert X(b - \hat b)\rVert_2^2 \le 4(1+|c|)\,\lambda_K\lVert b\rVert_1,$$
"under mild regularity conditions". The proof is in Section S1 of their online supplement.

**Counterexample.**
- Setup: one predictor with $x^\top x = 1$, true $b = 0$, $\tau_K = 0.25$ (so $c = -1/2$), $\lambda_K = 1$, and $z = x^\top\varepsilon = 1$.
- The event holds, since $1 \le 1.5$.
- Their eq. 5 gives $\hat b = S(z - \lambda_K c,\ \lambda_K) = S(1.5, 1) = 0.5$. The left side is $0.25$, but the bound is $0$.
- With a nonzero truth $b = b_0 > 0$ and the same $z$, $\hat b = b_0 + 0.5$, and the bound fails whenever $b_0 < \lambda_K/24$.
- The design is orthogonal with one predictor, so no condition on $X$ can rescue the statement.

**Numerical check.**
- Setup: 300 Gaussian designs ($n = 60$, $p = 40$, $s = 3$, $\tau_K\in\{0.05, 0.15, 0.25, 0.75, 0.85, 0.95\}$), with $\lambda_K$ at the boundary of the event, fitted by coordinate descent with their eq. 6.
- All 100 replicates with $b = 0$ violate the printed bound.
- The 200 replicates with $b \ne 0$ (coefficients of size 0.05–0.5) do not, but reach 0.88 of the bound.
- [check_kawaguchi_lemma21.py](check_kawaguchi_lemma21.py) in this folder reproduces these numbers, the counterexample and the corrected-event check below (Python with numpy).

**Where it goes wrong.** Section S1 of their supplement (display (1), third inequality) uses
$$c\,\mathbf 1^\top(b - \hat b) \le |c|\,\bigl(\lVert b\rVert_1 - \lVert\hat b\rVert_1\bigr),$$
citing the triangle inequality.
- This is false in general. The left side is bounded only by $|c|\,\lVert b - \hat b\rVert_1$, and the right side can be negative. In the counterexample the two sides are $1/4$ and $-1/4$ (see the clarifications below).
- With the valid bound, the basic inequality leaves the term $(\lVert X^\top\varepsilon\rVert_\infty + \lambda_K|c|)\,\lVert b - \hat b\rVert_1$. The penalty term $\lambda_K(\lVert b\rVert_1 - \lVert\hat b\rVert_1)$ controls it only on the corrected event below.
- On the printed event, the valid argument gives instead
  $$\tfrac12\lVert X\Delta\rVert_2^2 \le 2(1+|c|)\lambda_K\lVert b\rVert_1 + 2|c|\,\lambda_K\lVert\hat b\rVert_1 ,$$
  so the printed bound follows only when $c = 0$, which is the lasso.
- The supplement also writes the event as $\lambda_K(1 + 2|\tau_K - 1|)$, while the main text has $\lambda_K(1 + |2\tau_K - 1|)$.

**Corrected statement.** On the event
$$\{\lVert X^\top\varepsilon\rVert_\infty \le \lambda_K(1 - |c|)\} = \{\lVert X^\top\varepsilon\rVert_\infty \le 2\min(\tau_K, 1-\tau_K)\,\lambda_K\},$$
we have
$$\lVert X(b - \hat b)\rVert_2^2 \le 4\lambda_K\lVert b\rVert_1 .$$
- Proof: write $P(u) = \lambda_K\lVert u\rVert_1 + \lambda_K c\,\mathbf 1^\top u$. Then $\tfrac12\lVert X\Delta\rVert_2^2 \le (X^\top\varepsilon - \lambda_Kc\mathbf 1)^\top\Delta + \lambda_K(\lVert b\rVert_1 - \lVert\hat b\rVert_1)$, and $\lVert X^\top\varepsilon - \lambda_Kc\mathbf 1\rVert_\infty \le \lambda_K$ on the event.
- The exact sufficient condition is one-sided for each coordinate: $-2(1-\tau_K)\lambda_K \le x_j^\top\varepsilon \le 2\tau_K\lambda_K$.
- Check: the same 300 designs, with $\lambda_K$ at the boundary of the corrected event, give no violations. The largest ratio of left side to bound is 0.25.

**What the correction says.**
- In units of the noise level $\lambda_0 = \lVert X^\top\varepsilon\rVert_\infty$, the corrected bound is $4\lambda_0\lVert b\rVert_1/\{2\min(\tau_K, 1-\tau_K)\}$.
- So, at fixed $\lambda_K$, it gets worse as $\tau_K$ moves away from $1/2$, because moving $\tau_K$ at fixed $\lambda_K$ lowers the favored side's penalty in order to raise the other side's.
- In zeta–tau coordinates the favored-side threshold stays at $\zeta/|\beta_j|$ for every $\tau$. That is why Theorem 1 needs only $\zeta \ge 2\lambda_0\max_{k\in N}|\beta_k|$ and holds for every $\tau\in[0,\infty]$.
- The corrected Lemma 2.1 is the slow-rate special case of the same argument, with $|\beta_j|\equiv 1$ and one common sign.

If we cite the lemma, use the corrected event and note the difference politely, e.g. "the event should involve the smaller of the two side weights".

### Consequences for the outline

1. **Lemma 1:** add asymLASSO (Kawaguchi et al. 2021) to the special cases: lambda-alpha coordinates, $|\beta_j|\equiv 1$, columns recoded by $d_j$.
2. **Orthogonal-design proposition (from the review notes):** cite their eq. 5 for the closed form. Our contribution is the risk statement: at fixed $\zeta$, increasing $\tau$ never increases the error of any coordinate except mislabeled signals, and the path is flat under same-data signs.
   - This monotonicity is a property of the path. It holds along paths that keep the favored-side threshold fixed while raising the cost of a reversal. In zeta–tau coordinates these are the paths with $\zeta$ fixed; in theirs they are the curves $\lambda_K = \zeta + \tau/2$, $\tau_K = \zeta/(2\zeta+\tau)$.
   - Moving $\tau_K$ at fixed $\lambda_K$, as their grid does, lowers one side's threshold while raising the other's. Along such a path the error of a correctly labeled coefficient need not decrease.
   - Together with the corrected Lemma 2.1, this is an argument for presenting the zeta–tau path as the main parametrization: the same fits, organized so that the favored-side shrinkage stays fixed.
3. **New lemma: a Bayesian reading.** suni2D is the MAP estimator under independent asymmetric Laplace priors, with rate proportional to $\zeta/|\beta_j|$ on the side of $d_j$ and to $(\zeta+\tau)/|\beta_j|$ on the other. Then
   $$\Pr\bigl(\operatorname{sign}\gamma_j = d_j\bigr) = \frac{\zeta+\tau}{2\zeta+\tau},$$
   which is $1/2$ at $\tau = 0$ and $1$ at $\tau = \infty$. Equivalently, a prior confidence $\pi$ corresponds to $\tau/\zeta = (2\pi - 1)/(1-\pi)$.
   - The three-predictor example in the review notes needs $\tau/\zeta > 7/9$, i.e. prior confidence above $16/25 = 64\%$.
   - A user sign-error rate $\pi_w$ (the random-error model of T4) corresponds to $\tau/\zeta = (1-2\pi_w)/\pi_w$; for example, $\pi_w = 0.1$ gives $\tau/\zeta = 8$. This is a heuristic link between prior quality and where $\tau$ should sit.
   - Caveat: this interprets the MAP only. Full posteriors under Laplace priors behave poorly in high dimensions (Castillo, Schmidt-Hieber & van der Vaart 2015).
4. **Simulation baseline.** Reviewers who know this paper will ask for asymLASSO as a comparator.
   - With recoded columns it is `suni2D(method = "lambda_alpha")` with a sign-only prior, `standardize = TRUE`, and $\alpha$ restricted to $[0.05, 0.95]$.
   - Their simulations already agree with the orthogonal-design proposition: the gains come from correctly labeled weak signals, and with mixed signs it ties the lasso.

### Additional references

- Castillo, I., Schmidt-Hieber, J. and van der Vaart, A. (2015). Bayesian linear regression with sparse priors. *Annals of Statistics*.
- Kawaguchi, E. S., Darst, B. F., Wang, K. and Conti, D. V. (2021). Sign-based shrinkage based on an asymmetric LASSO penalty. *Journal of Data Science* 19(3), 429–449. doi:10.6339/21-JDS1015.

### Clarifications after checking the supplementary proof

- **Lemma 2.1.** Section S1, display (1), third inequality, uses $c\,\mathbf 1^\top(b-\hat b)\le |c|(\|b\|_1-\|\hat b\|_1)$. In the one-predictor counterexample above, the two sides are $1/4$ and $-1/4$. This identifies the failing step directly. Under the null, the directional score interval in the corrected statement is exactly the optimality condition for the zero fit. The printed event permits noise to cross the cheaper threshold while its prediction bound is zero. For T1, keeping the favored-side threshold fixed as $\tau$ grows preserves the null-score control. A mislabeled active coefficient can still widen the error cone, as discussed under T1–T4. [Authors’ supplement, Section S1 (ZIP)](https://jds-online.org/journal/JDS/article/901/file/6775)
- **Which fits the two parametrizations share.** After sign recoding, with unit weights and the same loss normalization, every finite pair $\zeta>0$, $\tau\ge0$ corresponds to $\lambda_K=\zeta+\tau/2$ and $\tau_K=\zeta/(2\zeta+\tau)$. These give thresholds $2\lambda_K\tau_K=\zeta$ and $2\lambda_K(1-\tau_K)=\zeta+\tau$. In particular, a finite pair above the dataset’s saturation threshold reproduces the sign-constrained fit in either parametrization. Their published tuning grid may miss that pair. The reason to use a fixed-$\zeta$ path for the orthogonal comparison is that it holds favored-side shrinkage constant while increasing the cost of a reversal. [Kawaguchi et al., equation (4)](https://doi.org/10.6339/21-JDS1015)
- **How to read the Bayesian sign probability.** The formula beside L1 applies for $\zeta>0$, unit penalty factors and fixed inputs. If the response supplies the first-stage signs or magnitudes, the corresponding prior is data-dependent. The $64\%$ figure translates the boundary for a strict recovery margin in the three-predictor example. Its value depends on that design. Likewise, converting a label-error rate to $\tau/\zeta$ gives a prior interpretation. Choosing the ratio for prediction also depends on which effects are mislabeled, their sizes and their correlations.
- **What the simulation baseline measures.** To isolate the contribution of adaptive magnitudes, give the equal-weight and adaptive fits the same signs, folds, grid of base side-threshold pairs and selection rule. A comparison using Kawaguchi et al.’s published grid instead measures performance under their tuning procedure as well.
