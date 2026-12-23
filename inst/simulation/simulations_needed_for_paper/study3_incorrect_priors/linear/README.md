# Study 3: robustness to incorrect priors (linear)

**Question.** How much does SUNI lose when the directions, the list of likely predictors, or both are wrong?

## Settings

200 replicates each (replicates 1–200).

| Setting | Data | Grid | Fits per replicate |
|---|---|---|---|
| `B4_clean_positive` | Study 2 `clean_positive_n200_p500_snr3` (n 200, p 500, s 12, SNR 3) | rectangular (0.5.2 default) | 27 prior fits |
| `B6_clean_conflict` | Study 2 `clean_conflict_n200_p500_snr3` | rectangular | 27 prior fits |
| `B6c_correlated_conflict` | Study 2 `correlated_conflict_n200_p500_snr3` (B6 with correlated nulls) | rectangular | 27 prior fits |
| `cps` | CPS1985 rows with the sparse semi-synthetic truth: 267 of 534 rows train, 15 predictors, 9 signals, SNR about 0.52; data seed 92e6 + b | rectangular | 27 prior fits + core panel |
| `cps_ntgrid` | The same CPS replicates | the archived negative-threshold grid (`lambda.factor` 1e-4, 20 τ) | 27 prior fits + the no-prior fit `none` |

**Matched designs.** The matched settings use the Study 2 baseline replicates: the same data, noise and folds. The no-prior fit (`suni_uni`) and the other core methods are read from Study 2 rather than refitted.

**CPS1985.** The sparse truth is the lasso 1-SE support refitted by OLS, from `real_designs.rds` of the robustness study.

**Prior scenarios.** `make_priors()` of the robustness study, unchanged, with its rounding and sampling rules. The priors are drawn per replicate from seed 31e6 + b for the matched designs (the same subsets for B4, B6 and B6c) and from 92e6 + 5e5 + b for CPS (as archived). Every interface shares the same priors.

| Key | Prior |
|---|---|
| `none` | No supplied prior: univariate SUNI (`suni_uni` of the core panel; `none` on the CPS negative-threshold grid). |
| `true` | Correct signs for every signal. |
| `half` | Correct signs for a random ceiling(s/2) signals. |
| `flip25` | Every signal signed; a random round(s/4) reversed. |
| `flip50` | Every signal signed; a random round(s/2) reversed. |
| `flipall` | Every signal sign reversed. |
| `true_noise` | Correct signal signs plus random directions on every null. |
| `noise` | Random directions on every null; signals unsigned (irrelevant prior). |
| `random` | Random directions on signals and nulls. |
| `flipall_noise` | Every signal reversed plus random directions on every null. |
| `mix` | `half`, with one third of those signs reversed, plus random directions on min(s, number of nulls) nulls. |

**Interfaces.** Every fit uses the same folds.

| Key | Construction |
|---|---|
| `sign` | **Directions only.** The prior is d_j·\|cor(x_j, y)\| on every predictor: d_j is the supplied sign, else the sample marginal sign. It is recomputed in every training fold, with `prior.anchor = "median"`. At τ = 0 the weights are the univariate ones. |
| `max` | **Directions and relevance.** `beta` is the sign vector, 0 meaning no prior, with `prior.anchor = "max"` (Algorithm 2). |
| `max_sp` | `max` with `sign.penalty = "prior"`: τ acts only on supplied signs. It is skipped when every predictor is signed (then it equals `max`), i.e. for `true_noise`, `random` and `flipall_noise`. |

**Selection ids.** Each fit is reported as `<interface>:<scenario>.<rule>`, where the rule is `min`, `1se`, `tau0`, `tau0_1se` or `tauInf`. For example, `max:flip25.1se`. `tau0` is the matching τ = 0 fit (the adaptive lasso with that interface's weights), so `.min` vs `.tau0` isolates the effect of the sign penalty. The core panel ids are as in Study 1.

**Prior metrics.** These are counted at every selection and stored per replicate:

- **Mislabeled signals** (supplied sign = −true sign): `n_bad` in total; `bad_true` retained with the true sign; `bad_omitted` estimated as zero; `bad_follow` estimated with the supplied wrong sign.
- **Correctly labeled signals:** `n_ok`, and `ok_true` retained with the true sign.
- **Unlabeled signals:** `n_nopr`, and `nopr_true` retained with the true sign.
- **Labeled nulls:** `n_npr`; `fp_pr` selected; `fp_follow` selected with the supplied sign.
- **`viol`:** supplied signs violated by the fit.

RPE is population RPE on the matched designs. On CPS, which has real rows and no population Σ, RPE is the finite-test RPE on the held-out 267 rows (`rpe_test`).

## Reuse

Archived results are in `archived/`. They come from the sign-prior robustness study (sulnet 0.4.2) and its baseline panel: rows, rule summaries, grid summaries, thresholds, tables, README and review findings.

- **CPS1985.** `cps_ntgrid` re-runs the archived CPS replicates on the archived grid with sulnet 0.5.2. `results/reuse_check.csv` compares the two replicate by replicate. All 56 archived fits (the no-prior fit and every interface × scenario, CV min and 1-SE) are reproduced in all 200 replicates, within 1e-15, with identical false-positive counts. `cps` is the same comparison on the default rectangular grid, with the core panel.
- **Model 6.** The archived robustness study used linear_tuned Model 6 (and Model 1, Boston, CPS). Its Model 6 table is kept as historical reference. The new matched designs B4, B6 and B6c replace it, as planned.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `replicates.csv.gz` | One row per replicate × selection, with the prior counts above, interface and scenario. Includes the Study 2 core-panel rows of the same replicates. |
| `summary.csv`, `tau_categories.csv`, `grid_edges.csv`, `failures.csv`, `replicates_per_setting.csv` | As in Study 2. |
| `paired.csv` | Every prior fit vs `suni_uni.<rule>` (and `none.<rule>` on cps_ntgrid) and vs `adalasso_uni.min`; each `.min` vs its `.tau0`. |
| `transitions.csv` | Mean prior counts per setting × selection: the fate of mislabeled signals, retention of correctly labeled and unlabeled signals, labeled nulls selected and followed, violations. |
| `reuse_check.csv` | cps_ntgrid vs the archived robustness fits. |
| `tables.md` | Per setting: RPE of every scenario under both interfaces with CV min and 1-SE (no-prior row repeated), and the fate of mislabeled signals. |
