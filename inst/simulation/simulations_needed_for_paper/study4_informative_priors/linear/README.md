# Study 4: benefits of informative priors (linear)

Study 4A holds the guide magnitudes fixed and varies the directions. Study 4B controls the relative magnitudes (Theorem 4, `thm:favored`, Section 4.3 of the manuscript). Both use 200 replicates (replicates 1–200). Every fit is a `cv.suni2D` on the default rectangular grid with the same ten folds, under the rules `min`, `1se`, `tau0`, `tau0_1se` and `tauInf`.

## 4A. How much are correct directions worth?

| Setting | Data |
|---|---|
| `A_B5_clean_aligned` | Study 2 `clean_aligned_n200_p500_snr3` (B5) |
| `A_B6_clean_conflict` | Study 2 `clean_conflict_n200_p500_snr3` (B6) |
| `A_B6c_correlated_conflict` | Study 2 `correlated_conflict_n200_p500_snr3` (B6 with correlated nulls) |
| `A_boston` | BostonHousing2 rows with the sparse semi-synthetic truth: 253 of 506 rows train, 12 predictors, 8 signals (one with a wrong marginal direction), σ = 0.194; data seed 91e6 + b, as in the robustness study |

**Matched designs.** These settings reuse the Study 2 baseline replicates. The core panel (lasso, adalasso_uni, `suni_uni`, …) is read from Study 2. For Boston the core panel is fitted here.

**Priors.** These are oracle information. Every prior uses the directions-only interface `sign`: prior d_j·|cor(x_j, y)|, with the sample marginal direction where no sign is given. It is recomputed in every training fold, with `prior.anchor = "median"`, so the marginal magnitudes are kept.

| Key | Directions supplied |
|---|---|
| `sign:cov0` | None, i.e. univariate SUNI on this interface. |
| `sign:cov25` … `sign:cov100` | Correct directions on the first round(c·s) signals of one random ordering per replicate, c = 25, 50, 75, 100%. The covered sets are nested. Ordering seed: 41e6 + b, or 91e6 + 7e5 + b for Boston. |
| `sign:target` | B6 and B6c only: correct directions for the three signals whose population marginal sign is wrong. Compare with `cov25`, which also gives three directions. B5 has no such signals. |
| `sign:domain`, `max:domain`, `max_sp:domain` | Boston only: the documented domain signs. These are 10 labels: all 8 signals correctly signed, plus 2 nulls. They are fitted under the three interfaces of Study 3. |

**Archived reference.** The table in the planning README (Boston sparse truth, 100 replicates) came from the `sign_prior_data` semi-synthetic generator. That generator uses its own seeds and split; see `archived/sign_prior_data_*` and `archived/baseline_panel_semisynth22_boston_rows.csv.gz`. The new `A_boston` uses the robustness generator, with 200 replicates, so the two are not the same replicates. The archived robustness Boston rule summary is in `archived/robustness_rules_summary_boston.csv`.

## 4B. How much is imperfect knowledge of predictor relevance worth?

| Setting | Data | Favored-set rows |
|---|---|---|
| `T_B6_clean_conflict` | Study 2 `clean_conflict_n200_p500_snr3` | all 8 |
| `T_B6c_correlated_conflict` | Study 2 `correlated_conflict_n200_p500_snr3` | all 8 |
| `T_B5_clean_aligned` | Study 2 `clean_aligned_n200_p500_snr3` | all 8 |
| `T_B6_clean_conflict_p250`, `_p1000`, `_p2000` | Study 2 `clean_conflict_n200_p{250,1000,2000}_snr3` | `r12_0`, `r12_12`, `r10_12`, `r6_0`, `r0_12` |

The p sweep is completed by `T_B6_clean_conflict` at p = 500.

**Favored sets.** Row `r<a>_<b>` favors a signals and b nulls.

| Row | Signals in G | Nulls in G | Overlooked signals | Information quality |
|---|---:|---:|---:|---|
| `r12_0` | 12 | 0 | 0 | Perfect relevance |
| `r12_6` | 12 | 6 | 0 | Slightly overinclusive |
| `r12_12` | 12 | 12 | 0 | Broad but complete |
| `r10_0` | 10 | 0 | 2 | Slightly incomplete |
| `r10_12` | 10 | 12 | 2 | Imperfect |
| `r6_0` | 6 | 0 | 6 | Precise but incomplete |
| `r6_6` | 6 | 6 | 6 | Highly incomplete with false leads |
| `r0_12` | 0 | 12 | 12 | Irrelevant |

- G is constructed externally, before the response is used. Seed 42e6 + b draws one random ordering of the signals and one of the nulls per replicate, and G takes the first a signals and b nulls. The rows are therefore nested.
- The same G and directions are used for every L.
- Response-selected sets (Theorem 4(b)) are not part of this experiment.

**Priors.** Every predictor gets a nonzero standardized prior magnitude: L on G and 1 elsewhere, L ∈ {1, √log p, 2√log p} (`L1`, `L2`, `L3`).

- **Directions.**
  - `marg`: the sample marginal sign on every predictor.
  - `orac`: the true sign on the signals and the marginal sign on the nulls, the same null convention for both.
  - Directions are recomputed in every training fold.
- **Anchor.** `prior.anchor = "max"` (Algorithm 2), so the guides on standardized predictors are B·L on G and B elsewhere. `guide_ratio.csv` checks that the realized ratio equals L.
- **L = 1.** The prior has equal magnitudes everywhere and does not depend on G. It is fitted once per direction and evaluated against every row's G.
- **References.** Ordinary univariate SUNI (`suni_uni`) and `adalasso_uni` come from the Study 2 replicates of the same data.
- **Selection ids.** `<row>.<L>.<direction>.<rule>`, e.g. `r10_12.L2.orac.1se`. The `tau0` rule is the matching τ = 0 fit with the same baseline weights. It separates the effect of favoring predictors from the incremental value of direction guidance.

**Theorem 4(a) quantity.** For each row, `theorem4.csv` reports the part of the bound that depends on G and L:

s + |G\S| + (|S\G| + |S∩G|/L²)·log p.

For L = 1 there is no favored set, and the quantity is s + s·log p. At p = 500 it is 86.6 for L = 1, and 24 (L2) or 15 (L3) for `r12_0`. The theorem uses a specific calibration of ζ and assumptions on τ and the design. Here ζ and τ are chosen by ordinary CV, so the comparison is empirical.

**Metrics with G.**

- `fp_in_G`, `fp_out_G`: false positives inside and outside G.
- `fav_correct`, `fav_omitted`, `fav_reversed`: favored signals.
- `over_correct`, `over_omitted`, `over_reversed`: overlooked signals.
- Plus RPE, rel_sse, support and the other metrics of the common protocol.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `replicates.csv.gz` | One row per replicate × selection. 4A adds interface, prior and coverage; 4B adds row, L, direction, the G counts and the bound. Includes the Study 2 core-panel rows of the same replicates. |
| `summary.csv`, `tau_categories.csv`, `grid_edges.csv`, `failures.csv`, `replicates_per_setting.csv` | As in Study 2. |
| `paired.csv` | 4A: every prior vs `sign:cov0`, `target` vs `cov25`, vs `suni_uni` and `adalasso_uni.min`, and `.min` vs `.tau0`. 4B: L2 and L3 vs L1 (same row, direction and rule), `orac` vs `marg`, `.min` vs `.tau0`, and vs `suni_uni.min` and `adalasso_uni.min`. |
| `theorem4.csv` | 4B: mean RPE (with MC SE), rel_sse, the G metrics and support per setting × row × L × direction × rule, with the bound. |
| `guide_ratio.csv` | 4B: realized standardized guide ratio on vs off G, its maximum deviation from L, and the spread within and outside G. |
| `tables.md` | 4A coverage tables (CV min and 1-SE, with the core references) and 4B tables per row × L × direction. |
| `figures/coverage.pdf` | RPE and sign recovery against coverage. |
| `figures/theorem4.pdf` | Heatmaps of RPE by row and L, and RPE against the Theorem 4 quantity. |
