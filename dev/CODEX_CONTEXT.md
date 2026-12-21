# Package context for the paper project

Updated 2026-12-05. This is a handoff index, not proof that a result is correct.
Verify claims against current source, study reports, and saved results. The working
tree contains uncommitted research; a Git revision alone may not describe it.

## Locations and access

- Package: `D:/Grad study/paper/ME/transfer learning/unilasso/sulnet`.
- Paper: `C:/Users/20020/Desktop/suni latex/68f67f7a9fae228b6541deb9`.
- From the paper project, treat this entire package repository as read-only.
  Do not edit, install from, run simulations in, or change Git state in it.
  Put any generated paper outputs or scratch work in the paper project.
- D: is an external drive and has sometimes been unavailable. If reading fails,
  report that instead of inventing package behavior or results.

## Durable research memory

The existing package memory index is:
`C:/Users/20020/.claude/projects/d--Grad-study-paper-ME-transfer-learning-unilasso-sulnet/memory/MEMORY.md`.

Read this index, then explicitly open the topic files relevant to the task.
Codex should not assume Claude's `@path` import syntax loads those files.
Treat the memory directory as read-only from the paper project. Its entries are
dated research history; current code and checked results take precedence.
Paths such as `inst/...`, `R/...`, and `dev/...` in those notes refer to this
package root, not the paper root.

Useful topic files include `paper-theory-plan.md`, `cv-shared-penalty-grid.md`,
`zt-grid-implementation.md`, `sign-rashomon-study.md`,
`sign-prior-robustness-study.md`, `sign-baseline-panel-study.md`, and
`data-prior-weights-study.md`.

## Implementation map

- Package name `sulnet`, currently version 0.4.2 in `DESCRIPTION`.
- Main two-dimensional estimator: `R/suni2D.r`; cross-validation:
  `R/cv.suni2D.r`. Check these and `man/suni2D.Rd` for actual arguments.
- Prior fitting: `R/priorFit.R`, `R/uniFit.R`, and `src/betaFIT.f90`.
- Zeta/tau paths: `R/suniZTpath.r`, `R/suniZTlogpath.R`,
  `src/suniZTNET.f90`, and `src/suniZTlogNET.f90`.
- Other parameterizations have LA and SR path/solver files. Related public
  interfaces include `sulnet`, `sulnet2D`, and their CV functions.
- Gaussian and binomial behavior should be checked separately. Do not extend
  claims to other families merely because older package files support them.
- Prefer current local source over an installed R package, which may be older.

## Estimator and tuning essentials

For the Gaussian theory sketch, ignoring penalty factors and using its stated
normalization, gamma_j = beta_j * theta_j gives the objective

    ||y - X gamma||^2 / (2n)
      + zeta * sum_j |gamma_j| / |beta_j|
      + tau * sum_j (d_j gamma_j)_- / |beta_j|,
    d_j = sign(beta_j).

The prior magnitude controls adaptive weights; its direction selects the side
receiving the extra penalty. Zero weights, standardization, prior scaling, and
penalty factors require the implementation's actual handling.

- `tau = 0` removes the additional sign penalty. Equality to a particular
  adaptive-lasso baseline also requires matching first-stage weights and fit
  conventions; it is not universal for all priors.
- `tau = Inf` fits the hard sign constraint. A finite saturation threshold can
  already yield that constrained solution.
- `standardize = TRUE` uses only prior signs in the documented formulation;
  `FALSE` retains magnitude effects. State the setting in paper comparisons.
- Zeta/tau is the default parameterization. Rectangular is the default tau
  grid; `negative_threshold` supplies a zeta-dependent tau matrix.
- User rule: CV folds refit the same numerical zeta AND tau values from the
  full-data grid. Do not substitute independently generated fold grids and
  align them only by index.
- Character priors include lasso, elastic net, relaxed lasso, and ridge.
  Current anchor defaults are `max` for lasso/enet/ridge and `none` for relaxed
  (lasso/enet changed from `none` in 0.5.2);
  supplied numeric priors default to `max`. Verify in current source.
- `sign.penalty = "prior"` limits the extra penalty to supplied signs; it
  does not itself exclude predictors lacking a nonzero supplied prior.

## Paper evidence and theory

- `inst/simulation/paper_notes/linear_sign_rashomon.md`: main narrative report.
- `inst/simulation/paper_notes/theory_outline.md`: provisional theory plan,
  review notes, and subsequent clarifications. Read the whole current file
  before using an early statement. It contains sketches, not established proofs.
- `inst/simulation/paper_notes/check_kawaguchi_lemma21.py`: a check related to
  the asymLASSO discussion. Consult the notes and original reference before
  claiming novelty, equivalence, or a flaw in a published result.
- In theory notation, `s` is sparsity and `d_j` is prior direction. Some older
  narrative notes still use `s_j` for direction.
- A sign-constrained solution agrees with the imposed signs by construction;
  the substantive questions concern truth, rates, and the cost of wrong priors.

Relevant study folders under `inst/simulation/` include `linear_sign_rashomon`,
`sign_prior_robustness`, `sign_baseline_panel`, and `data_prior_weights`.
Also consult `inst/sign_prior_data`, `inst/true_data_argon`,
`inst/linear_true_data`, `inst/binomial_true_data`, and
`dev/zeta_tau_grid_development` when relevant. Read each study's README and
table-generation scripts; distinguish CV minimum from the one-SE choice, and
verify every numerical claim against the corresponding saved table/results.

Research history suggests sign information can affect the one-SE choice while
minimum-CV prediction often ties adaptive baselines. This is setting-dependent,
not a blanket superiority claim. Wrong priors can hurt the one-SE choice even
when tau = 0 is in the candidate grid; its presence is not a guarantee of safety.

User decision recorded 2026-12-04: the experimental `zero = "scaled"` fallback
was reverted from the package and should stay out of the report and paper.
Its internal results and patch remain in `inst/simulation/data_prior_weights`.

## Working conventions

- Never commit, push to Overleaf, submit cluster jobs, or message others unless
  the user asks for that action.
- Keep paper-project Codex instructions/configuration locally excluded from Git.
- Preserve existing manuscript edits and uncommitted package research.
- When R execution is authorized, use PowerShell with an R script file; the
  historical notes report Rscript crashes under Git Bash.
- For cluster provenance, read the study README and `argon-access.md`; do not
  assume a remote installed package matches current local source.
