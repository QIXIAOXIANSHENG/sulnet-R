# Real-data rerun on Argon (November 2026)

This folder reruns the real-data comparisons of `inst/linear_true_data` (23
regression datasets) and `inst/binomial_true_data` (29 classification
datasets) with the current sulnet (GitHub `QIXIAOXIANSHENG/sulnet-R` commit
`3660e57`, the 2026-11-12 Gaussian solver fix) and the current method
pipelines. Its results replace the old ones in
`inst/linear_true_data/results` and `inst/binomial_true_data/results`. The
old `true_dataset.R` scripts in those folders are unchanged, but they no longer
produced the saved results.

## Datasets and splits

The datasets, preprocessing and 100 random 50-50 splits are the old ones:

- The data are read as in the old `true_dataset.R` scripts.
- Predictors that are constant on the training rows are dropped.
- Linear: `y` is standardized by the training mean and sd for fitting, and
  the MSE is reported on the original scale.
- Binomial: the splits and the 10 CV folds are stratified by class.
- Golub1999 (factor response) is skipped in the linear set. Gode2011 (4 rows
  per class) is skipped in the binomial set.

The old seeds were recovered and checked. `prepare_real_data.R` refits the
old split-1 lasso, whose code did not change, and all 52 datasets reproduce
the saved old value exactly. The seeds are:

- Binomial: `sum(utf8ToInt(name))`.
- Linear CSVs: the position in case-insensitive alphabetical order.
- Linear high-dimensional sets: brca1 1, Koussounadis2014 3, pollution 4,
  Rhee2006 6, Scheetz2006 7, whoari 8.

The splits are therefore the same as in the old results, and old and new rows
can be compared split by split.

## Methods

Every method uses the split's shared 10 folds and the CV minimum.

| row | linear | binomial |
|---|---|---|
| `suni2D_<m>` (m = zeta_tau, lambda_alpha, sum_rate) | `standardize = FALSE`, `lambda.factor = 1e-4`, default tau grid (the `linear_tuned` pipeline) | `standardize = FALSE`; zeta_tau uses tau = zmax * c(1e3, 10^seq(0, -3, by = -0.25), 0) (the tuned binomial pipeline); default grids otherwise |
| `suni2D_<m>_std` | the same with `standardize = TRUE` | the same with `standardize = TRUE` (zmax from the standardized fit) |
| `uniLasso` | `cv.uniLasso(loo = FALSE)` | `cv.uniLasso(loo = FALSE)` |
| `uniLasso_loo` | `cv.uniLasso(loo = TRUE)` (the old row `uniLasso`) | `cv.uniLasso(loo = TRUE)` (the old row `uniLasso`) |
| `lasso` | `cv.glmnet` | `cv.glmnet` |
| `adalasso_uni` | weights from univariate slopes, honest CV (first stage refitted in every fold) | the same, with binomial deviance as the CV loss (from `binomial_sensitivity`) |
| `adalasso_lasso` | weights from a CV lasso, honest (nested) CV | the same |
| `adalasso_uni_naive`, `adalasso_lasso_naive` | not fitted | the old binomial rows `adalasso_uni`/`adalasso_lasso`: full-data weights reused in every CV fold; saved but not plotted |

Two linear settings follow `compare_linear.R`. The glmnet-based paths
(lasso, uniLasso and the lasso first stage) go down to `1e-4` of the largest
lambda, and every linear fit runs with `glmnet.control(fdev = 0, devmax = 1)`.
The adaptive paths have 200 values down to `1e-6`. Binomial fits keep
glmnet's default paths. The binomial `lasso`, `uniLasso_loo` and `*_naive`
rows run the old code unchanged, and they reproduce the old saved rows (see
Results). The linear `uniLasso_loo` row is the old row with the new glmnet
path settings.

A univariate logistic slope can be NA, for example on spambase. The naive
adaptive lasso then fails, because its penalty factor `1 / |b|` is NA. This
is why the old `ada uni` panel of spambase says "failed". The honest-CV
version rescales the columns `x_j |b_j|` for `b_j != 0` only, so a feature
with an NA slope is left out.

## Files

- `real_data_lib.R`: the methods, data readers, split drawing, the evaluation
  of one (dataset, split, method), and the claim-based task runner.
- `prepare_real_data.R` (run locally): writes `prepared/<family>/<id>.rds`
  (x, y, splits) and `prepared/datasets.csv`, and checks the splits.
- `run_real_data.R`: the driver. One task is one dataset, split and method.
  Each task is saved atomically as
  `results/reps/<family>/<id>/s<bbb>_<method>.rds`.
- `task_seconds.R`: per-task times from a pilot. The driver uses them to run
  the longest tasks first.
- `assemble_real_data.R`: builds the per-dataset results, `summary.csv`,
  `raw.csv`, `audit.csv` and the boxplot PDFs.
- `argon/`: the SGE job, the submission script and the finalizer.

## Eviction handling

Any number of jobs on UI, UI-HM and all.q share `results/reps`:

- A task is claimed by atomically creating `<file>.lock` before it runs.
- all.q shards are submitted with `-ckpt user -r y`. An evicted shard is
  rescheduled under the same JOB_ID and takes over its own claims.
- Claims older than 12 hours are taken over by any job.
- A repair pass on UI is held until every shard has left the queue. It reruns
  anything still missing and takes over every remaining claim.
- The finalizer is held on the repair pass. It assembles and plots only if all
  task results exist.

An eviction costs at most the fits that the evicted job's workers were
running.

## Results (run of 2026-11-16)

The run used 63,000 tasks (52 datasets x 100 splits x 11 or 13 methods) and
about 3,100 slot-hours (1,900 linear, 1,200 binomial) on UI, UI-HM and 30
all.q shards. Two all.q shards were evicted and resumed. Nearly all of the
time went to suni2D. Superconductor suni2D la/sr took 2-4 hours per fit, and
mushroom suni2D (separable data) about 1 hour per fit. The finalizer
assembled the results on 2026-11-16 21:30 CST. `audit.csv` (in this folder)
lists the saved and finished count, and the time, of every (dataset, method).
`rerun_summary.csv` comes from `compare_with_old.R`.

### Agreement with the old results

- Binomial `lasso`, `uniLasso_loo` and `*_naive`: the same misclassification
  rate as the old rows on all 100 splits of all 29 datasets. One exception is
  rounding: the old rows were computed on Windows and the new ones on Linux.
  On credit_approval this changes the support by 1 in 12 of the 300
  split-method pairs, with the same error. A Windows refit of
  credit_approval splits 5 and 6 gives back the old supports.
- Linear `uniLasso_loo`: identical to the old row on 18 datasets. It differs
  on Koussounadis2014, Scheetz2006 and brca1, where p > n and the path now
  goes down to `1e-4` instead of glmnet's `0.01`. It also differs on naval
  and miami, where the old path stopped early.
- Naval: the old glmnet-based rows were about 10 times worse, for example
  lasso MSE 2.4e-4 against 2.5e-5 now, because glmnet stopped the path
  early (`fdev`). The other changed rows agree with the old ones to within a
  few percent, apart from the expected method changes. For example,
  `adalasso_uni` on diamond is 18% better with honest CV.

### Failed fits (NA, marked "k/100" in the plots)

| family | dataset | method | ok | cause |
|---|---|---|---|---|
| linear | Rhee2006 | uniLasso_loo | 76 | LOO leverage 1 on singleton columns (as in the old run) |
| linear | elevator | uniLasso_loo | 84 | the same (as in the old run) |
| binomial | Golub1999 | suni2D zt/la/sr, std = FALSE | 99 | split 61 (the same split for all three): no penalty combination was computed by the full-data fit and every fold |
| binomial | spambase | adalasso_uni_naive | 0 | NA univariate slope (as in the old run; not plotted) |
| binomial | credit_approval | adalasso_uni_naive | 99 | the same, in 1 split (not plotted) |

### Main findings (mean test error relative to lasso)

- `standardize = TRUE` suni2D is within 2% of the lasso on 22 of 23 linear
  and 27 of 29 binomial datasets. It is never more than 5% worse, except
  mushroom, where all errors are below 0.03%. It is much better than the
  lasso on naval (0.62).
- Linear, `standardize = FALSE` suni2D is within 2% of `adalasso_uni` on
  20 of 23 datasets. It is better than the lasso on naval (0.70-0.74),
  Rhee2006 and Scheetz2006 (0.97-0.98), and worse on diamond (1.19-1.28), pollution (1.05) and qsar
  (1.03).
- Binomial, `standardize = FALSE` suni2D is often worse than the lasso: more
  than 5% worse on 10-11 of 29 datasets. Examples are Golub1999 (2.1-2.2),
  arcene, chronic_kidney_disease, lsvt (about 1.3-1.5), wine_class2 (1.4)
  and mushroom. It selects much smaller models than the standardized fits.
- uniLasso is the best plotted method on 7 binomial datasets, but more than
  5% worse than the lasso on 9 linear datasets. These include elevator and
  diamond (1.8-2.4), where it is constrained by the sign of the univariate
  slopes.
- The honest-CV adaptive lassos are close to the lasso on the linear sets.
  On the binomial sets they are 5-6% worse on average.
