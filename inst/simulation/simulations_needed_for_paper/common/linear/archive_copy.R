## Copy the archived results that the paper studies reuse into
## <study>/linear/archived/, and write MANIFEST.csv (one row per archived
## item: source, generator, settings, replicates, seeds, folds, versions,
## methods, grid, selection rule, metric, reuse status).
##
## Run locally from any directory (reads the original study folders of
## inst/simulation and inst/sign_prior_data; never modifies them):
##   Rscript common/linear/archive_copy.R
## Large archives are copied as compact per-replicate tables (csv.gz) built
## from the archived per-replicate .rds files; small summaries are copied as
## they are.

here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else normalizePath("common/linear")
})
ROOT <- normalizePath(file.path(here, "..", ".."))
SIM <- normalizePath(file.path(ROOT, ".."))
INST <- normalizePath(file.path(SIM, ".."))

arch <- function(study) {
  d <- file.path(ROOT, study, "linear", "archived")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
copy <- function(from, to_dir, name = basename(from)) {
  stopifnot(file.exists(from))
  ok <- file.copy(from, file.path(to_dir, name), overwrite = TRUE, copy.date = TRUE)
  if (!ok) stop("copy failed: ", from)
  invisible(file.path(to_dir, name))
}
write_gz <- function(df, file) {
  con <- gzfile(file, "w")
  on.exit(close(con))
  utils::write.csv(df, con, row.names = FALSE)
  invisible(file)
}
rel <- function(path) sub(paste0("^", gsub("([.()])", "\\\\\\1", INST), "/?"), "inst/",
  normalizePath(path, winslash = "/"))
manifest <- list()
add <- function(...) {
  a <- list(...)
  a$stringsAsFactors <- NULL
  manifest[[length(manifest) + 1L]] <<- as.data.frame(a, stringsAsFactors = FALSE)
}

## =================================================================== Study 2
## Matched sensitivity study: the 78 settings that Study 2 shares (s = 12)
a2 <- arch("study2_sensitivity")
mdir <- file.path(SIM, "linear_matched_sensitivity", "results", "main")
env2 <- new.env()
env2$STUDY_DIR <- file.path(ROOT, "study2_sensitivity", "linear")
env2$MATCHED_BLOCK <- 4L
env2$matched_id <- function(covariance, pattern, n, p, snr, k = 3L) {
  fmt <- function(v) gsub("[.]", "p", sub("[.]$", "", sub("0+$", "", sprintf("%.4f", v))))
  id <- sprintf("%s_%s_n%d_p%d_snr%s", covariance, pattern, as.integer(n), as.integer(p), fmt(snr))
  ifelse(k == 3L, id, sprintf("%s_s%d", id, 4L * k))
}
sys.source(file.path(env2$STUDY_DIR, "tasks.R"), envir = env2)
st2 <- env2$study_settings()
overlap <- st2$setting[st2$k == 3L]
stopifnot(length(overlap) == 78L)
rows <- list()
diag_rows <- list()
for (id in overlap) {
  r <- readRDS(file.path(mdir, "settings", sprintf("res_%s.rds", id)))
  raw <- r$raw
  for (m in dimnames(raw)[[2]]) {
    rows[[length(rows) + 1L]] <- data.frame(setting = id, rep = seq_len(dim(raw)[1]),
      method = m, raw[, m, ], check.names = FALSE)
  }
  if (!is.null(r$suni_diagnostics)) {
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(setting = id,
      rep = seq_len(nrow(r$suni_diagnostics)), r$suni_diagnostics, check.names = FALSE)
  }
}
f1 <- write_gz(do.call(rbind, rows), file.path(a2, "matched_reps.csv.gz"))
f2 <- write_gz(do.call(rbind, diag_rows), file.path(a2, "matched_suni_diagnostics.csv.gz"))
ms <- utils::read.csv(file.path(mdir, "matched_summary.csv"), stringsAsFactors = FALSE)
idcol <- intersect(c("id", "setting"), names(ms))[1]
write_gz(ms[ms[[idcol]] %in% overlap, ], file.path(a2, "matched_summary_overlap.csv.gz"))
ta <- utils::read.csv(file.path(mdir, "tau_summary.csv"), stringsAsFactors = FALSE)
idcol <- intersect(c("id", "setting"), names(ta))[1]
utils::write.csv(ta[ta[[idcol]] %in% overlap, ], file.path(a2, "tau_summary_overlap.csv"), row.names = FALSE)
for (f in c("run_audit.csv", "versions.csv")) copy(file.path(mdir, f), a2)
copy(file.path(SIM, "linear_matched_sensitivity", "README.md"), a2, "matched_sensitivity_README.md")
add(study = "study2_sensitivity (and Study 1 B4-B6)", item = "archived/matched_reps.csv.gz",
  source = rel(file.path(mdir, "settings")),
  generator = "matched_sensitivity_lib.R draw_design/draw_noise/draw_matched_foldid",
  settings = "78 one-at-a-time SNR/n/p settings with s = 12 (6 scenarios)",
  reps = "1-500", seeds = "x 11e6/12e6+b, noise 13e6+b, folds 14e6+1000b+n",
  folds = "10, shared by all methods", versions = "sulnet 0.4.0 (3660e57), glmnet 5.2, uniLasso 2.11, R 4.2.2",
  methods = "suni2D (univariate guide), uniLasso, uniLasso_loo, lasso, adalasso_uni, adalasso_lasso",
  grid = "suni2D zeta_tau standardize=FALSE lambda.factor 1e-4, 0.4.0 default grid",
  rule = "CV minimum", metric = "population RPE (exact), sse, rel_sse, support, tp, fp, sign, conflict recovery",
  status = "reusable: the five baselines reproduce exactly with the new code (verified, replicate 1 of clean_conflict); suni2D is superseded by the 0.5.2 refit (differs slightly)",
  stringsAsFactors = FALSE)

## =================================================================== Study 1
a1 <- arch("study1_benchmarks")
lt <- file.path(SIM, "linear_tuned")
crit_rows <- list()
for (f in list.files(file.path(lt, "reps"), pattern = "^m[0-9]+_b[0-9]+[.]rds$", full.names = TRUE)) {
  r <- readRDS(f)
  k <- as.integer(sub("^m([0-9]+)_b.*", "\\1", basename(f)))
  b <- as.integer(sub(".*_b([0-9]+)[.]rds$", "\\1", basename(f)))
  crit_rows[[length(crit_rows) + 1L]] <- data.frame(model = k, rep = b,
    method = rownames(r$crit), r$crit, seconds = r$method_seconds[rownames(r$crit)],
    check.names = FALSE)
}
write_gz(do.call(rbind, crit_rows), file.path(a1, "linear_tuned_reps.csv.gz"))
prow <- list()
for (f in list.files(file.path(lt, "reps_prior"), pattern = "[.]rds$", full.names = TRUE)) {
  r <- readRDS(f)
  parts <- regmatches(basename(f), regexec("^m([0-9]+)_b([0-9]+)_(.*)[.]rds$", basename(f)))[[1]]
  cr <- if (is.matrix(r$crit)) r$crit else matrix(r$crit, 1L, dimnames = list(NULL, names(r$crit)))
  prow[[length(prow) + 1L]] <- data.frame(model = as.integer(parts[2]), rep = as.integer(parts[3]),
    variant = parts[4], cr, check.names = FALSE)
}
write_gz(do.call(rbind, prow), file.path(a1, "linear_tuned_prior_variants.csv.gz"))
for (k in 1:10) copy(file.path(lt, sprintf("res_model%d.rds", k)), a1)
copy(file.path(lt, "README.md"), a1, "linear_tuned_README.md")
copy(file.path(lt, "linear_tuned_tables.pdf"), a1)
add(study = "study1_benchmarks", item = "archived/linear_tuned_reps.csv.gz, res_model<k>.rds",
  source = rel(file.path(lt, "reps")), generator = "linear_tuned_simulation.R model_data/rep_data (models 1-5 from the Windows data cache, copied to common/linear/data)",
  settings = "linear_tuned models 1-10 (M5 = B3, M10 = B7)", reps = "1-200",
  seeds = "models 1-4: set.seed(k) then replicates in order; models 5-10: set.seed(b)",
  folds = "10, drawn after the data", versions = "sulnet 0.5.1 (af09cf9), glmnet 5.2, uniLasso 2.11, R 4.2.2",
  methods = "suni2D_uni/lasso/ridge/enet (lasso/enet with the 0.5.1 anchor 'none'), uniLasso_loo, uniLasso, adalasso_uni, adalasso_lasso, asymLASSO, lasso",
  grid = "rectangular, lambda.factor 1e-4, 100 x 20", rule = "CV minimum",
  metric = "finite-test RPE (100 test rows; 30 for models 1-3), sse, support, sign (all p), tpr, fpr",
  status = "reusable: every method of model 5 replicate 1 reproduces exactly (suni2D_lasso/enet equal the 0.5.2 default variants lasso_uni_min / enet0.01_uni_min); the new run adds suni_relaxed, 1-SE rules and population RPE",
  stringsAsFactors = FALSE)
add(study = "study1_benchmarks", item = "archived/linear_tuned_prior_variants.csv.gz",
  source = rel(file.path(lt, "reps_prior")), generator = "as above",
  settings = "models 1-10 x 16 prior configurations", reps = "1-200", seeds = "as above",
  folds = "as above", versions = "sulnet 0.5.2 (anchor max)", methods = "suni2D lasso/enet priors (prior.control variants)",
  grid = "rectangular", rule = "variant name (min / 1se first stage)", metric = "as above",
  status = "reference: the prespecified 0.5.2 defaults are lasso_uni_min and enet0.01_uni_min (= suni_lasso, suni_enet of the new run)",
  stringsAsFactors = FALSE)

## =================================================================== Study 3
a3 <- arch("study3_incorrect_priors")
rob <- file.path(SIM, "sign_prior_robustness")
for (f in list.files(file.path(rob, "results"), full.names = TRUE)) {
  if (!dir.exists(f)) copy(f, a3, paste0("robustness_", basename(f)))
}
copy(file.path(rob, "README.md"), a3, "robustness_README.md")
if (file.exists(file.path(rob, "REVIEW_FINDINGS.md"))) copy(file.path(rob, "REVIEW_FINDINGS.md"), a3, "robustness_REVIEW_FINDINGS.md")
pan <- file.path(SIM, "sign_baseline_panel", "results")
for (f in c("robust_rows.csv.gz", "robust_checks.csv", "robust_cuts.csv.gz")) copy(file.path(pan, f), a3, paste0("baseline_panel_", f))
add(study = "study3_incorrect_priors", item = "archived/robustness_*, baseline_panel_robust_*",
  source = paste(rel(file.path(rob, "results")), rel(pan), sep = "; "),
  generator = "robust_lib.R setting_data (m1, m1_snr1, m6, m6_snr10, boston, cps)",
  settings = "linear_tuned model 1 (SNR 51, 1), model 6 (SNR 3, 10), BostonHousing2, CPS1985",
  reps = "1-200", seeds = "data seed + rep (81e6, 86e6, 91e6, 92e6); priors seed + 5e5 + rep",
  folds = "10, drawn after the data", versions = "sulnet 0.4.2 (3afdd73), glmnet 5.2, uniLasso 2.11",
  methods = "suni2D none/sign/max/max_sp x 10 prior scenarios; adalasso_uni, uniLasso, uniLasso_loo, lasso",
  grid = "negative-threshold, lambda.factor 1e-4, ntau 20", rule = "CV minimum, 1-SE (get1seZT), full grid",
  metric = "exact RPE (synthetic) / held-out-half RPE (real rows), sign counts",
  status = "cps: reproduces exactly with sulnet 0.5.2 (replicate 1, every fit, max diff 4e-15) and is rerun as setting cps_ntgrid; m6 is linear_tuned model 6 (not B6), kept as historical reference",
  stringsAsFactors = FALSE)

## =================================================================== Study 4
a4 <- arch("study4_informative_priors")
ss <- utils::read.csv(gzfile(file.path(pan, "semisynth22_rows.csv.gz")), stringsAsFactors = FALSE)
idc <- names(ss)[vapply(ss, function(v) any(grepl("BostonHousing2_sparse_real", v)), TRUE)][1]
write_gz(ss[ss[[idc]] == "BostonHousing2_sparse_real", ], file.path(a4, "baseline_panel_semisynth22_boston_rows.csv.gz"))
sd <- file.path(INST, "sign_prior_data", "simulation", "results")
for (f in c("sim_designs.csv", "sim_tables.md", "sim_paired.csv")) copy(file.path(sd, f), a4, paste0("sign_prior_data_", f))
sr <- utils::read.csv(gzfile(file.path(sd, "sim_replicates.csv.gz")), stringsAsFactors = FALSE)
idc <- names(sr)[vapply(sr, function(v) any(grepl("BostonHousing2", v)), TRUE)][1]
write_gz(sr[grepl("BostonHousing2", sr[[idc]]), ], file.path(a4, "sign_prior_data_sim_replicates_boston.csv.gz"))
rs <- utils::read.csv(file.path(rob, "results", "rules_summary.csv"), stringsAsFactors = FALSE)
scol <- names(rs)[vapply(rs, function(v) any(v == "boston"), TRUE)][1]
if (!is.na(scol)) utils::write.csv(rs[rs[[scol]] == "boston", ], file.path(a4, "robustness_rules_summary_boston.csv"), row.names = FALSE)
add(study = "study4_informative_priors", item = "archived/baseline_panel_semisynth22_boston_rows.csv.gz, sign_prior_data_*",
  source = paste(rel(pan), rel(sd), sep = "; "),
  generator = "sign_prior_data/simulation/sim_lib.R sim_rep (half split, set.seed(design seed + rep))",
  settings = "BostonHousing2_sparse_real (8 signals, 1 wrong marginal sign)", reps = "1-100",
  seeds = "sim_designs.csv", folds = "10", versions = "see sign_baseline_panel/README.md",
  methods = "lasso, adalasso_uni, suni2D with domain signs (directions only, max anchor), ...",
  grid = "see source", rule = "CV minimum, 1-SE",
  metric = "held-out-half RPE, correct / omitted / reversed / false positives",
  status = "historical reference (different replicate generator from the new A_boston, which uses the robustness study's generator, seed 91e6 + rep)",
  stringsAsFactors = FALSE)

## =================================================================== Study 5
a5 <- arch("study5_rashomon")
rr <- file.path(SIM, "linear_sign_rashomon")
for (f in c("endpoint_check.csv", "paired_vs_adalasso_path.csv", "rashomon_set.csv",
  "readme_tables.md", "sign_fate.csv", "summary_long.csv", "tables.md")) {
  copy(file.path(rr, "results", f), a5, paste0("rashomon_", f))
}
rm_ <- utils::read.csv(file.path(rr, "results", "replicate_metrics.csv"), stringsAsFactors = FALSE)
scol <- names(rm_)[vapply(rm_, function(v) any(v == "mixD_snr5"), TRUE)][1]
write_gz(rm_[rm_[[scol]] == "mixD_snr5", ], file.path(a5, "rashomon_replicate_metrics_mixD_snr5.csv.gz"))
for (f in list.files(file.path(rr, "followup", "results"), pattern = "[.](csv|md)$", full.names = TRUE)) {
  copy(f, a5, paste0("followup_", basename(f)))
}
for (f in c("pilot_replicates.csv", "pilot_rset.csv", "pilot_tables.md", "screen_tables.md")) {
  copy(file.path(rr, "semisynth", "results", f), a5, paste0("semisynth_", f))
}
for (f in c("README.md", "REVIEW_FINDINGS.md")) {
  if (file.exists(file.path(rr, f))) copy(file.path(rr, f), a5, paste0("rashomon_", f))
}
copy(file.path(rr, "followup", "README.md"), a5, "followup_README.md")
copy(file.path(rr, "semisynth", "README.md"), a5, "semisynth_README.md")
rw <- utils::read.csv(gzfile(file.path(pan, "rashomon_rows.csv.gz")), stringsAsFactors = FALSE)
scol <- names(rw)[vapply(rw, function(v) any(v == "mixD_snr5"), TRUE)][1]
write_gz(rw[rw[[scol]] == "mixD_snr5", ], file.path(a5, "baseline_panel_rashomon_rows_mixD_snr5.csv.gz"))
add(study = "study5_rashomon", item = "archived/rashomon_*, followup_*, semisynth_*, baseline_panel_rashomon_rows_mixD_snr5.csv.gz",
  source = paste(rel(file.path(rr, "results")), rel(file.path(rr, "followup", "results")),
    rel(file.path(rr, "semisynth", "results")), rel(pan), sep = "; "),
  generator = "sign_rashomon_lib.R design_data (mixD: seed 63e6 + rep); semisynth_lib.R (pilot designs: design seed + rep)",
  settings = "mixD_snr5 and the other designed settings; 16 pilot designs", reps = "mixD 101-300; pilot 101-120; screen 1-20",
  seeds = "design seed + rep", folds = "10, drawn after the data",
  versions = "sulnet 0.4.x (see source READMEs), glmnet 5.2, uniLasso 2.11",
  methods = "adalasso_uni, uniLasso (LOO, non-LOO), suni2D plain and true-direction prior, analyze_suni rules; baseline panel: lasso and others",
  grid = "negative-threshold, lambda.factor 1e-4 (follow-up: extended to 1e-6)",
  rule = "region = smaller CV min of the tau = 0 / Inf columns + 1 SE; anchored, package, oracle rules",
  metric = "exact RPE, reversed / zero / false positives, sign fate",
  status = "mixD_snr5: replicate 101 reproduces exactly with sulnet 0.5.2 (every rule, ~1e-16); the new run repeats replicates 101-300 with the full panel; pilot results are kept separate from the confirmation replicates 1001-1200",
  stringsAsFactors = FALSE)

man <- do.call(rbind, manifest)
utils::write.csv(man, file.path(ROOT, "MANIFEST.csv"), row.names = FALSE)
cat("wrote", nrow(man), "manifest rows\n")
for (s in c("study1_benchmarks", "study2_sensitivity", "study3_incorrect_priors",
  "study4_informative_priors", "study5_rashomon")) {
  fs <- list.files(file.path(ROOT, s, "linear", "archived"), full.names = TRUE)
  cat(s, ":", length(fs), "files,", round(sum(file.size(fs)) / 2^20, 1), "MB\n")
}
