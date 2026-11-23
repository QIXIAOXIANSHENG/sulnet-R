## Results of the SNR / n / p sensitivity study from the saved replicates.
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_sensitivity/summarize_sensitivity.R \
##     [rep_dir] [out_dir]
## Defaults: rep_dir = <out_dir>/reps, out_dir = inst/simulation/linear_sensitivity
##
## Writes
##   <out_dir>/results/res_<id>.rds  one per setting: setting, reps, raw
##       (B x 11 methods x 7 criteria), method_seconds (B x 11), seconds (B),
##       mean, se, n
##   <out_dir>/sensitivity_summary.rds and .csv  one row per model, sweep,
##       setting, method and criterion: mean, se and number of replicates.
##       The baseline setting appears in each of the three sweeps. Extra
##       criteria: rr = rpe / SNR (prediction error relative to that of the
##       null predictor, Hastie, Tibshirani & Tibshirani 2020) and seconds.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
out_dir <- arg(2, "inst/simulation/linear_sensitivity")
rep_dir <- arg(1, file.path(out_dir, "reps"))
## the libraries are needed only for names and settings; no fits are run
suppressPackageStartupMessages({
  library(sulnet)
  library(glmnet)
  library(uniLasso)
})
for (f in file.path("inst/simulation", c("compare_linear.R",
  "linear_tuned/fit_methods_tuned.R", "linear_sensitivity/sensitivity_lib.R"))) {
  source(f)
}
res_dir <- file.path(out_dir, "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

settings <- do.call(rbind, lapply(as.integer(names(designs)), setting_table))
files <- list.files(rep_dir, pattern = "^m[0-9]+_n[0-9]+_p[0-9]+_k-?[0-9]+_b[0-9]+\\.rds$")
file_id <- sub("_b[0-9]+\\.rds$", "", files)
file_b <- as.integer(sub(".*_b([0-9]+)\\.rds$", "\\1", files))

mean_se <- function(a) {
  n_ok <- colSums(!is.na(a))
  list(mean = colMeans(a, na.rm = TRUE),
    se = apply(a, 2, sd, na.rm = TRUE) / sqrt(n_ok), n = n_ok)
}

rows <- list()
for (id in unique(settings$id)) {
  sel <- which(file_id == id)
  if (!length(sel)) next
  sel <- sel[order(file_b[sel])]
  saved <- lapply(file.path(rep_dir, files[sel]), readRDS)
  st <- settings[settings$id == id, ][1, c("model", "n", "p", "k", "scale",
    "snr", "id")]
  raw <- aperm(simplify2array(lapply(saved, `[[`, "crit")), c(3, 1, 2))
  dimnames(raw) <- list(NULL, method_names_tuned, colnames(saved[[1]]$crit))
  method_seconds <- t(vapply(saved, `[[`, numeric(length(method_names_tuned)),
    "method_seconds"))
  colnames(method_seconds) <- method_names_tuned
  crit <- c(dimnames(raw)[[3]], "rr")
  stat <- lapply(crit, function(cr) {
    a <- matrix(raw[, , if (cr == "rr") "rpe" else cr], nrow = dim(raw)[1])
    mean_se(if (cr == "rr") a / st$snr else a)
  })
  names(stat) <- crit
  stat$seconds <- mean_se(method_seconds)
  saveRDS(list(setting = st, reps = file_b[sel], raw = raw,
    method_seconds = method_seconds,
    seconds = vapply(saved, `[[`, 0, "seconds"),
    mean = sapply(stat, `[[`, "mean"), se = sapply(stat, `[[`, "se"),
    n = sapply(stat, `[[`, "n")), file.path(res_dir, paste0("res_", id, ".rds")))
  for (cr in names(stat)) {
    rows[[length(rows) + 1L]] <- data.frame(id = id, method = method_names_tuned,
      criterion = cr, mean = stat[[cr]]$mean, se = stat[[cr]]$se,
      n_reps = stat[[cr]]$n)
  }
  message(sprintf("%-22s %3d replicates", id, length(sel)))
}
summary <- merge(settings, do.call(rbind, rows), by = "id")
summary$design <- vapply(as.character(summary$model),
  function(m) designs[[m]]$label, "")
summary <- summary[order(summary$model, summary$sweep, summary$n, summary$p,
  summary$k, match(summary$method, method_names_tuned),
  summary$criterion), c("model", "design", "sweep", "id", "n", "p", "k",
  "scale", "snr", "method", "criterion", "mean", "se", "n_reps")]
rownames(summary) <- NULL
saveRDS(summary, file.path(out_dir, "sensitivity_summary.rds"))
write.csv(summary, file.path(out_dir, "sensitivity_summary.csv"),
  row.names = FALSE)
message("wrote ", nrow(summary), " summary rows")
