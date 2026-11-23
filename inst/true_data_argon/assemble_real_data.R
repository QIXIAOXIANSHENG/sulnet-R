## Collect the per-task results of run_real_data.R into one result per dataset,
## in the format of the old true_dataset.R results, plus tables and boxplots.
##
## Usage, from the study root:
##   Rscript inst/true_data_argon/assemble_real_data.R \
##     [rep_dir] [out_root] [nsplit] [require_complete]
## Defaults: rep_dir = results/reps, out_root = results, nsplit = 100,
##   require_complete = FALSE (TRUE stops before writing anything if a task
##   result is missing).
##
## Writes, for family = gaussian and binomial, into <out_root>/<family>/:
##   <name>.rds  a list with
##     raw       nsplit matrices, methods x criteria (gaussian: mse, support;
##               binomial: misclass, deviance, support); NA if the method
##               failed or the task is missing
##     mean, se, table  summarize_sim(raw) (se = sd / sqrt(finished splits))
##     n_ok      splits in which each method finished
##     info      n, p (after dummy coding) and, for binomial, the rows with y = 1
##     seconds   nsplit x methods matrix of fitting times
##     p_kept    predictors left after dropping those constant on the training
##               rows, per split
##     errors    data.frame(split, method, error) of the failed fits
##     warnings  data.frame(method, message, splits): distinct warnings and the
##               number of splits that gave them
##     seed, settings
##   summary.csv, raw.csv  one row per dataset and method / dataset, split and
##               method
##   <linear|binomial>_true_data_boxplots.pdf  one panel per dataset
## and <out_root>/audit.csv: per family, dataset and method, the number of
## saved splits, finished splits and total and mean seconds.

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) {
  if (length(args) >= i && nzchar(args[i])) args[i] else default
}
rep_dir <- arg(1, "results/reps")
out_root <- arg(2, "results")
nsplit <- as.integer(arg(3, "100"))
require_complete <- as.logical(arg(4, "FALSE"))
data_dir <- "prepared"

source("inst/simulation/compare_linear.R") # summarize_sim
source("inst/true_data_argon/real_data_lib.R")
source("inst/simulation/plot_real_data.R")

index <- read.csv(file.path(data_dir, "datasets.csv"), stringsAsFactors = FALSE)
settings <- list(
  date = format(Sys.time(), "%Y-%m-%d"),
  sulnet = "GitHub QIXIAOXIANSHENG/sulnet-R 3660e57",
  methods = paste(
    "gaussian: linear_tuned pipeline (suni2D std F/T, lambda.factor 1e-4;",
    "uniLasso loo F/T; lasso; honest-CV adaptive lassos), glmnet paths to 1e-4,",
    "glmnet.control(fdev = 0, devmax = 1), y standardized on the training rows.",
    "binomial: suni2D std F/T with tau = zmax * c(1e3, 10^seq(0, -3, -0.25), 0)",
    "for zeta_tau; uniLasso loo F/T; lasso; honest-CV adaptive lassos;",
    "naive adaptive lassos of the old tables (*_naive). All cv.min, 10 folds."
  )
)

missing_total <- 0L
audit <- list()
assembled <- list()
for (fam in c("gaussian", "binomial")) {
  idx <- index[index$family == fam, ]
  methods <- method_names_real[[fam]]
  crit <- crit_names_real[[fam]]
  res_fam <- list()
  for (i in seq_len(nrow(idx))) {
    id <- idx$id[i]
    raw <- replicate(nsplit, matrix(NA_real_, length(methods), length(crit),
      dimnames = list(methods, crit)), simplify = FALSE)
    seconds <- matrix(NA_real_, nsplit, length(methods),
      dimnames = list(NULL, methods))
    p_kept <- rep(NA_integer_, nsplit)
    errors <- list()
    warns <- list()
    n_files <- setNames(integer(length(methods)), methods)
    for (b in seq_len(nsplit)) {
      for (m in methods) {
        f <- task_file(rep_dir, fam, id, b, m)
        if (!file.exists(f)) next
        r <- readRDS(f)
        n_files[[m]] <- n_files[[m]] + 1L
        raw[[b]][m, ] <- r$crit[crit]
        seconds[b, m] <- r$seconds
        p_kept[b] <- r$p_kept
        if (!is.na(r$error)) {
          errors[[length(errors) + 1L]] <- data.frame(split = b, method = m,
            error = r$error)
        }
        if (!is.null(r$warnings)) {
          warns[[length(warns) + 1L]] <- data.frame(method = m,
            message = r$warnings$message, split = b)
        }
      }
    }
    missing_total <- missing_total + sum(nsplit - n_files)
    n_ok <- rowSums(!is.na(sapply(raw, function(r) r[, 1])))
    warn_tab <- if (length(warns)) {
      w <- do.call(rbind, warns)
      aggregate(split ~ method + message, data = w, FUN = length)
    }
    if (!is.null(warn_tab)) names(warn_tab)[3] <- "splits"
    info <- c(n = idx$n[i], p = idx$p[i])
    if (fam == "binomial") info <- c(info, n_y1 = idx$n_y1[i])
    res_fam[[idx$name[i]]] <- c(summarize_sim(raw), list(
      n_ok = n_ok, raw = raw, info = info, seconds = seconds,
      p_kept = p_kept,
      errors = if (length(errors)) do.call(rbind, errors),
      warnings = warn_tab, seed = idx$seed[i], settings = settings
    ))
    audit[[length(audit) + 1L]] <- data.frame(family = fam,
      dataset = idx$name[i], method = methods, saved = n_files[methods],
      finished = n_ok[methods],
      total_hours = colSums(seconds, na.rm = TRUE) / 3600,
      mean_seconds = colMeans(seconds, na.rm = TRUE), row.names = NULL)
  }
  assembled[[fam]] <- res_fam
}
audit <- do.call(rbind, audit)
message(sprintf("%d of %d task results missing", missing_total,
  sum(index$family == "gaussian") * nsplit *
    length(method_names_real$gaussian) +
    sum(index$family == "binomial") * nsplit *
      length(method_names_real$binomial)))
if (require_complete && missing_total > 0L) {
  stop(missing_total, " task results are missing; nothing written")
}
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
write.csv(audit, file.path(out_root, "audit.csv"), row.names = FALSE)

for (fam in names(assembled)) {
  res_fam <- assembled[[fam]]
  out_dir <- file.path(out_root, fam)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(res_fam)) {
    saveRDS(res_fam[[name]], file.path(out_dir, paste0(name, ".rds")))
  }
  crit <- crit_names_real[[fam]]
  summary_tab <- do.call(rbind, lapply(names(res_fam), function(name) {
    r <- res_fam[[name]]
    out <- data.frame(dataset = name, method = rownames(r$mean))
    for (k in crit) {
      out[[paste0(k, "_mean")]] <- r$mean[, k]
      out[[paste0(k, "_se")]] <- r$se[, k]
    }
    out$n_ok <- r$n_ok
    out$mean_seconds <- colMeans(r$seconds, na.rm = TRUE)
    out
  }))
  raw_tab <- do.call(rbind, lapply(names(res_fam), function(name) {
    raw <- res_fam[[name]]$raw
    do.call(rbind, lapply(seq_along(raw), function(b) {
      data.frame(dataset = name, split = b, method = rownames(raw[[b]]),
        raw[[b]], seconds = res_fam[[name]]$seconds[b, ], row.names = NULL)
    }))
  }))
  write.csv(summary_tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
  write.csv(raw_tab, file.path(out_dir, "raw.csv"), row.names = FALSE)

  ## Datasets in case-insensitive alphabetical order, as in the old figures.
  res_plot <- res_fam[order(tolower(names(res_fam)))]
  plot_real_results(res_plot,
    file = file.path(out_dir, paste0(
      if (fam == "gaussian") "linear" else "binomial",
      "_true_data_boxplots.pdf")),
    methods = plot_methods_real, ncol = 5, panel_width = 7.5,
    panel_height = 5, cex = 0.85, group_after = c(3, 6, 8, 9)
  )
}
message("written to ", normalizePath(out_root))
