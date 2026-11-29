## Matched before/after SD-ratio comparison. Run in a fresh Rscript process.
## Loads the archived pre-correction installation, not the current installation.
## Rscript dev/linear_beta_pf3_implementation/compare_before_sd.R run 1 500
ROOT <- file.path("dev", "linear_beta_pf3_implementation")
ARCHIVE <- file.path(ROOT, "linear_rashomon_setting")
OLDLIB <- normalizePath(file.path(ARCHIVE, ".runtime", "library"))
.libPaths(c(OLDLIB, .libPaths()))
suppressPackageStartupMessages({library(sulnet, lib.loc = OLDLIB); library(glmnet)})
stopifnot(as.character(packageVersion("sulnet")) == "0.4.0")
OUT <- file.path(ROOT, "sd_ratio_results")
dir.create(OUT, showWarnings = FALSE)
EPS <- 1e-12
MAXIT <- 10000000L
glmnet::glmnet.control(fdev = 0, devmax = 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

import_functions <- function(file, names) {
  for (expr in parse(file)) {
    if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
        is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% names) {
      eval(expr, envir = .GlobalEnv)
    }
  }
}
import_functions(file.path(ARCHIVE, "rashomon.R"), c("draw_data", "slopes", "logseq", "cvstats", "metrics"))
import_functions(file.path(ROOT, "compare_pf3.R"), c("path_fit", "penalty_grid", "population_mse", "fit_cv"))
FIT <- list(before = sulnet::suni2D)
rule <- readRDS(file.path(ROOT, "results", "frozen_comparison.rds"))$rule

## Verify the loaded DLL really implements the old behavior.
d0 <- draw_data(160001L, -.3, 500L, 20L, .25)
probe <- path_fit(d0$x, d0$y, sign(d0$truth), list(zeta = c(1, .1, .01), tau = 0), "before")
m <- median(abs(cor(d0$x, d0$y)))
stopifnot(max(abs(probe$weights[1:2] - c(m, -m))) < 1e-12)

run_before <- function(i) {
  seed <- 920000L + i
  path <- file.path(OUT, "before", paste0("rep_", seed, ".rds"))
  if (file.exists(path)) return(invisible(NULL))
  d <- draw_data(seed, -.3, 500L, 20L, .25)
  after <- readRDS(file.path(ROOT, "results", "confirmation", paste0("rep_", seed, ".rds")))
  stopifnot(identical(d$foldid, after$foldid))
  warnings <- character(); start <- proc.time()[3L]
  f <- withCallingHandlers(fit_cv(d, "before"), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  if (i != 1L) { f$coef <- NULL; f$loss <- NULL }
  dir.create(dirname(path), showWarnings = FALSE)
  saveRDS(list(seed = seed, fold_seed = d$fold_seed, foldid = d$foldid, fit = f,
               warnings = warnings, seconds = proc.time()[3L]-start), path)
  cat(seed, "before CV", f$selected_table$CV, "after CV", after$fits$corrected$selected_table$CV, "\n")
  flush.console()
}
summarize <- function() {
  fs <- list.files(file.path(OUT, "before"), pattern = "[.]rds$", full.names = TRUE)
  stopifnot(length(fs) == 500L)
  before <- lapply(fs, readRDS)
  stopifnot(identical(vapply(before, `[[`, 1L, "seed"), 920001:920500))
  after <- lapply(before, function(b) readRDS(file.path(ROOT, "results", "confirmation", paste0("rep_", b$seed, ".rds"))))
  cols <- c("CV", "SE", "population_MSE", "TP", "FN", "FP", "SC", "WS", "TPR", "H", "exact")
  rows <- do.call(rbind, lapply(seq_along(before), function(i) {
    b <- before[[i]]; a <- after[[i]]
    values <- list(adalasso_uni = a$baselines$adalasso_uni$table,
                   before_SD_ratio = b$fit$selected_table,
                   after_SD_ratio = a$fits$corrected$selected_table,
                   after_SD_and_proposed_pf3 = a$fits$proposed$selected_table)
    do.call(rbind, lapply(names(values), function(m) cbind(seed = b$seed, method = m, values[[m]][, cols])))
  }))
  write.csv(rows, file.path(OUT, "replicate_metrics.csv"), row.names = FALSE)
  means <- do.call(rbind, lapply(unique(rows$method), function(m) {
    z <- rows[rows$method == m, cols]
    data.frame(method = m, n = nrow(z), as.list(colMeans(z)))
  }))
  write.csv(means, file.path(OUT, "mean_metrics.csv"), row.names = FALSE)
  pairs <- list(after_minus_before = c("after_SD_ratio", "before_SD_ratio"),
    before_minus_adalasso = c("before_SD_ratio", "adalasso_uni"),
    after_minus_adalasso = c("after_SD_ratio", "adalasso_uni"),
    proposed_minus_adalasso = c("after_SD_and_proposed_pf3", "adalasso_uni"))
  differences <- do.call(rbind, lapply(names(pairs), function(nm) {
    pair <- pairs[[nm]]
    a <- rows[rows$method == pair[1L], ]; b <- rows[rows$method == pair[2L], ]
    stopifnot(identical(a$seed, b$seed))
    z <- as.data.frame(lapply(cols, function(col) as.numeric(a[[col]]) - as.numeric(b[[col]])))
    names(z) <- cols
    cbind(comparison = nm, seed = a$seed, z)
  }))
  write.csv(differences, file.path(OUT, "paired_differences.csv"), row.names = FALSE)
  summary <- do.call(rbind, lapply(names(pairs), function(nm) {
    z <- differences[differences$comparison == nm, ]
    do.call(rbind, lapply(cols, function(col) {
      x <- z[[col]]; se <- sd(x)/sqrt(length(x)); margin <- qt(.975, length(x)-1)*se
      data.frame(comparison = nm, metric = col, mean_difference = mean(x), MC_SE = se,
        lower95 = mean(x)-margin, upper95 = mean(x)+margin,
        lower = sum(x < -1e-8), equal = sum(abs(x) <= 1e-8), higher = sum(x > 1e-8))
    }))
  }))
  write.csv(summary, file.path(OUT, "paired_summary.csv"), row.names = FALSE)
  diagnostic <- c(replicates = length(before), warnings = sum(vapply(before, function(b) length(b$warnings), 1L)),
    weak_zeta_selected = sum(vapply(before, function(b) b$fit$selected_table$zeta <= min(b$fit$grid$zeta)*(1+1e-10), FALSE)))
  write.csv(data.frame(check = names(diagnostic), value = diagnostic), file.path(OUT, "diagnostics.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
  old_hash <- readRDS(file.path(ARCHIVE, "results", "frozen_design.rds"))$source_hashes
  new_hash <- tools::md5sum(names(old_hash))
  write.csv(data.frame(file = names(old_hash), before = as.character(old_hash), after = as.character(new_hash),
                       changed = old_hash != new_hash), file.path(OUT, "source_comparison.csv"), row.names = FALSE)
  print(means, row.names = FALSE)
  print(summary[summary$metric %in% c("CV", "population_MSE", "FP", "exact"), ], row.names = FALSE)
  print(diagnostic)
}
args <- commandArgs(TRUE)
if (!length(args) || args[1L] == "run") {
  lo <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
  hi <- if (length(args) >= 3L) as.integer(args[3L]) else 500L
  for (i in lo:hi) run_before(i)
} else if (args[1L] == "summarize") summarize() else stop("Unknown mode")
