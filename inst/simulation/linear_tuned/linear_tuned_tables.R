## Summaries and tables of the linear simulation in inst/simulation/linear_tuned.
##
## Usage, from the package root:
##   Rscript inst/simulation/linear_tuned/linear_tuned_tables.R [out_dir]
## For every model with saved replicates in <out_dir>/reps it writes
## <out_dir>/res_model<k>.rds:
##   mean, se   methods x criteria matrices (se = sd / sqrt(n))
##   table      the same as "mean (se)" strings
##   n          finished (non-NA) replicates per method
##   raw        B x methods x criteria array
##   tuning     per method, the B x k matrix of selected tuning parameters
##   warnings   per replicate, the warnings of the fits
##   reps, seconds, method_seconds (B x methods), node
##   prior_settings  the prior.control settings of the suni2D_lasso and
##                   suni2D_enet rows (see below)
##   prior_variants  list(mean, se, raw, tuning, seconds) of every setting in
##                   <out_dir>/reps_prior: settings x criteria, B x settings x
##                   criteria, per setting the B x k tuning matrix, B x settings
## and then <out_dir>/linear_tuned_tables.pdf with one table per model.
##
## The suni2D_lasso and suni2D_enet rows: when <out_dir>/reps_prior holds the
## fits of linear_tuned_priors.R (sulnet 0.5.2, prior.anchor = "max", several
## prior.control settings), each row is replaced, per model, by the setting
## with the smallest mean rpe among its prior's settings (exact ties go to
## the default prior.control, PRIOR_DEFAULT), and the two settings are
## printed below the table. Without reps_prior the rows of
## <out_dir>/reps are used (sulnet 0.5.1, prior.anchor = "none").
## Needs the gridExtra and gtable packages.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[1L] else "inst/simulation/linear_tuned"
sim_dir <- "inst/simulation"
source(file.path(sim_dir, "table_simulation.R"))
criteria_names <- c("sse", "rpe", "support", "sign", "tpr", "fpr")
rep_dir <- file.path(out_dir, "reps")
prior_dir <- file.path(out_dir, "reps_prior")
PRIOR_ROWS <- c(suni2D_lasso = "lasso", suni2D_enet = "enet")
## the default prior.control of each prior: zero = "univariate",
## s = "lambda.min", enet lambda2 = 0.01
PRIOR_DEFAULT <- c(lasso = "lasso_uni_min", enet = "enet0.01_uni_min")

## "enet0.1_exc_min" -> the prior.control call it stands for
describe_setting <- function(v) {
  part <- strsplit(v, "_", fixed = TRUE)[[1]]
  zero <- c(uni = "univariate", exc = "exclude")[[part[2]]]
  s <- paste0("lambda.", part[3])
  l2 <- sub("^enet", "", part[1])
  sprintf("prior.control = list(%szero = \"%s\", s = \"%s\")",
    if (startsWith(part[1], "enet")) paste0("lambda2 = ", l2, ", ") else "",
    zero, s)
}

## The fits of reps_prior for model k and replicates seeds: NULL when there
## are none; an error when some setting misses a replicate.
read_prior_settings <- function(k, seeds) {
  files <- list.files(prior_dir, pattern = sprintf("^m%d_b[0-9]+_.*[.]rds$", k))
  if (!length(files)) return(NULL)
  b <- as.integer(sub("^m[0-9]+_b([0-9]+)_.*", "\\1", files))
  v <- sub("^m[0-9]+_b[0-9]+_(.*)[.]rds$", "\\1", files)
  settings <- sort(unique(v))
  missing <- vapply(settings, function(s) length(setdiff(seeds, b[v == s])), 0L)
  if (any(missing > 0L)) {
    stop("model ", k, ": settings without every replicate in ", prior_dir, ": ",
      paste(sprintf("%s (%d missing)", settings, missing)[missing > 0L], collapse = ", "))
  }
  saved <- lapply(setNames(settings, settings), function(s) {
    lapply(seeds, function(bb) readRDS(file.path(prior_dir,
      sprintf("m%d_b%03d_%s.rds", k, bb, s))))
  })
  if (!all(unlist(lapply(saved, function(x) vapply(x, `[[`, "", "anchor"))) == "max")) {
    stop("model ", k, ": the fits in ", prior_dir, " should all use prior.anchor = \"max\"")
  }
  raw <- simplify2array(lapply(saved, function(x) t(vapply(x, `[[`, double(6), "crit"))))
  dimnames(raw) <- list(NULL, criteria_names, settings)
  raw <- aperm(raw, c(1, 3, 2))  # B x settings x criteria
  list(raw = raw,
    mean = apply(raw, c(2, 3), mean), se = apply(raw, c(2, 3), sd) / sqrt(length(seeds)),
    tuning = lapply(saved, function(x) do.call(rbind, lapply(x, `[[`, "tuning"))),
    warnings = lapply(saved, function(x) lapply(x, `[[`, "warnings")),
    seconds = do.call(cbind, lapply(saved, function(x) vapply(x, `[[`, 0, "seconds"))))
}

files_all <- list.files(rep_dir, pattern = "^m[0-9]+_b[0-9]+[.]rds$")
models <- sort(unique(as.integer(sub("^m([0-9]+)_.*", "\\1", files_all))))
footnotes <- list()
for (k in models) {
  files <- list.files(rep_dir, pattern = sprintf("^m%d_b[0-9]+[.]rds$", k),
    full.names = TRUE)
  seeds <- as.integer(sub(".*_b([0-9]+)[.]rds$", "\\1", files))
  files <- files[order(seeds)]
  seeds <- sort(seeds)
  saved <- lapply(files, readRDS)
  methods <- rownames(saved[[1]]$crit)
  raw <- simplify2array(lapply(saved, `[[`, "crit"))  # M x 6 x B
  raw <- aperm(raw, c(3, 1, 2))
  dimnames(raw) <- list(NULL, methods, criteria_names)
  tuning <- lapply(setNames(methods, methods), function(m) {
    do.call(rbind, lapply(saved, function(s) s$tuning[[m]]))
  })
  warnings <- lapply(saved, `[[`, "warnings")
  method_seconds <- do.call(rbind, lapply(saved, `[[`, "method_seconds"))
  seconds <- vapply(saved, `[[`, 0, "seconds")

  ## lasso and enet rows: the best prior.control setting by mean rpe
  pv <- read_prior_settings(k, seeds)
  prior_settings <- character(0)
  if (!is.null(pv)) {
    settings <- dimnames(pv$raw)[[2]]
    for (row in names(PRIOR_ROWS)) {
      prior <- PRIOR_ROWS[[row]]
      cand <- settings[sub("[0-9.]*_.*", "", settings) == prior]
      ## default first, so that which.min gives it an exact tie
      cand <- c(intersect(PRIOR_DEFAULT[[prior]], cand),
        setdiff(cand, PRIOR_DEFAULT[[prior]]))
      best <- cand[which.min(pv$mean[cand, "rpe"])]
      prior_settings[row] <- best
      raw[, row, ] <- pv$raw[, best, ]
      tuning[[row]] <- pv$tuning[[best]]
      seconds <- as.numeric(seconds - method_seconds[, row] + pv$seconds[, best])
      method_seconds[, row] <- pv$seconds[, best]
      prefix <- paste0(row, ": ")
      warnings <- Map(function(w, new) {
        c(w[!startsWith(w, prefix)], if (length(new)) paste0(prefix, new))
      }, warnings, pv$warnings[[best]])
    }
    footnotes[[paste("Model", k)]] <- vapply(names(prior_settings), function(row) {
      sprintf("%s: %s", row, describe_setting(prior_settings[[row]]))
    }, "")
  }

  n_ok <- apply(!is.na(raw[, , "sse", drop = FALSE]), 2, sum)
  avg <- apply(raw, c(2, 3), mean, na.rm = TRUE)
  se <- apply(raw, c(2, 3), sd, na.rm = TRUE) / sqrt(n_ok)
  table <- noquote(matrix(sprintf("%.4f (%.4f)", avg, se),
    nrow = nrow(avg), dimnames = dimnames(avg)
  ))
  saveRDS(list(mean = avg, se = se, table = table, n = n_ok, raw = raw,
    tuning = tuning, warnings = warnings,
    reps = seeds, seconds = seconds, method_seconds = method_seconds,
    node = vapply(saved, `[[`, "", "node"),
    prior_settings = if (length(prior_settings)) prior_settings,
    prior_variants = pv[c("mean", "se", "raw", "tuning", "seconds")]),
    file.path(out_dir, sprintf("res_model%d.rds", k)))
  message("model ", k, " (", length(files), " replicates)",
    if (length(prior_settings)) paste0("; ", paste(names(prior_settings),
      unlist(prior_settings), sep = " = ", collapse = ", ")))
}

write_sim_tables(read_sim_results(out_dir),
  file = file.path(out_dir, "linear_tuned_tables.pdf"), per_page = 2,
  main = "Linear simulations: suni2D priors vs uniLasso, adaptive lassos, asymLASSO and lasso",
  note = c(paste("Mean (standard error) over replicates at the CV minimum.",
    "suni2D: zeta_tau, standardize = FALSE, beta = NULL (uni), lasso, ridge, enet."),
    if (length(footnotes)) paste("Lasso and enet priors: sulnet 0.5.2, prior.anchor = \"max\";",
      "prior.control (smallest mean rpe of 4 lasso / 12 enet settings) below each table.")),
  footnotes = footnotes,
  captions = c(
    "Model 1" = "Huang, AR(1) rho = 0.5; n = 100, p = 200, 15 nonzero; sigma = 1.5",
    "Model 2" = "Huang, AR(1) rho = 0.95; n = 100, p = 200, 15 nonzero; sigma = 1.5",
    "Model 3" = "Huang, 3 groups of 5 near-collinear signals; n = 100, p = 200; sigma = 1.5",
    "Model 4" = "uniLasso, equicorrelated rho = 0.5; n = 300, p = 1000, 30 nonzero ~ U(0, 1); sigma = 0.1",
    "Model 5" = "uniLasso home court, AR(1) rho = 0.8; n = 100, p = 30, 20% nonzero; SNR = 1",
    "Model 6" = "Sign conflict: 3 blocks of 4 (rho = 0.5), (1, 1, 1, -1); n = 200, p = 500; SNR = 3",
    "Model 7" = "Sign conflict: blocks of 10 (rho = 0.5), (1, 1, 1, -1) in 3 blocks; n = 400, p = 1000; SNR = 3",
    "Model 8" = "Sign conflict: blocks of 10 (rho = 0.7), (1, 1, 1, -1.5) in 3 blocks; n = 400, p = 1000; SNR = 3",
    "Model 9" = "Sign conflict: blocks of 10 (rho = 0.8), (2, 2, -2) in 3 blocks; n = 400, p = 1000; SNR = 3",
    "Model 10" = "Sign conflict: AR(1) rho = 0.8, (1, 1, 1, -1.5) at 3 places; n = 400, p = 1000; SNR = 3"
  )
)
message("wrote ", file.path(out_dir, "linear_tuned_tables.pdf"))
