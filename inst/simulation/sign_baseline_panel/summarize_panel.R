## Collect the baseline-panel task files into compact tables.
##   Rscript summarize_panel.R <study> [ncores]
## Writes results/<study>_rows.csv.gz (one row per task x selection),
## results/<study>_cuts.csv.gz (each baseline's CV minimum and SE per task)
## and results/<study>_checks.csv (reproduction checks against the original
## archives). For semisynth22 the test scores are also checked against the
## original run (results/sim_reps of inst/sign_prior_data/simulation); for
## observed, the CV-minimum scores against the original raw.csv.
args <- commandArgs(trailingOnly = TRUE)
study <- args[1L]
ncores <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
ROOT <- Sys.getenv("SULNET_ROOT", path.expand("~/sulnet"))
dir <- file.path(HERE, "results", study)
files <- list.files(dir, pattern = "[.]rds$", full.names = TRUE)
message(length(files), " task files")
read_one <- function(f) {
  r <- readRDS(f)
  key <- switch(study,
    rashomon = data.frame(id = r$id, rep = r$rep, kind = r$kind),
    robust = data.frame(id = r$id, rep = r$rep),
    semisynth22 = data.frame(id = r$id, rep = r$rep),
    observed = data.frame(family = r$family, id = r$id, split = r$split))
  rows <- cbind(key[rep(1L, nrow(r$rows)), , drop = FALSE], r$rows, row.names = NULL)
  cuts <- cbind(key[rep(1L, nrow(r$cuts)), , drop = FALSE], r$cuts, row.names = NULL)
  if (study == "robust") rows$best_ref <- r$best_ref
  chk <- if (!is.null(r$check)) cbind(key, t(r$check[order(names(r$check))]), row.names = NULL)
  if (study == "robust" && !is.null(chk)) {
    chk <- cbind(key, max_rpe_diff = max(r$check[!grepl("_cvm$", names(r$check))]),
      max_cvm_diff = max(r$check[grepl("_cvm$", names(r$check))]))
  }
  extra <- if (study == "rashomon") cbind(key, t(r$matched)) else NULL
  list(rows = rows, cuts = cuts, chk = chk, extra = extra,
    coef = if (study == "observed") list(key = key, kept = r$kept, coef = r$coef))
}
parts <- if (ncores > 1L) parallel::mclapply(files, read_one, mc.cores = ncores) else lapply(files, read_one)
rows <- do.call(rbind, lapply(parts, `[[`, "rows"))
cuts <- do.call(rbind, lapply(parts, `[[`, "cuts"))
out <- file.path(HERE, "results")
write.csv(rows, gzfile(file.path(out, paste0(study, "_rows.csv.gz"))), row.names = FALSE)
write.csv(cuts, gzfile(file.path(out, paste0(study, "_cuts.csv.gz"))), row.names = FALSE)
if (!is.null(parts[[1L]]$chk)) {
  chk <- do.call(rbind, lapply(parts, `[[`, "chk"))
  write.csv(chk, file.path(out, paste0(study, "_checks.csv")), row.names = FALSE)
  num <- vapply(chk, is.numeric, TRUE) & !names(chk) %in% c("rep", "split")
  message("largest reproduction differences:")
  print(vapply(chk[num], max, 0, na.rm = TRUE))
}
if (study == "rashomon") {
  write.csv(do.call(rbind, lapply(parts, `[[`, "extra")),
    file.path(out, "rashomon_matched.csv"), row.names = FALSE)
}
if (study == "observed") {
  saveRDS(lapply(parts, `[[`, "coef"), file.path(out, "observed_coef.rds"))
  ## CV-minimum scores against the original benchmark
  raw <- read.csv(file.path(ROOT, "sign_data", "results", "raw.csv"), stringsAsFactors = FALSE)
  x <- rows[rows$rule == "min", ]
  x$loss <- ifelse(x$family == "gaussian", x$mse, x$misclass)
  m <- merge(x[, c("id", "split", "method", "loss", "support", "violations")],
    raw[, c("id", "split", "model", "error", "support", "violations")],
    by.x = c("id", "split", "method"), by.y = c("id", "split", "model"))
  message("observed CV-min vs original raw.csv: ", nrow(m), " pairs; max |loss diff| ",
    signif(max(abs(m$loss - m$error), na.rm = TRUE), 3), "; support mismatches ",
    sum(m$support.x != m$support.y, na.rm = TRUE), "; violation mismatches ",
    sum(m$violations.x != m$violations.y, na.rm = TRUE))
  ## 1-SE adalasso_uni against the original adalasso_uni_1se
  y <- rows[rows$rule == "1se" & rows$method == "adalasso_uni", ]
  m2 <- merge(y[, c("id", "split", "mse")], raw[raw$model == "adalasso_uni_1se", c("id", "split", "error")])
  message("observed adalasso_uni 1-SE vs original: ", nrow(m2), " pairs; max |diff| ",
    signif(max(abs(m2$mse - m2$error)), 3))
}
if (study == "semisynth22") {
  ## test scores against the original run (main + supplementary sign.penalty = "prior")
  old <- do.call(rbind, parallel::mclapply(list.files(file.path(ROOT, "sign_data", "results",
    c("sim_reps", "sim_reps_sp")), pattern = "[.]rds$", recursive = TRUE, full.names = TRUE),
    function(f) readRDS(f)$res, mc.cores = max(1L, ncores)))
  x <- rows
  x$model <- ifelse(x$rule == "min", x$method, paste0(x$method, "@1se"))
  x$model[x$model == "adalasso_uni@1se"] <- "adalasso_uni_1se"
  m <- merge(x[, c("id", "rep", "model", "err", "wrong", "correct", "fp")],
    old[, c("design", "rep", "model", "err", "wrong", "correct", "fp")],
    by.x = c("id", "rep", "model"), by.y = c("design", "rep", "model"))
  d <- abs(m$err.x - m$err.y)
  message("semisynth22 vs original run: ", nrow(m), " pairs; max |err diff| ", signif(max(d, na.rm = TRUE), 3),
    "; > 1e-8: ", sum(d > 1e-8, na.rm = TRUE), "; sign-count mismatches ",
    sum(m$wrong.x != m$wrong.y | m$correct.x != m$correct.y | m$fp.x != m$fp.y, na.rm = TRUE))
  bad <- m[!is.na(d) & d > 1e-8, ]
  if (nrow(bad)) print(head(bad[order(-abs(bad$err.x - bad$err.y)), ], 20))
  write.csv(data.frame(pairs = nrow(m), max_err_diff = max(d, na.rm = TRUE), n_gt_1e8 = sum(d > 1e-8, na.rm = TRUE),
    sign_mismatch = sum(m$wrong.x != m$wrong.y | m$correct.x != m$correct.y | m$fp.x != m$fp.y, na.rm = TRUE)),
    file.path(out, "semisynth22_vs_original.csv"), row.names = FALSE)
}
message("done")
