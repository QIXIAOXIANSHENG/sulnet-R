## Collect the task files of one study into results/<study>_rows.csv.gz,
## results/<study>_warnings.csv and results/<study>_priors.rds.
##   Rscript collect_prior.R <study>
args <- commandArgs(trailingOnly = TRUE)
study <- args[1L]
HERE <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
files <- list.files(file.path(HERE, "results", study), pattern = "[.]rds$", full.names = TRUE)
message(length(files), " task files")
rows <- list()
warns <- list()
priors <- list()
for (f in files) {
  r <- readRDS(f)
  rows[[f]] <- cbind(id = r$id, rep = r$rep, r$rows, node = r$node,
    seconds_total = r$seconds_total)
  if (length(r$warnings)) {
    warns[[f]] <- do.call(rbind, lapply(names(r$warnings), function(v)
      data.frame(id = r$id, rep = r$rep, method = v, warning = r$warnings[[v]])))
  }
  priors[[paste(r$id, r$rep)]] <- list(id = r$id, rep = r$rep, priors = r$priors,
    beta = r$beta, keep = r$keep)
}
cols <- unique(unlist(lapply(rows, names)))
rows <- do.call(rbind, lapply(rows, function(d) {
  for (m in setdiff(cols, names(d))) d[[m]] <- NA
  d[cols]
}))
rownames(rows) <- NULL
out <- file.path(HERE, "results")
write.csv(rows, gzfile(file.path(out, paste0(study, "_rows.csv.gz"))), row.names = FALSE)
w <- if (length(warns)) do.call(rbind, warns) else
  data.frame(id = character(), rep = integer(), method = character(), warning = character())
rownames(w) <- NULL
write.csv(w, file.path(out, paste0(study, "_warnings.csv")), row.names = FALSE)
saveRDS(priors, file.path(out, paste0(study, "_priors.rds")))
message(nrow(rows), " rows; ", sum(!is.na(rows$error)), " failed fits; ", nrow(w), " warnings")
if (any(!is.na(rows$error))) print(unique(rows[!is.na(rows$error), c("id", "method", "error")]))
