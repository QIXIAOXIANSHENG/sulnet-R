## Expected seconds per (dataset, method) for ordering the tasks of
## run_real_data.R (longest first), from the results saved so far: the mean
## fitting time of the finished splits, or for a (dataset, method) without a
## finished split the age of its oldest claim (a lower bound). Writes
## prepared/task_seconds.csv. Run from the study root:
##   Rscript inst/true_data_argon/task_seconds.R [rep_dir]

args <- commandArgs(trailingOnly = TRUE)
rep_dir <- if (length(args)) args[1] else "results/reps"
files <- list.files(rep_dir, pattern = "\\.rds$", recursive = TRUE)
locks <- list.files(rep_dir, pattern = "\\.rds\\.lock$", recursive = TRUE,
  include.dirs = TRUE)
key <- function(rel) {
  parts <- strsplit(rel, "/", fixed = TRUE)
  data.frame(
    family = vapply(parts, `[`, "", 1L), id = vapply(parts, `[`, "", 2L),
    method = sub("^s[0-9]+_(.*)\\.rds(\\.lock)?$", "\\1",
      vapply(parts, `[`, "", 3L))
  )
}
done <- key(files)
## at most 5 timed splits per pair
pair <- paste(done$family, done$id, done$method)
use <- ave(seq_along(pair), pair, FUN = seq_along) <= 5L
done <- done[use, ]
done$seconds <- vapply(file.path(rep_dir, files[use]),
  function(f) readRDS(f)$seconds, 0)
tab <- aggregate(seconds ~ family + id + method, data = done, FUN = mean)
if (length(locks)) {
  run <- key(locks)
  run$seconds <- as.numeric(difftime(Sys.time(),
    file.mtime(file.path(rep_dir, locks)), units = "secs"))
  run <- aggregate(seconds ~ family + id + method, data = run, FUN = max)
  new <- !paste(run$family, run$id, run$method) %in%
    paste(tab$family, tab$id, tab$method)
  tab <- rbind(tab, run[new, ])
}
tab <- tab[order(-tab$seconds), ]
write.csv(tab, file.path("prepared", "task_seconds.csv"), row.names = FALSE)
print(head(tab, 40), row.names = FALSE)
message(nrow(tab), " (dataset, method) pairs; total over 100 splits ",
  round(sum(tab$seconds) * 100 / 3600), " slot-hours")
