## List the (family, dataset, split, method) tasks without a result, and
## whether each is claimed. Run from the study root:
##   Rscript inst/true_data_argon/list_missing.R [rep_dir] [nsplit]
args <- commandArgs(trailingOnly = TRUE)
rep_dir <- if (length(args)) args[1] else "results/reps"
nsplit <- if (length(args) >= 2) as.integer(args[2]) else 100L
source("inst/true_data_argon/real_data_lib.R")
index <- read.csv("prepared/datasets.csv", stringsAsFactors = FALSE)
done <- list.files(rep_dir, pattern = "[.]rds$", recursive = TRUE)
miss <- list()
for (i in seq_len(nrow(index))) {
  fam <- index$family[i]
  for (m in method_names_real[[fam]]) {
    rel <- file.path(fam, index$id[i], sprintf("s%03d_%s.rds", seq_len(nsplit), m))
    rel <- rel[!rel %in% done]
    if (length(rel)) {
      miss[[length(miss) + 1L]] <- data.frame(task = rel,
        claimed = dir.exists(file.path(rep_dir, paste0(rel, ".lock"))))
    }
  }
}
miss <- do.call(rbind, miss)
cat(length(done), "results;", if (is.null(miss)) 0 else nrow(miss), "missing\n")
if (!is.null(miss)) {
  print(table(dataset_method = sub("/s[0-9]+_", " ", sub("[.]rds$", "", miss$task)),
    claimed = miss$claimed))
}
