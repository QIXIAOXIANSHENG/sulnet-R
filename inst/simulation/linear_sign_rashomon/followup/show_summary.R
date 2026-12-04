## Print the follow-up summary tables: Rscript show_summary.R <summary.rds> [table names]
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(args[1L])
nms <- if (length(args) > 1L) args[-1L] else names(x)
options(width = 260)
for (n in nms) {
  cat("\n####", n, "\n")
  d <- x[[n]]
  num <- vapply(d, is.numeric, TRUE)
  d[num] <- lapply(d[num], round, 3)
  print(d, row.names = FALSE)
}
