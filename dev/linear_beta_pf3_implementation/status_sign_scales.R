## Lightweight progress check: no population risks or coefficient truth.
root <- file.path("dev", "linear_beta_pf3_implementation", "scale_results")
for (stage in c("pilot", "refinement", "pilot_scale_boundary", "confirmation", "confirmation_scale_boundary")) {
  files <- list.files(file.path(root, stage), pattern = "[.]rds$", full.names = TRUE)
  records <- lapply(files, readRDS)
  cat(stage, length(records), "valid RDS files\n")
  if (stage == "confirmation" && length(records)) {
    cat("Warnings:", sum(vapply(records, function(r) length(r$warnings), 1L)), "\n")
    cat("Mean replicate seconds:", mean(vapply(records, `[[`, 0.0, "seconds")), "\n")
  }
}
