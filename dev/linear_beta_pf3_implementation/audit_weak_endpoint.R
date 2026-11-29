## Sensitivity at a weak-zeta CV boundary, separate from the frozen analysis.
## Rscript dev/linear_beta_pf3_implementation/audit_weak_endpoint.R pilot
## Rscript dev/linear_beta_pf3_implementation/audit_weak_endpoint.R confirmation 1 500
source("dev/linear_beta_pf3_implementation/compare_pf3.R")
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1L] else "pilot"
lo <- if (length(args) >= 2) as.integer(args[2L]) else 1L
hi <- if (length(args) >= 3) as.integer(args[3L]) else if (stage == "confirmation") 500L else 50L
seed0 <- if (stage == "confirmation") 920000L else 160000L
folder <- file.path(OUT, paste0(stage, "_weak_endpoint"))
dir.create(folder, showWarnings = FALSE)
extension <- list(zrel = c(logseq(min(rule$zrel), min(rule$zrel)*1e-4, 13L), 0), trel = rule$trel)
for (i in lo:hi) {
  seed <- seed0 + i
  file <- file.path(folder, paste0("rep_", seed, ".rds"))
  if (file.exists(file)) next
  r <- readRDS(file.path(OUT, stage, paste0("rep_", seed, ".rds")))
  boundary <- vapply(r$fits, function(f) f$selected_table$zeta <= min(f$grid$zeta)*(1+1e-10), FALSE)
  if (!any(boundary)) next
  d <- draw_data(seed, -.3, 500L, 20L, .25)
  records <- list()
  for (m in names(FIT)) {
    audit <- fit_cv(d, m, extension)
    original <- r$fits[[m]]$selected_table
    better <- audit$selected_table$CV < original$CV
    chosen <- if (better) audit$selected_table else original
    coef <- if (better) audit$selected_coef else r$fits[[m]]$selected_coef
    records[[m]] <- data.frame(seed = seed, method = m, originally_at_boundary = boundary[m],
      original_CV = original$CV, audited_CV = chosen$CV, CV_change = chosen$CV-original$CV,
      original_population_MSE = original$population_MSE, audited_population_MSE = chosen$population_MSE,
      population_MSE_change = chosen$population_MSE-original$population_MSE,
      FP_change = chosen$FP-original$FP, H_change = chosen$H-original$H,
      exact_change = as.integer(chosen$exact)-as.integer(original$exact),
      coefficient_max_change = max(abs(coef - r$fits[[m]]$selected_coef)))
  }
  saveRDS(do.call(rbind, records), file)
  cat("Endpoint audit", seed, "\n")
}
files <- list.files(folder, pattern = "[.]rds$", full.names = TRUE)
if (length(files)) {
  tab <- do.call(rbind, lapply(files, readRDS))
  ## Range jobs write unique summaries; an unrestricted run writes the final CSV.
  target <- if (length(args) < 2L) "summary.csv" else sprintf("summary_%d_%d.csv", lo, hi)
  write.csv(tab, file.path(folder, target), row.names = FALSE)
  print(aggregate(cbind(CV_change, population_MSE_change, FP_change, coefficient_max_change) ~ method, tab, mean))
}
