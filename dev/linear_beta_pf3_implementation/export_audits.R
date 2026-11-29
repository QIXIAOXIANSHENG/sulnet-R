## Discovery refinement and direct old/new calibration checks on paired seeds.
source("dev/linear_beta_pf3_implementation/compare_pf3.R")
refinement <- do.call(rbind, lapply(1:3, function(i) {
  a <- readRDS(file.path(OUT, "pilot", paste0("rep_", 160000L + i, ".rds")))
  b <- readRDS(file.path(OUT, "refinement", paste0("rep_", 160000L + i, ".rds")))
  do.call(rbind, lapply(names(FIT), function(m) {
    data.frame(seed = a$seed, method = m,
      CV_change = b$fits[[m]]$selected_table$CV - a$fits[[m]]$selected_table$CV,
      population_MSE_change = b$fits[[m]]$selected_table$population_MSE - a$fits[[m]]$selected_table$population_MSE,
      coefficient_max_change = max(abs(b$fits[[m]]$selected_coef - a$fits[[m]]$selected_coef)),
      FP_change = b$fits[[m]]$selected_table$FP - a$fits[[m]]$selected_table$FP,
      same_oracle_event = b$comparisons[[m]]$unilasso$event == a$comparisons[[m]]$unilasso$event,
      oracle_CV_change = b$comparisons[[m]]$unilasso$chosen$CV - a$comparisons[[m]]$unilasso$chosen$CV)
  }))
}))
write.csv(refinement, file.path(OUT, "refinement_audit.csv"), row.names = FALSE)
stopifnot(max(abs(refinement$CV_change)) < 1e-7, all(refinement$same_oracle_event))
calibration <- do.call(rbind, lapply(1:50, function(i) {
  a <- readRDS(file.path(ARCHIVE, "results", "screen_n500_noise025", sprintf("rep_%03d.rds", i)))
  b <- readRDS(file.path(OUT, "pilot", paste0("rep_", 160000L + i, ".rds")))
  ## The archived refined rule was used only on the first discovery dataset.
  ## Old discovery runs used a coarser grid; report this as a limitation.
  old <- a$suni$table[which.min(a$suni$table$CV), ]
  do.call(rbind, list(
    data.frame(seed = b$seed, calibration = "old_no_SD_ratio_coarse_grid",
      CV = old$CV, FP = old$FP, exact = old$exact, event = a$comparisons$unilasso$event),
    data.frame(seed = b$seed, calibration = "corrected_SD_ratio_refined_grid",
      CV = b$fits$corrected$selected_table$CV, FP = b$fits$corrected$selected_table$FP,
      exact = b$fits$corrected$selected_table$exact, event = b$comparisons$corrected$unilasso$event)))
}))
write.csv(calibration, file.path(OUT, "calibration_context.csv"), row.names = FALSE)
## Complete dimensionless grids; each replicate saves its exact absolute grids.
grids <- list(frozen = rule, refinement = dense_rule)
relative <- do.call(rbind, lapply(names(grids), function(nm) {
  a <- grids[[nm]]
  data.frame(grid = nm, axis = c(rep("zeta/zmax", length(a$zrel)), rep("tau/tmax", length(a$trel))),
    value = c(a$zrel, a$trel))
}))
write.csv(relative, file.path(OUT, "relative_grid_values.csv"), row.names = FALSE)
print(refinement, row.names = FALSE)
print(aggregate(cbind(CV, FP, exact, event) ~ calibration, calibration, mean), row.names = FALSE)
