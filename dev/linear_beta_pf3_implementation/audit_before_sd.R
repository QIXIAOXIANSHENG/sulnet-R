## Post-hoc endpoint sensitivity; does not replace the frozen primary results.
## Rscript dev/linear_beta_pf3_implementation/audit_before_sd.R
for (expr in parse("dev/linear_beta_pf3_implementation/compare_before_sd.R")) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      identical(expr[[2L]], as.name("args"))) break
  eval(expr, envir = .GlobalEnv)
}
config <- readRDS(file.path(ROOT, "results", "frozen_comparison.rds"))
stopifnot(identical(tools::md5sum(names(config$files)), config$files))
folder <- file.path(OUT, "weak_endpoint")
dir.create(folder, showWarnings = FALSE)
extension <- list(zrel = c(logseq(min(rule$zrel), min(rule$zrel)*1e-4, 13L), 0),
                  trel = rule$trel)
for (seed in 920001:920500) {
  b <- readRDS(file.path(OUT, "before", paste0("rep_", seed, ".rds")))
  a <- readRDS(file.path(ROOT, "results", "confirmation", paste0("rep_", seed, ".rds")))
  stopifnot(identical(b$foldid, a$foldid), identical(b$seed, a$seed))
  f <- b$fit
  if (f$selected_table$zeta > min(f$grid$zeta)*(1+1e-10)) next
  target <- file.path(folder, paste0("rep_", seed, ".rds"))
  if (file.exists(target)) next
  d <- draw_data(seed, -.3, 500L, 20L, .25)
  audit <- fit_cv(d, "before", extension)
  original <- f$selected_table
  better <- audit$selected_table$CV < original$CV
  chosen <- if (better) audit$selected_table else original
  coef <- if (better) audit$selected_coef else f$selected_coef
  record <- data.frame(seed = seed, original_CV = original$CV,
    audited_CV = chosen$CV, CV_change = chosen$CV-original$CV,
    original_population_MSE = original$population_MSE,
    audited_population_MSE = chosen$population_MSE,
    population_MSE_change = chosen$population_MSE-original$population_MSE,
    FP_change = chosen$FP-original$FP, H_change = chosen$H-original$H,
    exact_change = as.integer(chosen$exact)-as.integer(original$exact),
    coefficient_max_change = max(abs(coef-f$selected_coef)))
  saveRDS(record, target)
  cat("Endpoint audit", seed, "\n"); flush.console()
}
tab <- do.call(rbind, lapply(list.files(folder, pattern = "[.]rds$", full.names = TRUE), readRDS))
write.csv(tab, file.path(folder, "summary.csv"), row.names = FALSE)
paired <- read.csv(file.path(OUT, "paired_differences.csv"))
paired <- paired[paired$comparison == "after_minus_before", ]
current <- read.csv(file.path(ROOT, "results", "confirmation_weak_endpoint", "summary.csv"))
current <- current[current$method == "corrected", ]
for (metric in c("CV", "population_MSE", "FP", "H", "exact")) {
  changes <- paste0(metric, "_change")
  paired[match(tab$seed, paired$seed), metric] <-
    paired[match(tab$seed, paired$seed), metric] - tab[[changes]]
  paired[match(current$seed, paired$seed), metric] <-
    paired[match(current$seed, paired$seed), metric] + current[[changes]]
}
sensitivity <- do.call(rbind, lapply(c("CV", "population_MSE", "FP", "H", "exact"), function(metric) {
  x <- paired[[metric]]; se <- sd(x)/sqrt(length(x)); margin <- qt(.975, length(x)-1L)*se
  data.frame(metric = metric, mean_difference = mean(x), MC_SE = se,
             lower95 = mean(x)-margin, upper95 = mean(x)+margin)
}))
write.csv(sensitivity, file.path(folder, "paired_sensitivity.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
print(sensitivity, row.names = FALSE)
cat("All 500 seeds/folds matched; frozen fitting-file hashes unchanged.\n")
