source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
config <- readRDS(file.path(SCALE_OUT, "frozen_design.rds"))
tab <- do.call(rbind, lapply(config$confirmation_seeds, function(seed) {
  r <- readRDS(file.path(SCALE_OUT, "confirmation", paste0("rep_", seed, ".rds")))
  f <- r$policy$adaptive
  data.frame(seed = seed, index = f$index, path_length = length(f$grid),
             strongest = f$index == 1L, weakest = f$index == length(f$grid))
}))
write.csv(tab, file.path(SCALE_OUT, "summary", "adaptive_path_boundaries.csv"), row.names = FALSE)
print(colSums(tab[c("strongest", "weakest")]))
