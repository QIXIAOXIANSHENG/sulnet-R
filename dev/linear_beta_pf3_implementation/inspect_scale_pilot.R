## Inspect CV and numerical refinement only, without opening coefficient truth.
root <- file.path("dev", "linear_beta_pf3_implementation", "scale_results")
files <- list.files(file.path(root, "pilot"), pattern = "[.]rds$", full.names = TRUE)
records <- lapply(files, readRDS)
selected <- do.call(rbind, lapply(records, function(r) {
  p <- r$policy
  do.call(rbind, lapply(names(p$selections), function(m) {
    f <- p$fits[[p$selections[[m]]]]
    data.frame(seed = r$seed, method = m, CV = f$CV, scale = f$scale,
               relative_confidence = f$relative_confidence,
               zeta = f$selected$zeta, tau = f$selected$tau)
  }))
}))
write.csv(selected, file.path(root, "pilot_CV_selections.csv"), row.names = FALSE)
cat("Completed pilot datasets:", length(records), "\n")
print(aggregate(CV ~ method, selected, mean), row.names = FALSE)
tuned <- selected[grepl("tune_both", selected$method), ]
print(as.data.frame(table(tuned$method, tuned$scale)))
print(as.data.frame(table(tuned$method, tuned$relative_confidence)))
boundaries <- do.call(rbind, lapply(records, function(r) {
  do.call(rbind, lapply(c("current", "proposed"), function(m) {
    tab <- r$policy$configurations
    tab <- tab[tab$mode == m, ]
    best <- tab[which.min(tab$CV), ]
    data.frame(seed = r$seed, mode = m, scale_boundary = best$scale == max(tab$scale),
      gain_over_next_scale = min(tab$CV[tab$scale == sort(unique(tab$scale), decreasing = TRUE)[2L]])-best$CV)
  }))
}))
write.csv(boundaries, file.path(root, "pilot_scale_boundaries.csv"), row.names = FALSE)
cat("High scale boundary counts and largest CV gains over the next scale:\n")
print(aggregate(scale_boundary ~ mode, boundaries, sum))
print(aggregate(gain_over_next_scale ~ mode, boundaries[boundaries$scale_boundary, ], max))
refinements <- list.files(file.path(root, "refinement"), pattern = "[.]rds$", full.names = TRUE)
if (length(refinements)) {
  checks <- do.call(rbind, lapply(refinements, function(file) {
    refined <- readRDS(file); coarse_file <- file.path(root, "pilot", basename(file))
    if (!file.exists(coarse_file)) return(NULL)
    coarse <- readRDS(coarse_file)
    do.call(rbind, lapply(names(coarse$policy$selections), function(m) {
      a <- refined$policy$fits[[refined$policy$selections[[m]]]]
      b <- coarse$policy$fits[[coarse$policy$selections[[m]]]]
      data.frame(seed = coarse$seed, method = m, CV_change = a$CV-b$CV,
        coefficient_max_change = max(abs(a$coef-b$coef)), scale_before = b$scale,
        scale_after = a$scale, confidence_before = b$relative_confidence,
        confidence_after = a$relative_confidence)
    }))
  }))
  write.csv(checks, file.path(root, "refinement_checks.csv"), row.names = FALSE)
  cat("Refinement checks (absolute maxima):\n")
  print(aggregate(cbind(CV_change = abs(CV_change), coefficient_max_change) ~ method, checks, max))
}
