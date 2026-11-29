## CV-only sensitivity beyond the primary prior-magnitude search range.
source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1L] else "pilot"
lo <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
hi <- if (length(args) >= 3L) as.integer(args[3L]) else if (stage == "pilot") 50L else 200L
seed0 <- if (stage == "pilot") 180000L else 930000L
folder <- file.path(SCALE_OUT, paste0(stage, "_scale_boundary"))
dir.create(folder, showWarnings = FALSE)
for (i in lo:hi) {
  seed <- seed0+i
  original_file <- file.path(SCALE_OUT, stage, paste0("rep_", seed, ".rds"))
  target <- file.path(folder, paste0("rep_", seed, ".rds"))
  if (!file.exists(original_file) || file.exists(target)) next
  r <- readRDS(original_file); p <- r$policy; config <- r$config
  ids <- unlist(p$selections[grepl("tune_beta|tune_both", names(p$selections))])
  if (!any(vapply(p$fits[ids], `[[`, 0.0, "scale") == max(config$scales))) next
  d <- draw_data(seed, -.3, config$n, config$p, .25)
  cases <- expand.grid(scale = c(4096, 16384), relative_confidence = config$relative_confidence,
                       mode = c("current", "proposed"), stringsAsFactors = FALSE)
  fits <- lapply(seq_len(nrow(cases)), function(j) {
    q <- cases[j, ]
    cv_configuration(d$x, d$y, d$foldid, config$signs, q$scale,
                      q$relative_confidence, q$mode, config)
  })
  cases$CV <- vapply(fits, `[[`, 0.0, "CV")
  cases <- rbind(p$configurations, cases); fits <- c(p$fits, fits)
  selections <- p$selections
  for (mode in c("current", "proposed")) {
    for (label in c("tune_beta", "tune_both")) {
      use <- cases$mode == mode & (label == "tune_both" | cases$relative_confidence == 1)
      ids <- which(use)
      selections[[paste(mode, label, sep = "_")]] <- ids[which.min(cases$CV[ids])]
    }
  }
  saveRDS(list(seed = seed, fits = fits, configurations = cases, selections = selections), target)
  cat("Scale endpoint", stage, seed, "\n"); flush.console()
}
files <- list.files(folder, pattern = "[.]rds$", full.names = TRUE)
if (length(files)) {
  tab <- do.call(rbind, lapply(files, function(file) {
    a <- readRDS(file)
    b <- readRDS(file.path(SCALE_OUT, stage, basename(file)))$policy
    do.call(rbind, lapply(names(a$selections)[grepl("tune_beta|tune_both", names(a$selections))], function(m) {
      f <- a$fits[[a$selections[[m]]]]; g <- b$fits[[b$selections[[m]]]]
      data.frame(seed = a$seed, method = m, original_CV = g$CV, audited_CV = f$CV,
        CV_change = f$CV-g$CV, coefficient_max_change = max(abs(f$coef-g$coef)),
        scale_before = g$scale, scale_after = f$scale,
        confidence_before = g$relative_confidence, confidence_after = f$relative_confidence)
    }))
  }))
  target <- if (length(args) < 2L) "summary.csv" else sprintf("summary_%d_%d.csv", lo, hi)
  write.csv(tab, file.path(folder, target), row.names = FALSE)
  print(aggregate(cbind(CV_change, coefficient_max_change) ~ method, tab, mean))
}
