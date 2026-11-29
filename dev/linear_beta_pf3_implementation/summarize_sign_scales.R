## Evaluate already selected models. Truth enters only this reporting step.
source("dev/linear_beta_pf3_implementation/tune_sign_scales.R")
config <- readRDS(file.path(SCALE_OUT, "frozen_design.rds"))
stopifnot(identical(tools::md5sum(names(config$files)), config$files))
files <- file.path(SCALE_OUT, "confirmation", paste0("rep_", config$confirmation_seeds, ".rds"))
stopifnot(all(file.exists(files)))
records <- lapply(files, readRDS)
summary_dir <- file.path(SCALE_OUT, "summary")
dir.create(summary_dir, showWarnings = FALSE)
rows <- do.call(rbind, lapply(records, function(r) {
  d <- draw_data(r$seed, -.3, config$n, config$p, .25)
  stopifnot(identical(d$foldid, r$foldid), identical(r$config$files, config$files))
  p <- r$policy
  chosen <- c(list(adalasso_uni = p$adaptive),
              setNames(lapply(p$selections, function(i) p$fits[[i]]), names(p$selections)))
  do.call(rbind, lapply(names(chosen), function(m) {
    f <- chosen[[m]]
    data.frame(seed = r$seed, method = m, CV = f$CV, SE = f$SE,
      population_MSE = population_mse(f$coef, d), metrics(f$coef[-1L], d$truth),
      scale = if (m == "adalasso_uni") NA_real_ else f$scale,
      relative_confidence = if (m == "adalasso_uni") NA_real_ else f$relative_confidence,
      zeta = if (m == "adalasso_uni") f$lambda else f$selected$zeta,
      tau = if (m == "adalasso_uni") NA_real_ else f$selected$tau)
  }))
}))
write.csv(rows, file.path(summary_dir, "replicate_metrics.csv"), row.names = FALSE)
cols <- c("CV", "SE", "population_MSE", "TP", "FN", "FP", "SC", "WS", "TPR", "H", "exact")
means <- do.call(rbind, lapply(unique(rows$method), function(m) {
  x <- rows[rows$method == m, cols]
  data.frame(method = m, n = nrow(x), as.list(colMeans(x)))
}))
write.csv(means, file.path(summary_dir, "mean_metrics.csv"), row.names = FALSE)
comparisons <- list(
  proposed_minus_current_default = c("proposed_default", "current_default"),
  proposed_minus_current_tune_confidence = c("proposed_tune_confidence", "current_tune_confidence"),
  proposed_minus_current_tune_beta = c("proposed_tune_beta", "current_tune_beta"),
  proposed_minus_current_tune_both = c("proposed_tune_both", "current_tune_both"),
  current_confidence_minus_default = c("current_tune_confidence", "current_default"),
  proposed_confidence_minus_default = c("proposed_tune_confidence", "proposed_default"),
  current_beta_minus_default = c("current_tune_beta", "current_default"),
  proposed_beta_minus_default = c("proposed_tune_beta", "proposed_default"),
  current_both_minus_beta = c("current_tune_both", "current_tune_beta"),
  proposed_both_minus_beta = c("proposed_tune_both", "proposed_tune_beta"),
  current_both_minus_default = c("current_tune_both", "current_default"),
  proposed_both_minus_default = c("proposed_tune_both", "proposed_default"),
  current_both_minus_adalasso = c("current_tune_both", "adalasso_uni"),
  proposed_both_minus_adalasso = c("proposed_tune_both", "adalasso_uni"))
differences <- do.call(rbind, lapply(names(comparisons), function(nm) {
  pair <- comparisons[[nm]]
  a <- rows[rows$method == pair[1L], ]; b <- rows[rows$method == pair[2L], ]
  stopifnot(identical(a$seed, b$seed))
  z <- as.data.frame(lapply(cols, function(col) as.numeric(a[[col]])-as.numeric(b[[col]])))
  names(z) <- cols
  cbind(comparison = nm, seed = a$seed, z)
}))
write.csv(differences, file.path(summary_dir, "paired_differences.csv"), row.names = FALSE)
paired <- do.call(rbind, lapply(names(comparisons), function(nm) {
  z <- differences[differences$comparison == nm, ]
  do.call(rbind, lapply(cols, function(metric) {
    x <- z[[metric]]; se <- sd(x)/sqrt(length(x)); margin <- qt(.975, length(x)-1L)*se
    data.frame(comparison = nm, metric = metric, mean_difference = mean(x),
      MC_SE = se, lower95 = mean(x)-margin, upper95 = mean(x)+margin,
      lower = sum(x < -1e-8), equal = sum(abs(x) <= 1e-8), higher = sum(x > 1e-8))
  }))
}))
write.csv(paired, file.path(summary_dir, "paired_summary.csv"), row.names = FALSE)
selected <- rows[rows$method != "adalasso_uni", ]
frequencies <- aggregate(seed ~ method + scale + relative_confidence, selected, length)
names(frequencies)[names(frequencies) == "seed"] <- "count"
write.csv(frequencies, file.path(summary_dir, "selection_frequencies.csv"), row.names = FALSE)
diagnostics <- do.call(rbind, lapply(records, function(r) {
  do.call(rbind, lapply(names(r$policy$selections), function(m) {
    f <- r$policy$fits[[r$policy$selections[[m]]]]
    cases <- r$policy$configurations
    use <- cases$mode == f$mode
    if (grepl("default$|tune_confidence$", m)) use <- use & cases$scale == 1
    if (grepl("default$|tune_beta$", m)) use <- use & cases$relative_confidence == 1
    zero_min <- min(vapply(r$policy$fits[which(use)], function(g) {
      nz <- length(g$grid$zeta)
      min(tail(g$cv$mean, nz))
    }, 0.0))
    data.frame(seed = r$seed, method = m, warnings = length(r$warnings),
      high_scale = f$scale == max(config$scales),
      weak_zeta = f$selected$zeta == 0,
      strong_tau = f$selected$tau == max(f$grid$tau),
      zero_tau = f$selected$tau == 0,
      tau0_CV_gap = zero_min-f$CV,
      sign_disagreements = sum(f$coef[-1L]*sign(f$weights) < -1e-8),
      seconds = r$seconds)
  }))
}))
write.csv(diagnostics, file.path(summary_dir, "diagnostics.csv"), row.names = FALSE)
agreement <- do.call(rbind, lapply(records, function(r) {
  p <- r$policy
  do.call(rbind, lapply(c("default", "tune_confidence", "tune_beta", "tune_both"), function(label) {
    a <- p$fits[[p$selections[[paste0("current_", label)]]]]
    b <- p$fits[[p$selections[[paste0("proposed_", label)]]]]
    data.frame(seed = r$seed, selection = label,
      coefficient_max_difference = max(abs(a$coef-b$coef)),
      CV_difference = b$CV-a$CV)
  }))
}))
write.csv(agreement, file.path(summary_dir, "method_agreement.csv"), row.names = FALSE)
confidence_ties <- do.call(rbind, lapply(records, function(r) {
  p <- r$policy
  do.call(rbind, lapply(c("current", "proposed"), function(mode) {
    f <- p$fits[[p$selections[[paste0(mode, "_tune_both")]]]]
    tab <- p$configurations
    tab <- tab[tab$mode == mode & tab$scale == f$scale, ]
    data.frame(seed = r$seed, mode = mode, selected_scale = f$scale,
      selected_confidence = f$relative_confidence,
      confidence_values_within_1e8 = sum(tab$CV <= min(tab$CV)+1e-8))
  }))
}))
write.csv(confidence_ties, file.path(summary_dir, "confidence_ties.csv"), row.names = FALSE)
write.csv(data.frame(seed = vapply(records, `[[`, 1L, "seed"),
                    fold_seed = vapply(records, `[[`, 1L, "fold_seed")),
          file.path(summary_dir, "seeds.csv"), row.names = FALSE)
folds <- do.call(rbind, lapply(records, function(r) data.frame(seed = r$seed,
  observation = seq_along(r$foldid), fold = r$foldid)))
con <- gzfile(file.path(summary_dir, "fold_assignments.csv.gz"), "wt")
write.csv(folds, con, row.names = FALSE); close(con)
rep <- records[[1L]]; p <- rep$policy
chosen <- c(list(adalasso_uni = p$adaptive),
            setNames(lapply(p$selections, function(i) p$fits[[i]]), names(p$selections)))
write.csv(data.frame(variable = c("intercept", paste0("X", 1:config$p)),
                     as.data.frame(lapply(chosen, `[[`, "coef"))),
          file.path(summary_dir, "representative_coefficients.csv"), row.names = FALSE)
write.csv(data.frame(fold = 1:10, as.data.frame(lapply(chosen, `[[`, "loss"))),
          file.path(summary_dir, "representative_fold_losses.csv"), row.names = FALSE)
print(means, row.names = FALSE)
print(paired[paired$metric == "population_MSE", ], row.names = FALSE)
print(aggregate(cbind(high_scale, weak_zeta, strong_tau, zero_tau) ~ method, diagnostics, sum))
cat("Fitting warnings:", sum(vapply(records, function(r) length(r$warnings), 1L)), "\n")
