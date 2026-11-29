## Numerical exports for the frozen paired comparison. No fitting or retuning.
source("dev/linear_beta_pf3_implementation/compare_pf3.R")
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1L] else "confirmation"
files <- list.files(file.path(OUT, stage), pattern = "[.]rds$", full.names = TRUE)
rr <- lapply(files, readRDS)
if (stage == "confirmation") {
  stopifnot(length(rr) == 500L, identical(vapply(rr, `[[`, 1L, "seed"), 920001:920500))
}
dest <- file.path(OUT, paste0(stage, "_summary"))
dir.create(dest, showWarnings = FALSE)
columns <- c("CV", "SE", "TP", "FN", "FP", "SC", "WS", "TPR", "H", "exact", "population_MSE")
rows <- do.call(rbind, lapply(rr, function(r) {
  out <- lapply(METHODS, function(m) cbind(seed = r$seed, method = m, selection = "CV_min", r$baselines[[m]]$table[, columns]))
  for (m in names(FIT)) {
    f <- r$fits[[m]]
    out[[length(out)+1L]] <- cbind(seed = r$seed, method = m, selection = "CV_min", f$selected_table[, columns])
    out[[length(out)+1L]] <- cbind(seed = r$seed, method = m, selection = "tau0_CV_min", f$zero_table[, columns])
    for (base in METHODS) {
      cmp <- r$comparisons[[m]][[base]]
      if (cmp$event) out[[length(out)+1L]] <- cbind(seed = r$seed, method = m,
        selection = paste0("oracle_vs_", base), cmp$chosen[, columns])
    }
  }
  do.call(rbind, out)
}))
write.csv(rows, file.path(dest, "replicate_metrics.csv"), row.names = FALSE)
keys <- unique(rows[, c("method", "selection")])
means <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  q <- keys[i, ]; a <- rows[rows$method == q$method & rows$selection == q$selection, columns]
  cbind(q, n = nrow(a), as.data.frame(as.list(colMeans(a))))
}))
write.csv(means, file.path(dest, "mean_metrics.csv"), row.names = FALSE)
paired <- do.call(rbind, lapply(rr, function(r) {
  a <- r$fits$corrected$selected_table; b <- r$fits$proposed$selected_table
  delta <- as.data.frame(lapply(columns, function(nm) as.numeric(b[[nm]]) - as.numeric(a[[nm]])))
  names(delta) <- columns
  cbind(seed = r$seed, delta, paired_fold_SE = r$paired_CV["difference_SE"],
        coefficient_max_difference = max(abs(r$fits$proposed$selected_coef - r$fits$corrected$selected_coef)))
}))
write.csv(paired, file.path(dest, "paired_differences.csv"), row.names = FALSE)
paired_summary <- do.call(rbind, lapply(columns, function(nm) {
  x <- paired[[nm]]; n <- length(x); se <- sd(x)/sqrt(n); margin <- qt(.975, n-1L)*se
  data.frame(metric = nm, n = n, mean_proposed_minus_corrected = mean(x), MC_SE = se,
    lower95 = mean(x)-margin, upper95 = mean(x)+margin,
    lower = sum(x < -1e-8), equal_within_1e_8 = sum(abs(x) <= 1e-8), higher = sum(x > 1e-8))
}))
write.csv(paired_summary, file.path(dest, "paired_summary.csv"), row.names = FALSE)
events <- do.call(rbind, lapply(rr, function(r) {
  do.call(rbind, lapply(names(FIT), function(m) {
    do.call(rbind, lapply(METHODS, function(base) {
      c <- r$comparisons[[m]][[base]]
      data.frame(seed = r$seed, method = m, baseline = base, fails = c$fail,
                 event = c$event, strongest = c$strongest, both_strict = c$both_strict,
                 tau0_qualifies = any(r$fits[[m]]$table$tau[c$qualifies] == 0))
    }))
  }))
}))
write.csv(events, file.path(dest, "events.csv"), row.names = FALSE)
event_summary <- do.call(rbind, lapply(names(FIT), function(m) {
  do.call(rbind, lapply(METHODS, function(base) {
    a <- events[events$method == m & events$baseline == base, ]
    ci <- wilson(sum(a$event), nrow(a))
    data.frame(method = m, baseline = base, n = nrow(a), failures = sum(a$fails),
      events = sum(a$event), rate = mean(a$event), lower95 = ci[1], upper95 = ci[2],
      strongest = sum(a$strongest), both_strict = sum(a$both_strict), tau0_events = sum(a$tau0_qualifies))
  }))
}))
write.csv(event_summary, file.path(dest, "event_summary.csv"), row.names = FALSE)
selected_pairs <- do.call(rbind, lapply(rr, function(r) {
  do.call(rbind, lapply(names(FIT), function(m) {
    f <- r$fits[[m]]; a <- f$selected_table
    cbind(seed = r$seed, method = m, a,
           zeta_relative = a$zeta/f$grid$zmax, tau_relative = a$tau/f$grid$tmax,
           saturated_min_CV = min(f$table$CV[f$table$tau == max(f$table$tau)]),
           symmetric_min_CV = f$zero_table$CV)
  }))
}))
write.csv(selected_pairs, file.path(dest, "selected_pairs.csv"), row.names = FALSE)
endpoints <- do.call(rbind, lapply(names(FIT), function(m) {
  a <- selected_pairs[selected_pairs$method == m, ]
  data.frame(method = m, n = nrow(a),
    CV_equals_saturated_min_1e_8 = sum(abs(a$CV - a$saturated_min_CV) <= 1e-8),
    CV_equals_symmetric_min_1e_8 = sum(abs(a$CV - a$symmetric_min_CV) <= 1e-8))
}))
write.csv(endpoints, file.path(dest, "endpoint_summary.csv"), row.names = FALSE)
oracle_pairs <- do.call(rbind, lapply(rr, function(r) {
  do.call(rbind, lapply(names(FIT), function(m) {
    do.call(rbind, lapply(METHODS, function(base) {
      c <- r$comparisons[[m]][[base]]
      if (c$event) cbind(seed = r$seed, method = m, baseline = base, c$chosen)
    }))
  }))
}))
write.csv(oracle_pairs, file.path(dest, "oracle_pairs.csv"), row.names = FALSE)
paired_events <- do.call(rbind, lapply(METHODS, function(base) {
  a <- events[events$method == "corrected" & events$baseline == base, ]$event
  b <- events[events$method == "proposed" & events$baseline == base, ]$event
  data.frame(baseline = base, both = sum(a & b), corrected_only = sum(a & !b),
             proposed_only = sum(!a & b), neither = sum(!a & !b))
}))
write.csv(paired_events, file.path(dest, "paired_events.csv"), row.names = FALSE)
diagnostics <- data.frame(
  n = length(rr), warnings = sum(vapply(rr, function(r) length(r$warnings), 1L)),
  max_tau0_coefficient_difference = max(vapply(rr, function(r) r$tau0_agreement["coef"], 0.0)),
  max_tau0_CV_difference = max(vapply(rr, function(r) r$tau0_agreement["CV"], 0.0)),
  selected_coefficients_equal_1e_6 = sum(paired$coefficient_max_difference <= 1e-6),
  baseline_lower_endpoint_minima = sum(vapply(rr, function(r) sum(vapply(r$baselines, `[[`, FALSE, "min_at_boundary")), 1L)))
write.csv(diagnostics, file.path(dest, "diagnostics.csv"), row.names = FALSE)
write.csv(data.frame(seed = vapply(rr, `[[`, 1L, "seed"), fold_seed = vapply(rr, `[[`, 1L, "fold_seed")),
          file.path(dest, "seeds.csv"), row.names = FALSE)
folds <- do.call(rbind, lapply(rr, function(r) data.frame(seed = r$seed, row = seq_along(r$foldid), fold = r$foldid)))
con <- gzfile(file.path(dest, "fold_assignments.csv.gz"), "wt")
write.csv(folds, con, row.names = FALSE); close(con)

## First dataset, never selected for an advantageous result.
r <- rr[[1L]]
coefs <- data.frame(variable = c("intercept", paste0("X", 1:20)), truth = c(0, 1, -.3, rep(0, 18)))
folds <- data.frame(fold = 1:10)
for (m in METHODS) {
  coefs[[m]] <- r$baselines[[m]]$coef
  folds[[m]] <- r$baselines[[m]]$loss
}
for (m in names(FIT)) {
  coefs[[paste0(m, "_CV")]] <- r$fits[[m]]$selected_coef
  coefs[[paste0(m, "_oracle")]] <- r$comparisons[[m]]$unilasso$coef
  folds[[m]] <- r$fits[[m]]$selected_loss
  tab <- r$fits[[m]]$table
  tab$qualifies_vs_unilasso <- seq_len(nrow(tab)) %in% r$comparisons[[m]]$unilasso$qualifies
  write.csv(tab, file.path(dest, paste0("representative_grid_", m, ".csv")), row.names = FALSE)
  write.csv(data.frame(variable = paste0("X", 1:20), r$fits[[m]]$factors),
            file.path(dest, paste0("representative_fold_factors_", m, ".csv")), row.names = FALSE)
}
write.csv(coefs, file.path(dest, "representative_coefficients.csv"), row.names = FALSE)
write.csv(folds, file.path(dest, "representative_fold_losses.csv"), row.names = FALSE)
write.csv(rows[rows$seed == r$seed, ], file.path(dest, "representative_metrics.csv"), row.names = FALSE)
grid_values <- do.call(rbind, lapply(names(FIT), function(m) {
  g <- r$fits[[m]]$grid
  data.frame(method = m, axis = c(rep("zeta", length(g$zeta)), rep("tau", length(g$tau))),
              value = c(g$zeta, g$tau))
}))
write.csv(grid_values, file.path(dest, "representative_grid_values.csv"), row.names = FALSE)
if (stage == "confirmation") {
  png(file.path(dest, "paired_comparison.png"), width = 1800, height = 1200, res = 160)
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  for (metric in c("population_MSE", "CV", "FP", "H")) {
    a <- vapply(rr, function(r) r$fits$corrected$selected_table[[metric]], 0.0)
    b <- vapply(rr, function(r) r$fits$proposed$selected_table[[metric]], 0.0)
    lim <- range(c(a, b))
    plot(a, b, xlim = lim, ylim = lim, pch = 16, col = adjustcolor("#0072B2", .45),
          xlab = "Corrected beta; original pf3", ylab = "Proposed magnitude x confidence",
          main = paste(metric, "| CV-selected fits"))
    abline(0, 1, lty = 2, col = "grey40")
  }
  dev.off()
}
print(means, row.names = FALSE)
print(paired_summary, row.names = FALSE)
print(event_summary, row.names = FALSE)
print(endpoints, row.names = FALSE)
print(paired_events, row.names = FALSE)
print(diagnostics, row.names = FALSE)
