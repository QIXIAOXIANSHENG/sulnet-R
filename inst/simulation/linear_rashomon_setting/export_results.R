## Export complete numerical tables and publication-friendly static figures.
source("inst/simulation/linear_rashomon_setting/rashomon.R")
files <- list.files(file.path(OUT, "confirmation"), pattern = "[.]rds$", full.names = TRUE)
reps <- lapply(files, readRDS)
stopifnot(length(reps) == 500L, identical(vapply(reps, `[[`, 1L, "seed"), 910001:910500))
summary <- summarize_dir(file.path(OUT, "confirmation"))
first100 <- do.call(rbind, lapply(METHODS, function(m) {
  z <- vapply(reps[1:100], function(r) r$comparisons[[m]]$event, FALSE)
  ci <- wilson(sum(z), 100L)
  data.frame(method = m, n = 100L, events = sum(z), low = ci[1], high = ci[2])
}))
write.csv(first100, file.path(OUT, "first100.csv"), row.names = FALSE)
events <- do.call(rbind, lapply(reps, function(r) {
  do.call(rbind, lapply(METHODS, function(m) {
    c <- r$comparisons[[m]]
    data.frame(seed = r$seed, method = m, fails = c$fail, event = c$event,
               strongest = c$strongest, both_strict = c$both_strict,
               tau0_qualifies = any(r$suni$table$tau[c$qualifies] == 0),
               wrong_to_correct = c$repairs[1], missed_to_correct = c$repairs[2],
               number_qualifying = length(c$qualifies), warnings = length(r$warnings))
  }))
}))
write.csv(events, file.path(OUT, "events.csv"), row.names = FALSE)
selected <- do.call(rbind, lapply(reps, function(r) {
  do.call(rbind, lapply(METHODS, function(m) {
    c <- r$comparisons[[m]]
    if (c$event) cbind(seed = r$seed, baseline = m, c$chosen)
  }))
}))
write.csv(selected, file.path(OUT, "selected_qualifying_pairs.csv"), row.names = FALSE)
selected_summary <- do.call(rbind, lapply(unique(selected$baseline), function(m) {
  a <- selected[selected$baseline == m, ]
  data.frame(baseline = m, n = nrow(a), exact = sum(a$exact),
    mean_CV = mean(a$CV), mean_difference = mean(a$difference),
    MC_SE_difference = sd(a$difference)/sqrt(nrow(a)),
    maximum_difference = max(a$difference), minimum_difference = min(a$difference))
}))
write.csv(selected_summary, file.path(OUT, "selected_summary.csv"), row.names = FALSE)
diagnostics <- c(warning_count = sum(vapply(reps, function(r) length(r$warnings), 1L)),
  positive_X2_marginal = sum(vapply(reps, function(r) r$marginal[2L] > 0, FALSE)),
  baseline_endpoint_minima = sum(vapply(reps, function(r) sum(vapply(r$baselines, `[[`, FALSE, "min_at_boundary")), 1L)))
write.csv(data.frame(check = names(diagnostics), value = diagnostics), file.path(OUT, "run_diagnostics.csv"), row.names = FALSE)
baseline_rows <- do.call(rbind, lapply(reps, function(r)
  do.call(rbind, lapply(r$baselines, function(b) cbind(seed = r$seed, b$table)))))
write.csv(baseline_rows, file.path(OUT, "baseline_results.csv"), row.names = FALSE)
cvmin <- do.call(rbind, lapply(reps, function(r) {
  cbind(seed = r$seed, r$suni$table[which.min(r$suni$table$CV), ])
}))
write.csv(cvmin, file.path(OUT, "suni_cv_minimum_results.csv"), row.names = FALSE)
aggregate_table <- function(t, group) {
  cols <- c("CV", "SE", "TP", "FN", "FP", "SC", "WS", "TPR", "H", "exact")
  do.call(rbind, lapply(unique(group), function(g) {
    a <- t[group == g, cols]
    data.frame(method = g, n = nrow(a), as.list(colMeans(a)))
  }))
}
agg <- rbind(aggregate_table(baseline_rows, baseline_rows$method),
              aggregate_table(cvmin, rep("suni_CV_min", nrow(cvmin))),
              aggregate_table(selected, paste0("suni_oracle_vs_", selected$baseline)))
write.csv(agg, file.path(OUT, "mean_metrics.csv"), row.names = FALSE)

screen_dirs <- list.dirs(OUT, recursive = FALSE, full.names = TRUE)
screen_dirs <- screen_dirs[grepl("screen_", basename(screen_dirs))]
screen <- do.call(rbind, lapply(screen_dirs, function(dir) {
  tab <- read.csv(file.path(dir, "summary.csv"))
  cbind(regime = basename(dir), tab)
}))
write.csv(screen, file.path(OUT, "screening_summary.csv"), row.names = FALSE)
## Every seed and every fold assignment, including discovery, are explicit.
all_reps <- c(unlist(lapply(screen_dirs, function(dir) {
  z <- lapply(list.files(dir, pattern = "[.]rds$", full.names = TRUE), readRDS)
  lapply(z, function(r) {r$stage <- basename(dir); r})
}), recursive = FALSE), lapply(reps, function(r) {r$stage <- "confirmation"; r}))
manifest <- do.call(rbind, lapply(all_reps, function(r) {
  data.frame(stage = r$stage, seed = r$seed, fold_seed = r$fold_seed,
             n = length(r$foldid), p = length(r$truth), b2 = r$b2,
             sigma = if (is.null(r$sigma)) .5 else r$sigma)
}))
write.csv(manifest, file.path(OUT, "seed_manifest.csv"), row.names = FALSE)
folds <- do.call(rbind, lapply(all_reps, function(r)
  data.frame(stage = r$stage, seed = r$seed, observation = seq_along(r$foldid), fold = r$foldid)))
con <- gzfile(file.path(OUT, "fold_assignments.csv.gz"), "wt")
write.csv(folds, con, row.names = FALSE); close(con)

r <- reps[[1L]]
table <- do.call(rbind, lapply(r$baselines, function(b) {
  cbind(b$table, zeta = NA_real_, tau = NA_real_)
}))
for (m in c("unilasso", "unilasso_no_loo")) {
  v <- r$comparisons[[m]]$chosen
  table <- rbind(table, data.frame(method = paste0("suni_vs_", m), lambda = NA_real_,
                                    v[, c("CV", "SE", "TP", "FN", "FP", "SC", "WS", "TPR", "H", "exact", "zeta", "tau")]))
}
write.csv(table, file.path(OUT, "representative_metrics.csv"), row.names = FALSE)
coefs <- data.frame(variable = c("intercept", paste0("X", 1:20)), truth = c(0, r$truth))
for (m in METHODS) coefs[[m]] <- r$baselines[[m]]$coef
coefs$suni_oracle <- r$comparisons$unilasso$coef
write.csv(coefs, file.path(OUT, "representative_coefficients.csv"), row.names = FALSE)
fold_loss <- data.frame(fold = 1:10)
for (m in METHODS) fold_loss[[m]] <- r$baselines[[m]]$loss
fold_loss$suni_oracle <- r$suni$loss[, r$comparisons$unilasso$best]
fold_loss$difference_vs_unilasso <- fold_loss$suni_oracle - fold_loss$unilasso
write.csv(fold_loss, file.path(OUT, "representative_fold_losses.csv"), row.names = FALSE)
qual <- r$suni$table
for (m in METHODS) qual[[paste0("qualifies_vs_", m)]] <- seq_len(nrow(qual)) %in% r$comparisons[[m]]$qualifies
write.csv(qual, file.path(OUT, "representative_grid.csv"), row.names = FALSE)
grids <- list()
for (nm in c("initial", "expanded", "local31", "local61", "local121")) {
  a <- readRDS(file.path(OUT, "refinement", paste0(nm, ".rds")))
  grids[[nm]] <- data.frame(stage = nm, seed = a$seed,
    axis = c(rep("zeta", length(a$suni$grid$zeta)), rep("tau", length(a$suni$grid$tau))),
    value = c(a$suni$grid$zeta, a$suni$grid$tau))
}
grids$confirmation <- data.frame(stage = "confirmation_representative", seed = r$seed,
  axis = c(rep("zeta", length(r$suni$grid$zeta)), rep("tau", length(r$suni$grid$tau))),
  value = c(r$suni$grid$zeta, r$suni$grid$tau))
write.csv(do.call(rbind, grids), file.path(OUT, "grid_values.csv"), row.names = FALSE)
for (m in METHODS) write.csv(r$baselines[[m]]$grid,
  file.path(OUT, paste0("representative_baseline_grid_", m, ".csv")), row.names = FALSE)

draw_heatmaps <- function() {
  par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1))
  zz <- sort(unique(qual$zeta)); tt <- sort(unique(qual$tau[qual$tau > 0]))
  ix <- match(zz, r$suni$grid$zeta); iy <- match(tt, r$suni$grid$tau)
  x <- log10(zz / r$scale["zmax"]); y <- log10(tt / r$scale["tmax"])
  keepx <- x >= -3 & x <= -.3; keepy <- y >= -5 & y <= 0
  qmat <- matrix(as.numeric(qual$qualifies_vs_unilasso), length(r$suni$grid$zeta))
  for (metric in c("CV", "SC", "FP", "H")) {
    mat <- matrix(qual[[metric]], length(r$suni$grid$zeta))[ix, iy]
    palette <- hcl.colors(80, "YlOrRd", rev = metric != "SC")
    view <- mat[keepx, keepy]
    image(x[keepx], y[keepy], view, col = palette,
           xlab = "log10(zeta / zeta_max)", ylab = "log10(tau / tau_bound)",
           main = paste(metric, "| first confirmation dataset"))
    if (metric != "SC") contour(x[keepx], y[keepy], view, add = TRUE, col = "grey30", labcex = .7)
    contour(x[keepx], y[keepy], qmat[ix, iy][keepx, keepy], levels = .5,
             add = TRUE, drawlabels = FALSE, col = "#0072B2", lwd = 2)
    v <- r$comparisons$unilasso$chosen
    points(log10(v$zeta / r$scale["zmax"]), log10(v$tau / r$scale["tmax"]), pch = 4, lwd = 2)
    keys <- if (metric == "SC") sort(unique(as.vector(view))) else seq(min(view), max(view), length.out = 4L)
    colors <- palette[1L + round(79 * (keys - min(view)) / diff(range(view)))]
    legend("bottomleft", legend = paste(metric, "=", format(round(keys, if (metric == "CV") 3L else 1L), trim = TRUE)),
             fill = colors, bg = "white", cex = .7, inset = .02)
  }
}
png(file.path(OUT, "representative_heatmaps.png"), width = 1800, height = 1400, res = 170)
draw_heatmaps(); dev.off()
pdf(file.path(OUT, "representative_heatmaps.pdf"), width = 10, height = 8)
draw_heatmaps(); dev.off()
cat("Exported", length(reps), "confirmation replicates\n")
print(first100, row.names = FALSE)
print(agg, row.names = FALSE)
print(selected_summary, row.names = FALSE)
print(diagnostics)
print(aggregate(cbind(tau0_qualifies, wrong_to_correct, missed_to_correct) ~ method, events, sum))
