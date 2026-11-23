## Post-confirmation numerical sensitivity, not a change to the frozen analysis.
source("inst/simulation/linear_rashomon_setting/rashomon.R")
files <- list.files(file.path(OUT, "confirmation"), pattern = "[.]rds$", full.names = TRUE)
rows <- list()
for (file in files) {
  r <- readRDS(file)
  for (method in METHODS) {
    b <- r$baselines[[method]]
    if (!b$min_at_boundary) next
    d <- draw_data(r$seed, r$b2, r$n, r$p, r$sigma)
    old <- b$grid$lambda
    lambda <- sort(unique(c(old, logseq(min(old), min(old) * 1e-4, 101L))), decreasing = TRUE)
    full <- baseline_path(d$x, d$y, method, lambda)
    loss <- matrix(NA_real_, 10L, length(lambda))
    for (k in 1:10) {
      tr <- d$foldid != k
      f <- baseline_path(d$x[tr, ], d$y[tr], method, lambda)
      loss[k, ] <- colMeans((d$y[!tr] - cbind(1, d$x[!tr, ]) %*% f$coef)^2)
    }
    stat <- cvstats(loss); i <- which.min(stat$mean)
    met <- metrics(full$coef[-1L, i], d$truth)
    t <- r$suni$table
    fail <- met$WS >= 1L || met$FN >= ceiling(.25 * sum(d$truth != 0))
    pareto <- (t$SC > met$SC & t$TP >= met$TP) | (t$TP > met$TP & t$SC >= met$SC)
    event <- any(fail & pareto & t$CV <= stat$mean[i] + stat$se[i] & (t$FP <= met$FP | t$H < met$H))
    rows[[length(rows) + 1L]] <- data.frame(seed = r$seed, method = method,
      old_lambda = b$table$lambda, extended_lambda = lambda[i],
      CV_change = stat$mean[i] - b$table$CV,
      coefficient_max_change = max(abs(full$coef[, i] - b$coef)),
      same_metrics = all(met == b$table[, names(met)]),
      same_event = event == r$comparisons[[method]]$event)
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(OUT, "baseline_endpoint_audit.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
stopifnot(all(tab$same_event), all(tab$same_metrics))
