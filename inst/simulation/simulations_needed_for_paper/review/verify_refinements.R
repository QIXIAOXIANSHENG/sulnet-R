# Run from simulations_needed_for_paper after downloading the numerical refits.
suppressPackageStartupMessages({library(Matrix); library(data.table)})
setDTthreads(2L)
source("common/linear/summary_lib.R")
out <- "output/checks"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
src <- fread("common/linear/refine_tasks.csv")$file
alt <- sub("/reps/", "/refined/", src)
stopifnot(!anyDuplicated(src), all(file.exists(alt)), length(src) == 3101)
md <- unname(tools::md5sum(src))
hard <- tight <- control <- ext <- warn <- grid <- vector("list", length(src))
score <- function(m) ifelse(is.finite(m[, "rpe"]), m[, "rpe"], m[, "rpe_test"])
for (i in seq_along(src)) {
  if (i %% 500 == 0) message("Verified ", i, " records")
  a <- readRDS(src[i])
  b <- readRDS(alt[i])
  s <- b$setting
  r <- b$rep
  u <- b$numerics
  stopifnot(identical(md[i], u$source), a$rep == r, a$setting == s,
            a$study == b$study, identical(a$truth, b$truth), b$status == "ok")
  study <- as.integer(substr(b$study, 6, 6))
  if (length(u$warnings)) warn[[i]] <- data.table(study, setting = s, rep = r, warning = u$warnings)
  parts <- if (study < 3L) "root" else c("fits", "core")
  for (pn in parts) {
    x <- if (pn == "root") a else a[[pn]]
    y <- if (pn == "root") b else b[[pn]]
    if (is.null(x)) next
    inf <- x$info
    j <- which(inf$rule == "tauInf" & inf$pen2 == 0)
    rest <- setdiff(seq_len(nrow(inf)), j)
    stopifnot(all(is.infinite(y$info$pen2[y$info$rule == "tauInf"])),
              identical(inf[rest, setdiff(names(inf), "n_twist")],
                        y$info[rest, setdiff(names(inf), "n_twist")]))
    if (!is.null(u$precision)) next
    ids <- inf$id[j]
    other <- setdiff(colnames(x$coef), ids)
    stopifnot(all(as.matrix(y$coef[, other, drop = FALSE]) == as.matrix(x$coef[, other, drop = FALSE])),
              isTRUE(all.equal(x$metrics[other, ], y$metrics[other, ], tolerance = 0)))
    if (!length(j)) next
    delta <- vapply(inf$method[j], function(m) y$suni[[m]]$hard_zero_cv_diff, 0)
    h <- data.table(study, setting = s, rep = r, id = ids,
      old_k = inf$i1[j], new_k = y$info$i1[j], cv_old = inf$cvm[j], cv_new = y$info$cvm[j],
      zero_check = delta, old = score(x$metrics[ids, , drop = FALSE]),
      new = score(y$metrics[ids, , drop = FALSE]),
      support_change = y$metrics[ids, "support"] - x$metrics[ids, "support"],
      twist = y$info$n_twist[j], violations = if ("viol" %in% colnames(y$metrics))
        y$metrics[ids, "viol"] else NA_real_)
    hard[[i]] <- rbind(hard[[i]], h)
  }
  if (!is.null(u$precision)) {
    id <- rownames(u$precision)
    dm <- rownames(a$fits$metrics)
    keys <- sub("^[^.]+\\.(L1\\.)", "\\1", dm)
    old <- a$fits$metrics[match(id, keys), ]
    new <- b$fits$metrics[match(id, keys), ]
    stopifnot(all(is.finite(new[, "rpe"])), all(new[, "support"] == colSums(as.matrix(b$fits$coef[-1L, id]) != 0)),
      all(new[, "correct"] + new[, "omitted"] + new[, "reversed"] == 12),
      all(b$fits$metrics[, "fp"] == b$fits$metrics[, "fp_in_G"] + b$fits$metrics[, "fp_out_G"]))
    tight[[i]] <- data.table(setting = s, rep = r, id, rule = sub(".*[.]", "", id),
      old = old[, "rpe"], new = new[, "rpe"], change = new[, "rpe"] - old[, "rpe"],
      support_change = new[, "support"] - old[, "support"], kkt = u$precision[, 1],
      coef_change = u$precision[, 2])
    m <- grep("[.]marg[.]tau0(_1se)?$", id)
    o <- match(sub("[.]marg[.]", ".orac.", id[m]), id)
    stopifnot(all(as.matrix(b$fits$coef[, m]) == as.matrix(b$fits$coef[, o])),
              all(new[m, "rpe"] == new[o, "rpe"]))
    control[[i]] <- data.table(setting = s, rep = r, id = id[m],
      rule = sub(".*[.]", "", id[m]), old_marg = old[m, "rpe"], old_orac = old[o, "rpe"],
      new = new[m, "rpe"], old_gap = abs(old[m, "rpe"] - old[o, "rpe"]),
      new_gap = abs(new[m, "rpe"] - new[o, "rpe"]),
      support_diff = old[m, "support"] != old[o, "support"], support_new = new[m, "support"])
  }
  if (!is.null(u$long)) {
    ext[[i]] <- rbindlist(lapply(names(u$long), function(g) {
      t <- u$long[[g]]
      id <- paste("suni", g, sep = "_")
      key <- paste(id, t$info$rule, sep = ".")
      f <- b$info[match(key, b$info$id), ]
      stopifnot(all(t$info$n1 == 150), all(f$n1 == 100), all(is.finite(t$metrics[, "rpe"])))
      data.table(rep = r, id = key, rule = t$info$rule, old_k = f$i1, new_k = t$info$i1,
        old_cv = f$cvm, new_cv = t$info$cvm, old = b$metrics[key, "rpe"], new = t$metrics[, "rpe"],
        old_support = b$metrics[key, "support"], new_support = t$metrics[, "support"],
        as.data.table(t$metrics))
    }))
  }
  if (!is.null(u$deep)) {
    stopifnot(abs(u$deep$ratio - 1e-8) < 1e-12, u$deep$nzeta > b$long$nzeta)
    grid[[i]] <- rbindlist(lapply(c("plain", "prior"), function(v) {
      main <- if (v == "plain") b$main$rules else b$main$prior$rules
      long <- b$long[[v]]$rules
      deep <- u$deep[[v]]$rules
      stopifnot(all(is.finite(deep[, "rpe"])), identical(rownames(deep), rownames(long)))
      data.table(setting = s, rep = r, method = paste(v, rownames(main), sep = "_"),
        main = main[, "rpe"], long = long[, "rpe"], deep = deep[, "rpe"],
        main_end = main[, "k"] == b$long$nz_main, long_end = long[, "k"] == b$long$nzeta,
        beyond = deep[, "k"] > b$long$nzeta, deep_end = deep[, "k"] == u$deep$nzeta)
    }))
  }
}
hard <- rbindlist(hard)
tight <- rbindlist(tight)
control <- rbindlist(control)
ext <- rbindlist(ext)
grid <- rbindlist(grid)
warn <- rbindlist(warn)
stopifnot(nrow(hard) == 3667L, nrow(control[rule == "tau0"]) == 16800L,
          nrow(tight) == 168000L, nrow(ext) == 5000L, nrow(grid) == 18000L,
          all(is.finite(hard$new)), all(is.finite(tight$kkt)), all(hard$violations == 0, na.rm = TRUE),
          all(hard$twist[!startsWith(hard$id, "max_sp:")] == 0))
save_table <- function(x, nm) fwrite(x, file.path(out, paste0(nm, ".csv")))
for (nm in c("hard","tight","control","ext","grid","warn")) {
  x <- get(nm)
  if (nrow(x)) fwrite(x, file.path(out, paste0(nm, "_records.csv.gz")))
}
save_table(hard[, .(n = .N, k_changed = sum(old_k != new_k), cv_changed = sum(abs(cv_new - cv_old) > 1e-10),
  max_zero_gap = max(abs(zero_check)), old = mean(old), new = mean(new),
  delta = mean(new - old), se = mc_se(new - old), max_delta = max(abs(new - old)),
  support_changed = sum(support_change != 0)), by = .(study, setting, id)][order(study, setting, id)], "hard")
save_table(tight[, .(n = .N, old = mean(old), new = mean(new), delta = mean(change),
  mean_abs = mean(abs(change)), max_delta = max(abs(change)), n_large = sum(abs(change) > 0.001),
  support_changed = sum(support_change != 0), p99 = quantile(kkt, 0.99), max_kkt = max(kkt),
  max_coef = max(coef_change)), by = .(setting, rule)][order(setting, rule)], "precision")
save_table(control[, .(n = .N, support_diff = sum(support_diff), n_large = sum(old_gap > 0.001),
  n_huge = sum(old_gap > 0.01), old_max = max(old_gap), new_max = max(new_gap),
  old_marg = mean(old_marg), old_orac = mean(old_orac), new = mean(new)),
  by = .(setting, rule)][order(setting, rule)], "control")
save_table(ext[, .(n = .N, old = mean(old), new = mean(new), delta = mean(new - old),
  se = mc_se(new - old), old_end = mean(old_k == 100), beyond = mean(new_k > 100),
  new_end = mean(new_k == 150), old_support = mean(old_support), new_support = mean(new_support),
  cv_old = mean(old_cv), cv_new = mean(new_cv)), by = id], "m4")
save_table(group_stats(as.data.frame(ext), "id"), "m4_metrics")
save_table(grid[, .(n = .N, main = mean(main), long = mean(long), deep = mean(deep),
  delta_long = mean(long - main), se_long = mc_se(long - main), delta_deep = mean(deep - long),
  se_deep = mc_se(deep - long), main_end = mean(main_end), long_end = mean(long_end),
  beyond = mean(beyond), deep_end = mean(deep_end)), by = .(setting, method)][order(setting, method)], "depth")
if (nrow(warn)) save_table(warn[, .(n = uniqueN(rep)), by = .(study, setting, warning)], "warnings")
print(hard[, .(n = .N, changed = sum(old_k != new_k), max_gap = max(abs(zero_check)))])
print(tight[which.max(kkt)])
print(control[rule == "tau0"][which.max(old_gap)])
print(fread(file.path(out, "m4.csv"))[endsWith(id, ".min")])
