## Audit the recorded Study 5 selections without refitting models.
## Run from simulations_needed_for_paper with Rscript review/study5_checks.R
## Only the files in review/ are written. Uses base R.
src <- "study5_rashomon/linear/results"
stopifnot(file.exists(file.path(src, "sign_fate.csv")), dir.exists("review"))
original <- read.csv("review/study5_fate_original.csv", stringsAsFactors = FALSE)
grid_names <- c("main", "long")

audit_grid <- function(r, grid) {
  plain <- if (grid == "main") r$main else r$long$plain
  prior <- if (grid == "main") r$main$prior else r$long$prior
  beta <- r$main$beta
  s <- sign(beta)
  # Always form the common budget from the plain grid, directly from the CV matrix.
  cv <- plain$grid$cvm
  a <- ncol(cv)
  k0 <- which.min(cv[, a])
  ki <- which.min(cv[, 1L])
  ref <- if (cv[k0, a] <= cv[ki, 1L]) c(k0, a) else c(ki, 1L)
  loss <- cv[ref[1], ref[2]]
  se <- plain$grid$cvsd[ref[1], ref[2]]
  stopifnot(abs(loss - plain$Rset[["ref_cvm"]]) < 1e-12,
            abs(se - plain$Rset[["ref_se"]]) < 1e-12,
            plain$rules["ada0", "k"] == k0, plain$rules["uniInf", "k"] == ki)
  trace_rules <- function(fit, variant) {
    # The coefficient column names contain zeta indices, with repeats.
    # analyze_suni constructs the columns in the order of the rows of rules.
    rule <- fit$rules
    signhat <- sign(fit$rule_coef[-1L, , drop = FALSE])
    stopifnot(ncol(signhat) == nrow(rule), nrow(signhat) == length(s))
    colnames(signhat) <- rownames(rule)
    stopifnot(all(colSums(signhat * s == -1) == rule[, "rev"]),
              all(colSums(signhat[s != 0, , drop = FALSE] == 0) == rule[, "zero"]),
              all(colSums(signhat[s == 0, , drop = FALSE] != 0) == rule[, "fp"]))
    # Use each grid and variant's own tau=0 minimum for its transition table.
    base <- signhat[, "ada0"]
    old_ok <- base * s == 1
    old_bad <- base * s == -1
    old_fp <- base != 0 & s == 0
    new_ok <- signhat * s == 1
    new_bad <- signhat * s == -1
    new_fp <- signhat != 0 & s == 0
    old_wrong <- old_bad | old_fp
    fr <- data.frame(setting = r$setting, grid = grid, rep = r$rep,
      method = paste(variant, rownames(rule), sep = "_"),
      ada_rev_total = sum(old_bad),
      rev_to_true = colSums(old_bad & new_ok),
      rev_to_zero = colSums(old_bad & signhat == 0),
      rev_still = colSums(old_bad & new_bad),
      ada_fp_total = sum(old_fp), fp_to_zero = colSums(old_fp & signhat == 0),
      new_wrong_total = colSums(!old_wrong & (new_bad | new_fp)),
      new_reversals = colSums(!old_bad & new_bad),
      new_fp = colSums(!old_fp & new_fp),
      correct_lost = colSums(old_ok & !new_ok),
      correct_gained = colSums(!old_ok & new_ok),
      lost_to_zero = colSums(old_ok & signhat == 0),
      lost_to_reversal = colSums(old_ok & new_bad),
      above_half_se = as.integer(rule[, "cvm"] > loss + se / 2),
      above_one_se = as.integer(rule[, "cvm"] > loss + se),
      at_first_zeta = as.integer(rule[, "k"] == 1L),
      at_last_zeta = as.integer(rule[, "k"] == nrow(cv)),
      row.names = NULL, stringsAsFactors = FALSE)
    stopifnot(with(fr, all(rev_to_true + rev_to_zero + rev_still == ada_rev_total)),
              with(fr, all(new_wrong_total == new_reversals + new_fp)),
              with(fr, all(correct_lost == lost_to_zero + lost_to_reversal)),
              all(fr$new_wrong_total == rule[, "new_wrong"]),
              all(fr$rev_to_true == rule[, "Wsig_true"]),
              all(fr$rev_to_zero == rule[, "Wsig_zero"]),
              all(fr$fp_to_zero == rule[, "Wnull_zero"]))
    fr
  }
  # The loss budget is common, but each W is based on its own adaptive fit.
  region <- function(fit, variant) {
    id <- match("ada0", rownames(fit$rules))
    reversed <- sum(fit$rule_coef[-1L, id] * beta < 0)
    stopifnot(reversed == fit$rules[id, "rev"],
              abs(fit$Rset[["ref_cvm"]] - loss) < 1e-12,
              abs(fit$Rset[["ref_se"]] - se) < 1e-12)
    data.frame(setting = r$setting, grid = grid, variant = variant,
      rep = r$rep, reversed = reversed,
      any_zero_reversals = fit$rules["orc_rev", "rev"] == 0,
      member_share = fit$Rset[["share_Wsig_fixed"]],
      any_true_recovery = fit$Rset[["max_Wsig_true"]] > 0)
  }
  list(rules = rbind(trace_rules(plain, "plain"), trace_rules(prior, "prior")),
       regions = rbind(region(plain, "plain"), region(prior, "prior")))
}

files <- list.files(file.path(src, "reps"), pattern = "_r[0-9]+[.]rds$",
                    full.names = TRUE, recursive = TRUE)
stopifnot(length(files) > 0L)
checks <- lapply(files, function(f) {
  r <- readRDS(f)
  stopifnot(r$status == "ok")
  lapply(grid_names, function(g) audit_grid(r, g))
})
checks <- do.call(c, checks)
rows <- do.call(rbind, lapply(checks, `[[`, "rules"))
regions <- do.call(rbind, lapply(checks, `[[`, "regions"))
groups <- split(regions, interaction(regions$setting, regions$grid, regions$variant, drop = TRUE))
region_stats <- do.call(rbind, lapply(groups, function(z) {
  in_scope <- z[z$reversed > 0L, ]
  data.frame(z[1L, c("setting", "grid", "variant")], reps = nrow(z),
    reps_ada_rev = nrow(in_scope),
    p_member_fixes_all_rev = mean(in_scope$any_zero_reversals),
    share_members_fix_all_rev = mean(in_scope$member_share),
    p_member_true_sign = mean(in_scope$any_true_recovery))
}))
write.csv(region_stats, "review/study5_region_checks.csv", row.names = FALSE)
keys <- c("setting", "grid", "method")
stopifnot(!anyDuplicated(rows[c(keys, "rep")]))
totals <- aggregate(rows[setdiff(names(rows), c(keys, "rep"))], rows[keys], sum)
totals$reps <- aggregate(rows["rep"], rows[keys], length)$rep
out <- merge(original, totals, by = keys, suffixes = c("_reported", ""))
stopifnot(nrow(out) == nrow(original))
common <- setdiff(names(original), c(keys, "correct_lost", "correct_gained"))
for (k in common) stopifnot(all(out[[k]] == out[[paste0(k, "_reported")]]))
out <- out[c(keys, "reps", setdiff(names(original), c(keys, "reps")), "new_reversals",
             "new_fp", "lost_to_zero", "lost_to_reversal", "correct_lost_reported",
             "correct_gained_reported")]
write.csv(out, "review/study5_transitions.csv", row.names = FALSE)
diag <- totals[c(keys, "reps", "above_half_se", "above_one_se", "at_first_zeta", "at_last_zeta")]
write.csv(diag, "review/study5_selection_checks.csv", row.names = FALSE)
cat(nrow(out), "transition rows checked,", sum(out$correct_lost != out$correct_lost_reported),
    "with a difference in correct signals lost or gained.\n")
