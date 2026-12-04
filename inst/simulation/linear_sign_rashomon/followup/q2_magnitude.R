## Q2 add-on: when a reversed signal takes its true sign somewhere on the
## extended grid, how large does it get?  Largest gamma_j / beta_j over its
## true-signed cells, over all of them and over those inside the 1-SE set.
## Rscript q2_magnitude.R [fu_reps] [main_reps] [out_csv]
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "sign_rashomon_settings.R"))
fu_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results", "reps")
main_dir <- if (length(args) >= 2L) args[2L] else file.path(here, "..", "results", "reps")
out <- if (length(args) >= 3L) args[3L] else file.path(here, "results", "q2_magnitude.csv")
settings <- grep("_lf6$", names(designs), value = TRUE, invert = TRUE)
res <- do.call(rbind, lapply(settings, function(s) {
  rows <- do.call(rbind, lapply(FORMAL_REPS, function(r) {
    fu <- readRDS(file.path(fu_dir, sprintf("%s_r%03d.rds", s, r)))
    q <- fu$q2_long
    if (is.null(q)) return(NULL)
    main <- readRDS(file.path(main_dir, sprintf("%s_r%03d.rds", s, r)))
    thr <- main$Rset[["ref_cvm"]] + main$Rset[["ref_se"]]
    cv <- as.vector(fu$lf6$grid$cvm)
    t(sapply(seq_len(nrow(q$sig)), function(i) {
      ratio <- fu$lf6$R_coef[i, ] / q$sig$beta[i]
      tru <- !is.na(cv) & !is.na(ratio) & ratio > 0
      in1 <- tru & cv <= thr
      c(fixable = q$sig$fixable[i], any = any(tru),
        max_ratio = if (any(tru)) max(ratio[tru]) else NA,
        max_ratio_1se = if (any(in1)) max(ratio[in1]) else NA)
    }))
  }))
  rows <- as.data.frame(rows)
  rows <- rows[rows$fixable == 1, ]
  t <- rows[rows$any == 1, ]
  t1 <- rows[!is.na(rows$max_ratio_1se), ]
  data.frame(setting = s, n_fixable = nrow(rows), n_true_anywhere = nrow(t),
    med_max_ratio = if (nrow(t)) median(t$max_ratio) else NA,
    q90_max_ratio = if (nrow(t)) unname(quantile(t$max_ratio, 0.9)) else NA,
    share_fixable_ratio_gt_0.25 = mean(rows$any == 1 & rows$max_ratio > 0.25, na.rm = FALSE),
    n_true_1se = nrow(t1),
    med_max_ratio_1se = if (nrow(t1)) median(t1$max_ratio_1se) else NA,
    q90_max_ratio_1se = if (nrow(t1)) unname(quantile(t1$max_ratio_1se, 0.9)) else NA,
    share_fixable_ratio_1se_gt_0.25 = mean(!is.na(rows$max_ratio_1se) & rows$max_ratio_1se > 0.25))
}))
res$share_fixable_ratio_gt_0.25[is.na(res$share_fixable_ratio_gt_0.25)] <- 0
write.csv(res, out, row.names = FALSE)
num <- vapply(res, is.numeric, TRUE); res[num] <- lapply(res[num], round, 3)
options(width = 250); print(res, row.names = FALSE)
