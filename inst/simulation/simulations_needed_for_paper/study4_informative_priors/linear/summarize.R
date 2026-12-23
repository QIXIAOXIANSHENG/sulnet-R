## Study 4 summaries (sourced by common/linear/summarize_linear.R).
## 4A (settings A_*): the coverage fits "sign:cov0" ... "sign:cov100", "sign:target"
##   (B6, B6c), the domain-sign fits of Boston ("sign|max|max_sp:domain") and the
##   core panel (Boston; for the matched designs the Study 2 baseline replicates
##   of the same data, read from Study 2's folder).
## 4B (settings T_*): the two-level fits; selection ids
##   "<G row>.<L>.<direction>.<rule>", G row r<a>_<b> = a signals and b nulls
##   favored, L in L1 (= 1), L2 (= sqrt(log p)), L3 (= 2 sqrt(log p)),
##   direction marg / orac. The L1 fit does not depend on G; it is evaluated
##   against every row's G (fp_in_G etc.). Reference: the Study 2 replicates
##   of the same data (suni_uni, adalasso_uni, ...).
## Writes into results/: replicates.csv.gz, summary.csv, paired.csv,
## tau_categories.csv, grid_edges.csv, failures.csv, replicates_per_setting.csv
## (see Study 2) and
##   theorem4.csv      4B: per setting x G row x L x direction x rule the mean
##                     metrics and the set- and L-dependent part of the
##                     Theorem 4(a) bound, s + |G\S| + (|S\G| + |S n G| / L^2) log p
##                     (for L = 1: s + s log p, no favored set)
##   guide_ratio.csv   4B: realized ratio of the standardized guide magnitudes on
##                     and off G (should equal L) and their spread
##   tables.md, figures/coverage.pdf, figures/theorem4.pdf
sys.source(file.path(STUDY_DIR, "tasks.R"), envir = environment())
st <- study_settings()
files <- list_reps(REPS_DIR)
files <- files[intersect(st$setting, names(files))]
REF2 <- c(A_B5_clean_aligned = "clean_aligned_n200_p500_snr3",
  A_B6_clean_conflict = "clean_conflict_n200_p500_snr3",
  A_B6c_correlated_conflict = "correlated_conflict_n200_p500_snr3",
  T_B6_clean_conflict = "clean_conflict_n200_p500_snr3",
  T_B6c_correlated_conflict = "correlated_conflict_n200_p500_snr3",
  T_B5_clean_aligned = "clean_aligned_n200_p500_snr3",
  T_B6_clean_conflict_p250 = "clean_conflict_n200_p250_snr3",
  T_B6_clean_conflict_p1000 = "clean_conflict_n200_p1000_snr3",
  T_B6_clean_conflict_p2000 = "clean_conflict_n200_p2000_snr3")
S_SIGNALS <- 12L

## ------------------------------------------------------------ parsing
fit_id_B <- function(id) ifelse(grepl("^[^.]+\\.L1\\.", id), sub("^[^.]+\\.", "", id), id)
row_fun <- function(df, r, pn) {
  df$fit <- sub("\\.[^.]*$", "", df$id)
  partB <- startsWith(df$setting[1], "T_") && pn == "fits"
  if (partB) {
    pp <- do.call(rbind, strsplit(df$id, ".", fixed = TRUE))
    df$Grow <- pp[, 1]
    df$L <- pp[, 2]
    df$direction <- pp[, 3]
    ab <- do.call(rbind, strsplit(sub("^r", "", df$Grow), "_", fixed = TRUE))
    df$G_signals <- as.integer(ab[, 1])
    df$G_nulls <- as.integer(ab[, 2])
    p <- length(r$truth$beta)
    lp <- log(p)
    df$Lval <- c(L1 = 1, L2 = sqrt(lp), L3 = 2 * sqrt(lp))[df$L]
    df$bound <- ifelse(df$L == "L1", S_SIGNALS + S_SIGNALS * lp,
      S_SIGNALS + df$G_nulls + (S_SIGNALS - df$G_signals + df$G_signals / df$Lval^2) * lp)
  } else {
    has <- grepl(":", df$fit)
    df$interface <- ifelse(has, sub(":.*", "", df$fit), df$fit)
    df$prior <- ifelse(has, sub(".*:", "", df$fit), "none")
    df$coverage <- suppressWarnings(as.numeric(sub("^cov", "", df$prior)) / 100)
  }
  df
}
parts <- function(r) list(
  fits = c(r$fits[c("metrics", "info")], list(errors = r$errors, warnings = r$warnings)),
  core = r$core)
extra_fun <- function(r, s) {
  if (is.null(r$ratios)) return(NULL)
  data.frame(setting = s, rep = r$rep, fit = rownames(r$ratios), r$ratios, row.names = NULL,
    stringsAsFactors = FALSE)
}
col <- collect(files, parts, NCORES, fit_id = fit_id_B, row_fun = row_fun,
  extra_fun = extra_fun)
f2 <- list_reps(reps_of("study2_sensitivity"))
ref <- REF2[names(REF2) %in% names(files) & REF2 %in% names(f2)]
if (length(ref)) {
  rf <- setNames(f2[ref], names(ref))
  colr <- collect(rf, function(r) list(core = r), NCORES, row_fun = row_fun)
  col$sel <- bind(list(col$sel, colr$sel))
}

## ------------------------------------------------------------ pairs
ids <- unique(col$sel$id)
A_ids <- grep("^(sign|max|max_sp):", ids, value = TRUE)
A_rule <- sub(".*\\.", "", A_ids)
B_ids <- grep("^r[0-9]+_[0-9]+\\.L[123]\\.(marg|orac)\\.", ids, value = TRUE)
bp <- if (length(B_ids)) do.call(rbind, strsplit(B_ids, ".", fixed = TRUE)) else
  matrix(character(0), 0, 4)
pairs <- make_pairs(list(
  ## 4A
  pair_df(id = A_ids, ref = paste0("sign:cov0.", A_rule)),
  pair_df(id = A_ids[grepl("^sign:target", A_ids)],
    ref = paste0("sign:cov25.", A_rule[grepl("^sign:target", A_ids)])),
  pair_df(id = A_ids, ref = "adalasso_uni.min"),
  pair_df(id = A_ids, ref = paste0("suni_uni.", A_rule)),
  pair_df(id = A_ids[A_rule == "min"], ref = sub("min$", "tau0", A_ids[A_rule == "min"])),
  ## 4B
  if (nrow(bp)) pair_df(id = B_ids[bp[, 2] != "L1"],
    ref = paste(bp[bp[, 2] != "L1", 1], "L1", bp[bp[, 2] != "L1", 3], bp[bp[, 2] != "L1", 4],
      sep = ".")),
  if (nrow(bp)) pair_df(id = B_ids[bp[, 3] == "orac"],
    ref = sub("\\.orac\\.", ".marg.", B_ids[bp[, 3] == "orac"])),
  if (nrow(bp)) pair_df(id = B_ids[bp[, 4] == "min"],
    ref = sub("\\.min$", ".tau0", B_ids[bp[, 4] == "min"])),
  if (nrow(bp)) pair_df(id = B_ids[bp[, 4] %in% c("min", "1se")], ref = "suni_uni.min"),
  if (nrow(bp)) pair_df(id = B_ids[bp[, 4] %in% c("min", "1se")], ref = "adalasso_uni.min")), ids)
summ <- write_standard(OUT_DIR, col, pairs)

## ------------------------------------------------------------ 4B tables
selB <- col$sel[!is.na(col$sel$Grow), , drop = FALSE]
thm <- NULL
if (nrow(selB)) {
  key <- paste(selB$setting, selB$id)
  thm <- bind(lapply(split(seq_len(nrow(selB)), factor(key, levels = unique(key))), function(i) {
    d <- selB[i, ]
    data.frame(setting = d$setting[1], id = d$id[1], Grow = d$Grow[1], L = d$L[1],
      direction = d$direction[1], rule = d$rule[1], G_signals = d$G_signals[1],
      G_nulls = d$G_nulls[1], Lval = d$Lval[1], bound = d$bound[1], reps = nrow(d),
      rpe = mean(d$rpe), rpe_se = mc_se(d$rpe), rel_sse = mean(d$rel_sse),
      fp_in_G = mean(d$fp_in_G), fp_out_G = mean(d$fp_out_G),
      fav_correct = mean(d$fav_correct), fav_omitted = mean(d$fav_omitted),
      fav_reversed = mean(d$fav_reversed), over_correct = mean(d$over_correct),
      over_omitted = mean(d$over_omitted), over_reversed = mean(d$over_reversed),
      support = mean(d$support), stringsAsFactors = FALSE)
  }))
  write_csv(thm, file.path(OUT_DIR, "theorem4.csv"))
}
if (!is.null(col$extra)) {
  ex <- col$extra
  ex$Grow <- ifelse(grepl("^L1", ex$fit), NA, sub("\\..*", "", ex$fit))
  gr <- bind(lapply(split(ex, paste(ex$setting, ex$fit)), function(d) {
    data.frame(setting = d$setting[1], fit = d$fit[1], L = d$L[1], reps = nrow(d),
      mean_ratio = fmean(d$ratio), max_abs_ratio_minus_L = fmax(abs(d$ratio - d$L)),
      max_spread_in = fmax(d$spread_in), max_spread_out = fmax(d$spread_out),
      stringsAsFactors = FALSE)
  }))
  write_csv(gr, file.path(OUT_DIR, "guide_ratio.csv"))
}

## ------------------------------------------------------------ markdown
md <- c("# Study 4 (informative priors): tables", "",
  "Mean (Monte Carlo SE). RPE: population (matched designs) or held-out-half",
  "finite-test RPE (BostonHousing2 rows). Oracle information: every prior built",
  "from the simulated truth (coverage sets, targeted signs, favored sets G, 'orac'",
  "directions). Generated by summarize_linear.R.", "")
A_sets <- intersect(st$setting[st$part == "A"], unique(col$sel$setting))
for (s in A_sets) {
  mt <- if (st$kind[st$setting == s] == "real") "rpe_test" else "rpe"
  pri <- c("cov0", "cov25", "cov50", "cov75", "cov100", "target")
  if (s == "A_boston") pri <- c(pri[pri != "target"], "domain")
  rows <- c(paste0("sign:", pri), if (s == "A_boston") c("max:domain", "max_sp:domain"))
  cell <- function(id, m, d = 3) {
    z <- summ[summ$setting == s & summ$id == id & summ$metric == m, ]
    if (nrow(z)) mean_se(z$mean, z$se, d) else ""
  }
  tab <- data.frame(fit = rows,
    `RPE min` = vapply(paste0(rows, ".min"), cell, "", m = mt),
    `RPE 1se` = vapply(paste0(rows, ".1se"), cell, "", m = mt),
    `RPE tau0` = vapply(paste0(rows, ".tau0"), cell, "", m = mt),
    `correct 1se` = vapply(paste0(rows, ".1se"), cell, "", m = "correct", d = 2),
    `omitted 1se` = vapply(paste0(rows, ".1se"), cell, "", m = "omitted", d = 2),
    `reversed 1se` = vapply(paste0(rows, ".1se"), cell, "", m = "reversed", d = 2),
    `fp 1se` = vapply(paste0(rows, ".1se"), cell, "", m = "fp", d = 2),
    check.names = FALSE, stringsAsFactors = FALSE)
  tab <- tab[rowSums(tab[-1] != "") > 0, , drop = FALSE]
  refs <- c("lasso.min", "adalasso_uni.min", "adalasso_lasso.min", "uniLasso_loo.min",
    "uniLasso.min", "asymLASSO.min", "suni_uni.min", "suni_uni.1se")
  tref <- data.frame(selection = refs,
    RPE = vapply(refs, cell, "", m = mt), correct = vapply(refs, cell, "", m = "correct", d = 2),
    omitted = vapply(refs, cell, "", m = "omitted", d = 2),
    reversed = vapply(refs, cell, "", m = "reversed", d = 2),
    fp = vapply(refs, cell, "", m = "fp", d = 2), stringsAsFactors = FALSE)
  tref <- tref[rowSums(tref[-1] != "") > 0, , drop = FALSE]
  md <- c(md, paste0("## 4A ", s, ": direction coverage (sign interface, marginal magnitudes)"),
    "", md_table(tab), paste0("Reference selections (", s, "):"), "", md_table(tref))
}
if (!is.null(thm)) {
  for (s in intersect(st$setting[st$part == "B"], unique(thm$setting))) {
    for (dir in c("marg", "orac")) {
      t1 <- thm[thm$setting == s & thm$direction == dir & thm$rule == "min", ]
      if (!nrow(t1)) next
      rowsG <- unique(t1$Grow)
      getv <- function(g, l, v) {
        z <- t1[t1$Grow == g & t1$L == l, v]
        if (length(z)) z[1] else NA_real_
      }
      tab <- data.frame(G = rowsG,
        `signals in G` = vapply(rowsG, getv, 0, l = "L2", v = "G_signals"),
        `nulls in G` = vapply(rowsG, getv, 0, l = "L2", v = "G_nulls"),
        `bound L1` = f2(vapply(rowsG, getv, 0, l = "L1", v = "bound"), 1),
        `bound L2` = f2(vapply(rowsG, getv, 0, l = "L2", v = "bound"), 1),
        `bound L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "bound"), 1),
        `RPE L1` = f2(vapply(rowsG, getv, 0, l = "L1", v = "rpe")),
        `RPE L2` = f2(vapply(rowsG, getv, 0, l = "L2", v = "rpe")),
        `RPE L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "rpe")),
        `fp in G L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "fp_in_G"), 2),
        `fp out G L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "fp_out_G"), 2),
        `favored correct L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "fav_correct"), 2),
        `overlooked correct L3` = f2(vapply(rowsG, getv, 0, l = "L3", v = "over_correct"), 2),
        check.names = FALSE, stringsAsFactors = FALSE)
      md <- c(md, paste0("## 4B ", s, ", ", dir, " directions, CV minimum"), "", md_table(tab))
    }
  }
}
writeLines(md, file.path(OUT_DIR, "tables.md"))

## ------------------------------------------------------------ figures
fig_dir <- file.path(OUT_DIR, "figures")
dir.create(fig_dir, showWarnings = FALSE)
if (length(A_sets)) {
  grDevices::pdf(file.path(fig_dir, "coverage.pdf"), width = 11, height = 8.5)
  graphics::par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
  for (s in A_sets) {
    mt <- if (st$kind[st$setting == s] == "real") "rpe_test" else "rpe"
    cv <- c(0, 0.25, 0.5, 0.75, 1)
    getv <- function(id) {
      z <- summ[summ$setting == s & summ$id == id & summ$metric == mt, "mean"]
      if (length(z)) z else NA_real_
    }
    y <- sapply(c("min", "1se", "tau0"), function(ru) {
      vapply(paste0("sign:cov", cv * 100, ".", ru), getv, 0)
    })
    refs <- c(adalasso_uni = getv("adalasso_uni.min"), lasso = getv("lasso.min"))
    tg <- c(getv("sign:target.min"), getv("sign:target.1se"))
    yl <- range(c(y, refs, tg), na.rm = TRUE)
    if (!all(is.finite(yl))) next
    graphics::matplot(cv, y, type = "b", pch = 16, lty = 1, col = c("#d95f02", "#7570b3", "grey40"),
      ylim = yl, xlab = "share of signals with the correct direction supplied",
      ylab = paste("mean", mt), main = s)
    graphics::abline(h = refs, lty = 2, col = c("#1b9e77", "black"))
    if (any(is.finite(tg))) graphics::points(c(0.25, 0.25), tg, pch = 17, cex = 1.4,
      col = c("#d95f02", "#7570b3"))
    graphics::legend("topright", c("CV min", "1-SE", "tau = 0", "adalasso_uni min", "lasso min",
      "targeted (3 conflict signals)"), col = c("#d95f02", "#7570b3", "grey40", "#1b9e77",
      "black", "grey20"), lty = c(1, 1, 1, 2, 2, NA), pch = c(16, 16, 16, NA, NA, 17),
      cex = 0.7, bg = "white")
  }
  grDevices::dev.off()
}
if (!is.null(thm)) {
  grDevices::pdf(file.path(fig_dir, "theorem4.pdf"), width = 11, height = 8.5)
  for (s in unique(thm$setting)) {
    graphics::par(mfrow = c(2, 2), mar = c(4, 6, 2.5, 1))
    for (dir in c("marg", "orac")) {
      t1 <- thm[thm$setting == s & thm$direction == dir & thm$rule == "min", ]
      if (!nrow(t1)) next
      rowsG <- unique(t1$Grow)
      M <- sapply(c("L1", "L2", "L3"), function(l) {
        vapply(rowsG, function(g) {
          z <- t1$rpe[t1$Grow == g & t1$L == l]
          if (length(z)) z[1] else NA_real_
        }, 0)
      })
      M <- matrix(M, nrow = length(rowsG), dimnames = list(rowsG, c("L1", "L2", "L3")))
      graphics::image(seq_len(3), seq_along(rowsG), t(M), axes = FALSE, xlab = "L", ylab = "",
        col = grDevices::hcl.colors(30, "YlOrRd", rev = TRUE),
        main = paste(s, "-", dir, "directions, CV min RPE"))
      graphics::axis(1, seq_len(3), colnames(M))
      graphics::axis(2, seq_along(rowsG), rowsG, las = 1)
      graphics::text(rep(seq_len(3), each = length(rowsG)), rep(seq_along(rowsG), 3),
        formatC(as.vector(M), digits = 3, format = "f"), cex = 0.8)
      graphics::plot(t1$bound, t1$rpe, pch = c(L1 = 1, L2 = 16, L3 = 17)[t1$L],
        xlab = "set- and L-dependent part of the Theorem 4(a) bound", ylab = "mean RPE (CV min)",
        main = paste(s, "-", dir, ": RPE vs bound"))
      graphics::legend("topleft", c("L = 1", "L = sqrt(log p)", "L = 2 sqrt(log p)"),
        pch = c(1, 16, 17), cex = 0.7, bg = "white")
    }
  }
  grDevices::dev.off()
}
