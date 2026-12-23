## Study 3 summaries (sourced by common/linear/summarize_linear.R).
## Selections: the prior fits ("<interface>:<scenario>.<rule>"), the no-prior
## fit "none" (cps_ntgrid) and the core panel (CPS; for B4, B6 and B6c the
## Study 2 baseline replicates of the same data, read from Study 2's folder).
## Writes into results/: replicates.csv.gz, summary.csv, paired.csv,
## tau_categories.csv, grid_edges.csv, failures.csv, replicates_per_setting.csv
## (see Study 2) and
##   transitions.csv   mislabeled signals (supplied sign = -true sign): mean
##                     number, retained with the true sign (bad_true), omitted
##                     (bad_omitted), estimated with the supplied wrong sign
##                     (bad_follow); labeled nulls selected (fp_pr) and selected
##                     with the supplied sign (fp_follow)
##   reuse_check.csv   cps_ntgrid vs the archived robustness fits (sulnet 0.4.2)
##   tables.md
sys.source(file.path(STUDY_DIR, "tasks.R"), envir = environment())
st <- study_settings()
files <- list_reps(REPS_DIR)
files <- files[intersect(st$setting, names(files))]
REF2 <- c(B4_clean_positive = "clean_positive_n200_p500_snr3",
  B6_clean_conflict = "clean_conflict_n200_p500_snr3",
  B6c_correlated_conflict = "correlated_conflict_n200_p500_snr3")

split_fit <- function(df) {
  df$fit <- sub("\\.[^.]*$", "", df$id)
  has <- grepl(":", df$fit)
  df$interface <- ifelse(has, sub(":.*", "", df$fit), df$fit)
  df$scenario <- ifelse(has, sub(".*:", "", df$fit), "none")
  df
}
row_fun <- function(df, r, pn) {
  df <- split_fit(df)
  if (pn == "fits" && !is.null(r$priors)) {
    st0 <- sign(as.numeric(r$truth$beta))
    P <- as.matrix(r$priors)
    C <- t(apply(P, 2L, function(pr) c(n_ok = sum(st0 != 0 & pr == st0),
      n_bad = sum(st0 != 0 & pr == -st0), n_nopr = sum(st0 != 0 & pr == 0),
      n_npr = sum(st0 == 0 & pr != 0))))
    k <- match(df$scenario, rownames(C))
    for (v in colnames(C)) df[[v]] <- C[k, v]
    df$bad_omitted <- df$n_bad - df$bad_true - df$bad_follow
  }
  df
}
parts <- function(r) list(
  fits = c(r$fits[c("metrics", "info")], list(errors = r$errors, warnings = r$warnings)),
  core = r$core)
col <- collect(files, parts, NCORES, row_fun = row_fun)
## the no-prior and baseline fits of the matched designs: Study 2 baselines
f2 <- list_reps(reps_of("study2_sensitivity"))
ref_files <- f2[intersect(REF2, names(f2))]
if (length(ref_files)) {
  names(ref_files) <- names(REF2)[match(names(ref_files), REF2)]
  ref_files <- ref_files[names(ref_files) %in% names(files)]
  colr <- collect(ref_files, function(r) list(core = r), NCORES,
    row_fun = function(df, r, pn) split_fit(df))
  col$sel <- bind(list(col$sel, colr$sel))
}

ids <- unique(col$sel$id)
fit_ids <- ids[grepl(":", ids)]
rule_of <- sub(".*\\.", "", fit_ids)
pairs <- make_pairs(list(
  pair_df(id = fit_ids, ref = paste0("suni_uni.", rule_of)),
  pair_df(id = fit_ids, ref = paste0("none.", rule_of)),
  pair_df(id = fit_ids, ref = "adalasso_uni.min"),
  pair_df(id = fit_ids[rule_of == "min"], ref = sub("min$", "tau0", fit_ids[rule_of == "min"])),
  pair_df(id = grep("^none\\.", ids, value = TRUE), ref = "adalasso_uni.min"),
  pair_df(id = setdiff(grep("^(suni_|none)", ids, value = TRUE), "suni_uni.min"),
    ref = "suni_uni.min")), ids)
summ <- write_standard(OUT_DIR, col, pairs)

## ------------------------------------------------------------ transitions
tr <- NULL
fs <- if (!is.null(col$sel$n_bad)) col$sel[!is.na(col$sel$n_bad), ] else col$sel[0, ]
if (nrow(fs)) {
  key <- paste(fs$setting, fs$id)
  tr <- bind(lapply(split(seq_len(nrow(fs)), factor(key, levels = unique(key))), function(i) {
    d <- fs[i, ]
    data.frame(setting = d$setting[1], id = d$id[1], interface = d$interface[1],
      scenario = d$scenario[1], rule = d$rule[1], reps = nrow(d),
      n_bad = mean(d$n_bad), bad_true = mean(d$bad_true), bad_omitted = mean(d$bad_omitted),
      bad_follow = mean(d$bad_follow), n_ok = mean(d$n_ok), ok_true = mean(d$ok_true),
      n_nopr = mean(d$n_nopr), nopr_true = mean(d$nopr_true), n_npr = mean(d$n_npr),
      fp_pr = mean(d$fp_pr), fp_follow = mean(d$fp_follow), viol = mean(d$viol),
      fp = mean(d$fp), stringsAsFactors = FALSE)
  }))
  write_csv(tr, file.path(OUT_DIR, "transitions.csv"))
}

## ------------------------------------------------------------ reuse check
arch_file <- file.path(STUDY_DIR, "archived", "baseline_panel_robust_rows.csv.gz")
if (file.exists(arch_file) && "cps_ntgrid" %in% col$sel$setting) {
  arch <- utils::read.csv(arch_file, stringsAsFactors = FALSE)
  arch <- arch[arch$id == "cps" & arch$rule %in% c("min", "1se"), ]
  has <- grepl(":", arch$fit)
  ## archived "scenario:interface" -> new "interface:scenario"
  arch$fit_new <- ifelse(has, paste(sub(".*:", "", arch$fit), sub(":.*", "", arch$fit),
    sep = ":"), arch$fit)
  arch$id_new <- paste(arch$fit_new, arch$rule, sep = ".")
  new <- col$sel[col$sel$setting == "cps_ntgrid", c("rep", "id", "rpe_test", "fp")]
  m <- merge(arch[c("rep", "id_new", "rpe", "fp")], new, by.x = c("rep", "id_new"),
    by.y = c("rep", "id"))
  if (nrow(m)) {
    reuse <- bind(lapply(split(m, m$id_new), function(d) {
      data.frame(setting = "cps_ntgrid", id = d$id_new[1], reps = nrow(d),
        rpe_archived = mean(d$rpe), rpe_new = mean(d$rpe_test),
        max_abs_diff = max(abs(d$rpe - d$rpe_test)), fp_differs = sum(d$fp.x != d$fp.y),
        stringsAsFactors = FALSE)
    }))
    reuse$identical <- reuse$max_abs_diff < 1e-6 & reuse$fp_differs == 0
    write_csv(reuse, file.path(OUT_DIR, "reuse_check.csv"))
  }
}

## ------------------------------------------------------------ tables
SC_MAIN <- c(none = "No supplied prior", true = "Correct", flip25 = "Slightly incorrect (25% flipped)",
  flip50 = "Half incorrect (50% flipped)", flipall = "Adversarial (all flipped)",
  noise = "Irrelevant (random signs on nulls)", mix = "Mixed")
SC_SUPP <- c(half = "Half the signals signed", true_noise = "Correct + random null signs",
  random = "Random signs on all", flipall_noise = "All flipped + random null signs")
ref_id <- function(setting, rule) if (setting == "cps_ntgrid") paste0("none.", rule) else
  paste0("suni_uni.", rule)
metric_of <- function(setting) if (st$kind[st$setting == setting] == "real") "rpe_test" else "rpe"
md <- c("# Study 3 (incorrect priors): tables", "",
  "Mean (Monte Carlo SE). RPE: population (matched designs) or held-out-half",
  "finite-test RPE (CPS1985). 'sign' = directions only (marginal magnitudes, median",
  "anchor); 'max' = directions and relevance (Algorithm 2's maximum anchor);",
  "'max_sp' = max with the sign penalty only on supplied signs. The no-prior row is",
  "univariate SUNI (suni_uni; cps_ntgrid: the plain fit on that grid).",
  "Generated by summarize_linear.R.", "")
for (s in intersect(st$setting, unique(col$sel$setting))) {
  mt <- metric_of(s)
  for (sc_set in list(SC_MAIN, SC_SUPP)) {
    rows <- lapply(names(sc_set), function(sc) {
      cell <- function(ifc, rule) {
        id <- if (sc == "none") ref_id(s, rule) else paste0(ifc, ":", sc, ".", rule)
        z <- summ[summ$setting == s & summ$id == id & summ$metric == mt, ]
        if (nrow(z)) mean_se(z$mean, z$se) else ""
      }
      data.frame(prior = sc_set[[sc]],
        `sign, min` = cell("sign", "min"), `max, min` = cell("max", "min"),
        `max_sp, min` = cell("max_sp", "min"), `sign, 1se` = cell("sign", "1se"),
        `max, 1se` = cell("max", "1se"), `max_sp, 1se` = cell("max_sp", "1se"),
        check.names = FALSE, stringsAsFactors = FALSE)
    })
    md <- c(md, paste0("## ", s, ": ", mt, if (identical(sc_set, SC_SUPP)) " (supplementary scenarios)"),
      "", md_table(do.call(rbind, rows)))
  }
  if (!is.null(tr)) {
    t1 <- tr[tr$setting == s & tr$rule %in% c("min", "1se") & tr$n_bad > 0, ]
    if (nrow(t1)) {
      t1 <- t1[order(match(t1$scenario, c(names(SC_MAIN), names(SC_SUPP))), t1$interface, t1$rule), ]
      md <- c(md, paste0("## ", s, ": fate of the mislabeled signals (means per replicate)"), "",
        md_table(data.frame(fit = t1$id, mislabeled = f2(t1$n_bad, 2),
          true_sign = f2(t1$bad_true, 2), omitted = f2(t1$bad_omitted, 2),
          supplied_wrong_sign = f2(t1$bad_follow, 2), fp = f2(t1$fp, 2),
          stringsAsFactors = FALSE)))
    }
  }
}
writeLines(md, file.path(OUT_DIR, "tables.md"))
