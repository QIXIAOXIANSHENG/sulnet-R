## Summarize the semi-synthetic pilot (run_pilot.R output), with the main
## study's mixS and mixD SNR 5 settings as a reference.
##   Rscript summarize_pilot.R <pilot_designs.rds> <pilot_dir> <out_dir> [main_replicate_metrics.csv]
## Writes pilot_replicates.csv (one row per design, replicate and model),
## pilot_rset.csv (the 1-SE set per replicate) and pilot_tables.md.
args <- commandArgs(trailingOnly = TRUE)
designs <- readRDS(args[1])
pilot_dir <- args[2]
out_dir <- args[3]
main_csv <- if (length(args) >= 4L) args[4] else NA
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
MET <- c("rpe", "rev", "bad_tw", "good_tw", "conf_ok", "zero", "fp", "df", "new_wrong",
  "Wsig_true", "Wsig_zero", "Wnull_zero")
RULES <- c("ada0", "ada1", "anch1", "anch05", "cv1se", "cvmin", "orc_tw")
PRULES <- c("ada0", "anch1", "cvmin")

rows <- list()
rset <- list()
for (id in names(designs)) {
  files <- list.files(pilot_dir, sprintf("^%s_r[0-9]+\\.rds$", id), full.names = TRUE)
  for (f in files) {
    r <- readRDS(f)
    b <- r$base
    for (m in rownames(b)) {
      rows[[length(rows) + 1L]] <- data.frame(design = id, rep = r$rep, model = m,
        t(b[m, intersect(MET, colnames(b))]), check.names = FALSE)
    }
    for (ru in RULES) {
      rows[[length(rows) + 1L]] <- data.frame(design = id, rep = r$rep,
        model = paste0("plain_", ru), t(r$rules[ru, MET]), check.names = FALSE)
    }
    for (ru in PRULES) {
      rows[[length(rows) + 1L]] <- data.frame(design = id, rep = r$rep,
        model = paste0("prior_", ru), t(r$prior$rules[ru, MET]), check.names = FALSE)
    }
    rset[[length(rset) + 1L]] <- data.frame(design = id, rep = r$rep, t(r$Rset),
      ada_endpoint_drpe = r$check_ada[["rpe_suni"]] - r$check_ada[["rpe_base"]],
      uni_endpoint_drpe = r$check_uni[["rpe_suni"]] - r$check_uni[["rpe_base"]],
      ada0_at_grid_end = as.numeric(r$rules["ada0", "k"] == length(r$grid$zeta)),
      n_conflict = r$n_conflict, marg_wrong = r$marg_wrong, seconds = r$seconds)
  }
}
rep_tab <- do.call(rbind, lapply(rows, function(d) {
  for (m in setdiff(MET, names(d))) d[[m]] <- NA_real_
  d[, c("design", "rep", "model", MET)]
}))
rset_tab <- do.call(rbind, rset)
write.csv(rep_tab, file.path(out_dir, "pilot_replicates.csv"), row.names = FALSE)
write.csv(rset_tab, file.path(out_dir, "pilot_rset.csv"), row.names = FALSE)

## reference: the main study (same metric definitions)
if (!is.na(main_csv) && file.exists(main_csv)) {
  mm <- read.csv(main_csv, stringsAsFactors = FALSE)
  mm <- mm[mm$setting %in% c("mixS_snr5", "mixD_snr5"), ]
  mm$design <- paste0("main: ", mm$setting)
  mm$model <- mm$method
  for (m in setdiff(MET, names(mm))) mm[[m]] <- NA_real_
  rep_tab <- rbind(mm[, c("design", "rep", "model", MET)], rep_tab)
}

f2 <- function(v) formatC(v, format = "f", digits = 2)
f3 <- function(v) formatC(v, format = "f", digits = 3)
pct <- function(v) paste0(formatC(100 * v, format = "f", digits = 0), "%")
md <- function(df) gsub("\\bNaN\\b|\\bNA\\b", "-", c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))))
mean_of <- function(d, model, m) {
  v <- rep_tab[rep_tab$design == d & rep_tab$model == model, m]
  if (!length(v)) NA_real_ else mean(v, na.rm = TRUE)
}
lab <- function(id) {
  if (startsWith(id, "main: ")) return(id)
  ds <- designs[[id]]
  sprintf("%s, %s%d, n %d, SNR %g", sub("^[a-z]+:[a-z]+:", "", ds$source), ds$beta_family,
    ds$draw, ds$n, ds$snr)
}
ids <- unique(rep_tab$design)
out <- c("# Pilot tables", "",
  sprintf("%d designs, %s replicates each (replicates the screen did not use).",
    length(designs), paste(unique(table(rset_tab$design)), collapse = "/")))

## A: baselines and the 1-SE set
A <- do.call(rbind, lapply(ids, function(d) {
  rs <- rset_tab[rset_tab$design == d, ]
  data.frame(design = lab(d),
    `adalasso_uni RPE` = f3(mean_of(d, "adalasso_uni", "rpe")),
    `uniLasso RPE` = f3(mean_of(d, "uniLasso", "rpe")),
    `reversed` = f2(mean_of(d, "adalasso_uni", "rev")),
    `bad twists` = f2(mean_of(d, "adalasso_uni", "bad_tw")),
    `good twists` = f2(mean_of(d, "adalasso_uni", "good_tw")),
    `adalasso_uni is the better baseline` = if (nrow(rs)) pct(mean(rs$ref_is_ada)) else "-",
    `1-SE set: share of models with 0 bad twists` = if (nrow(rs)) pct(mean(rs$share_badtw0)) else "-",
    `... with fewer bad twists, no lost good twist, no new wrong sign` =
      if (nrow(rs)) pct(mean(rs$share_better)) else "-",
    check.names = FALSE)
}))
out <- c(out, "", "## A. Baselines and the 1-SE set (means over replicates)", "", md(A))

## B: the selected models
lbl <- c(adalasso_uni = "adalasso_uni (CV min)", plain_ada1 = "adalasso_uni path, 1-SE",
  plain_anch1 = "suni2D, anchored 1-SE", plain_cv1se = "suni2D, package cv.1se",
  plain_cvmin = "suni2D, CV min", prior_anch1 = "suni2D + true-sign prior, anchored 1-SE",
  plain_orc_tw = "suni2D, best-signs member of the 1-SE set")
B <- do.call(rbind, lapply(ids, function(d) {
  do.call(rbind, lapply(names(lbl), function(mo) {
    if (!any(rep_tab$design == d & rep_tab$model == mo)) return(NULL)
    data.frame(design = lab(d), model = lbl[[mo]],
      RPE = f3(mean_of(d, mo, "rpe")), reversed = f2(mean_of(d, mo, "rev")),
      `bad twists` = f2(mean_of(d, mo, "bad_tw")), `good twists` = f2(mean_of(d, mo, "good_tw")),
      `signals at 0` = f2(mean_of(d, mo, "zero")), `false positives` = f2(mean_of(d, mo, "fp")),
      check.names = FALSE)
  }))
}))
out <- c(out, "", "## B. Selected models (means over replicates)", "", md(B))

## C: paired differences against adalasso_uni and its own 1-SE rule
pd <- function(d, a, b, m) {
  x <- rep_tab[rep_tab$design == d & rep_tab$model == a, c("rep", m)]
  y <- rep_tab[rep_tab$design == d & rep_tab$model == b, c("rep", m)]
  z <- merge(x, y, by = "rep")
  dd <- z[[2]] - z[[3]]
  sprintf("%s (%s)", f3(mean(dd)), f3(stats::sd(dd) / sqrt(length(dd))))
}
C <- do.call(rbind, lapply(setdiff(ids, grep("^main", ids, value = TRUE)), function(d) {
  data.frame(design = lab(d),
    `RPE: suni2D 1-SE minus adalasso_uni` = pd(d, "plain_anch1", "adalasso_uni", "rpe"),
    `bad twists: suni2D 1-SE minus adalasso_uni` = pd(d, "plain_anch1", "adalasso_uni", "bad_tw"),
    `RPE: suni2D 1-SE minus adalasso_uni 1-SE` = pd(d, "plain_anch1", "plain_ada1", "rpe"),
    `bad twists: suni2D 1-SE minus adalasso_uni 1-SE` = pd(d, "plain_anch1", "plain_ada1", "bad_tw"),
    `signals at 0: suni2D 1-SE minus adalasso_uni 1-SE` = pd(d, "plain_anch1", "plain_ada1", "zero"),
    `RPE: prior 1-SE minus adalasso_uni` = pd(d, "prior_anch1", "adalasso_uni", "rpe"),
    check.names = FALSE)
}))
out <- c(out, "", "## C. Paired differences, mean (SE)", "", md(C))

## D: checks
D <- do.call(rbind, lapply(names(designs), function(d) {
  rs <- rset_tab[rset_tab$design == d, ]
  if (!nrow(rs)) return(NULL)
  data.frame(design = lab(d), replicates = nrow(rs),
    `tau = 0 row minus adalasso_uni, RPE: mean (max abs)` = sprintf("%s (%s)",
      f3(mean(rs$ada_endpoint_drpe)), formatC(max(abs(rs$ada_endpoint_drpe)), format = "g", digits = 2)),
    `tau = 0 row CV min at the last zeta` = pct(mean(rs$ada0_at_grid_end)),
    `tau = Inf row minus uniLasso, RPE (mean)` = f3(mean(rs$uni_endpoint_drpe)),
    `seconds per replicate` = formatC(mean(rs$seconds), format = "f", digits = 0),
    check.names = FALSE)
}))
out <- c(out, "", "## D. Endpoint checks and run time", "", md(D))
writeLines(out, file.path(out_dir, "pilot_tables.md"))
cat("written", file.path(out_dir, "pilot_tables.md"), "\n")
