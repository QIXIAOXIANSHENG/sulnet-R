## Summarize the semi-synthetic screen and pick the pilot designs.
##   Rscript summarize_screen.R <configs.rds> <screen_dir> <out_dir> [n_pilot]
## Writes screen_designs.csv (one row per design: means over replicates),
## screen_tables.md, and pilot_designs.rds (the designs for run_pilot.R).
##
## A design qualifies for the pilot when adalasso_uni is the better baseline
## on average (mean RPE below uniLasso's) and it reverses at least 0.5 signals
## per replicate whose sign is also opposite to the univariate slope (a bad
## twist: the only kind of wrong sign the tau penalty acts on). The best
## design of each correlation matrix (most such reversals) enters the ranking;
## the pilot takes the top sources overall, then the best ridge and prior
## designs that are not already in.
args <- commandArgs(trailingOnly = TRUE)
SS_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(SS_DIR, "semisynth_lib.R"))
cfg <- readRDS(args[1])
screen_dir <- args[2]
out_dir <- args[3]
n_pilot <- if (length(args) >= 4L) as.integer(args[4]) else 12L
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(screen_dir, "^task_.*\\.rds$", full.names = TRUE)
rows <- list()
for (f in files) {
  r <- readRDS(f)
  src <- cfg$sources[[r$source]]
  for (d in r$designs) {
    m <- d$reps
    cm <- colMeans(m)
    rows[[length(rows) + 1L]] <- data.frame(
      task = r$task, source = r$source, origin = src$origin, data_family = src$family,
      dataset = src$name, beta_family = r$beta_family, draw = r$draw, design = d$name,
      n = d$n, snr = d$snr, p = ncol(src$Sigma), n_mult = d$n / ncol(src$Sigma),
      n_level = round((d$seed - 7e8 - 1000 * r$task) / 200) + 1,
      max_abs_r = src$info[["max_abs_r"]], max_vif = src$info[["max_vif"]],
      share_r_gt_0.9 = src$info[["share_r_gt_0.9"]],
      n_sig = d$info[["n_sig"]], n_conflict = d$info[["n_conflict"]],
      n_det = d$info[["n_det"]],
      reps = nrow(m),
      ada_rpe = cm[["ada_rpe"]], uni_rpe = cm[["uni_rpe"]],
      ada_rev = cm[["ada_rev"]], ada_rev_tw = cm[["ada_rev_tw"]],
      ada_rev_notw = cm[["ada_rev_notw"]], ada_rev_det = cm[["ada_rev_det"]],
      ada_rev_z05 = cm[["ada_rev_z05"]], ada_bad_tw = cm[["ada_bad_tw"]],
      ada_badtw_null = cm[["ada_badtw_null"]], ada_good_tw = cm[["ada_good_tw"]],
      ada_conf_ok = cm[["ada_conf_ok"]], ada_zero = cm[["ada_zero"]], ada_fp = cm[["ada_fp"]],
      ada_df = cm[["ada_df"]], uni_rev = cm[["uni_rev"]], uni_conf_ok = cm[["uni_conf_ok"]],
      marg_wrong = cm[["marg_wrong"]], ref_is_ada = cm[["ref_is_ada"]],
      share_rev_tw = mean(m[, "ada_rev_tw"] >= 1),
      ada_rev_tw_se = stats::sd(m[, "ada_rev_tw"]) / sqrt(nrow(m)))
  }
}
tab <- do.call(rbind, rows)
tab <- tab[order(tab$task, tab$n, tab$snr), ]
write.csv(tab, file.path(out_dir, "screen_designs.csv"), row.names = FALSE)

## ---------------------------------------------------------------- tables
f2 <- function(v) formatC(v, format = "f", digits = 2)
pct <- function(v) paste0(formatC(100 * v, format = "f", digits = 0), "%")
md <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
  apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
out <- c("# Screen tables", "",
  sprintf("%d correlation matrices, %d coefficient vectors, %d designs, %d replicates each.",
    length(unique(tab$source)), length(unique(tab$task)), nrow(tab), max(tab$reps)))
add <- function(title, df, note = NULL) out <<- c(out, "", paste("##", title), "", note, if (!is.null(note)) "", md(df))
summ <- function(g) {
  sp <- split(tab, g, drop = TRUE)
  data.frame(group = names(sp),
    designs = vapply(sp, nrow, 0L),
    `ada better than uniLasso` = vapply(sp, function(d) pct(mean(d$ada_rpe < d$uni_rpe)), ""),
    `reversed signals` = vapply(sp, function(d) f2(mean(d$ada_rev)), ""),
    `... that are bad twists` = vapply(sp, function(d) f2(mean(d$ada_rev_tw)), ""),
    `... with z >= 1` = vapply(sp, function(d) f2(mean(d$ada_rev_det)), ""),
    `null bad twists` = vapply(sp, function(d) f2(mean(d$ada_badtw_null)), ""),
    `designs with >= 0.5 reversed bad twists` = vapply(sp, function(d) pct(mean(d$ada_rev_tw >= 0.5)), ""),
    `... and ada better` = vapply(sp, function(d) pct(mean(d$ada_rev_tw >= 0.5 & d$ada_rpe < d$uni_rpe)), ""),
    `sign conflicts (population)` = vapply(sp, function(d) f2(mean(d$n_conflict)), ""),
    check.names = FALSE, row.names = NULL)
}
add("By coefficient family", summ(tab$beta_family))
add("By SNR", summ(factor(paste("SNR", tab$snr), paste("SNR", sort(unique(tab$snr))))))
add("By n", summ(factor(c("n = 2p (at least 100)", "n = 5p (at least 250)")[tab$n_level])))
vb <- cut(tab$max_vif, c(0, 5, 20, 100, Inf), right = FALSE,
  labels = c("max VIF < 5", "5-20", "20-100", ">= 100"))
add("By the largest VIF of the correlation matrix", summ(vb))
add("By data origin", summ(paste(tab$origin, tab$data_family)))

## per source: the best design
best <- do.call(rbind, lapply(split(tab, tab$source), function(d) {
  ok <- d[d$ada_rpe < d$uni_rpe, , drop = FALSE]
  if (!nrow(ok)) ok <- d
  ok[order(-ok$ada_rev_tw, -ok$ada_bad_tw)[1L], ]
}))
best <- best[order(-best$ada_rev_tw), ]
show <- function(d) data.frame(source = d$source, p = d$p, `max VIF` = f2(d$max_vif),
  coefficients = paste0(d$beta_family, d$draw), n = d$n, SNR = d$snr,
  `sign conflicts` = d$n_conflict,
  `ada RPE` = f2(d$ada_rpe), `uniLasso RPE` = f2(d$uni_rpe),
  `reversed` = f2(d$ada_rev), `reversed bad twists` = f2(d$ada_rev_tw),
  `... z >= 1` = f2(d$ada_rev_det), `null bad twists` = f2(d$ada_badtw_null),
  check.names = FALSE, row.names = NULL)
add("Best design of each correlation matrix (adalasso_uni better baseline when possible)",
  show(best))

## ---------------------------------------------------------------- pilot
## n_pilot - 8 designs with the most reversed bad twists (one per correlation
## matrix); then two each of: ridge coefficients, prior coefficients, sparse
## coefficients with the most null bad twists (false positives whose sign is
## opposite to the univariate slope), and the sign-prior datasets with the
## most reversed bad twists. Each block skips correlation matrices already in.
ada_better <- tab$ada_rpe < tab$uni_rpe
cand <- best[best$ada_rpe < best$uni_rpe & best$ada_rev_tw >= 0.5, , drop = FALSE]
pick <- head(cand$design, max(0L, n_pilot - 8L))
add_block <- function(rows, key) {
  rows <- rows[!rows$source %in% tab$source[tab$design %in% pick], , drop = FALSE]
  rows <- rows[order(-rows[[key]]), , drop = FALSE]
  rows <- rows[!duplicated(rows$source), , drop = FALSE]
  pick <<- c(pick, head(rows$design, 2L))
}
for (fam in c("ridge", "prior_unif")) {
  add_block(tab[tab$beta_family == fam & ada_better & tab$ada_rev_tw >= 0.5, ], "ada_rev_tw")
}
add_block(tab[tab$beta_family %in% c("sparse_norm", "sparse_unif") & ada_better, ], "ada_badtw_null")
add_block(tab[tab$origin == "sign" & ada_better & tab$ada_rev_tw >= 0.5, ], "ada_rev_tw")
if (length(pick) < n_pilot) {
  rest <- setdiff(cand$design, pick)
  pick <- c(pick, head(rest, n_pilot - length(pick)))
}
psel <- tab[match(pick, tab$design), ]
add("Pilot designs", show(psel))
writeLines(out, file.path(out_dir, "screen_tables.md"))

pilot <- lapply(seq_len(nrow(psel)), function(i) {
  r <- psel[i, ]
  tk <- cfg$tasks[[r$task]]
  stopifnot(tk$task == r$task)
  dd <- tk$designs[[which(vapply(tk$designs, `[[`, "", "name") == r$design)]]
  src <- cfg$sources[[r$source]]
  c(dd, list(Sigma = src$Sigma, R = src$R, beta_raw = tk$beta_raw, source = r$source,
    beta_family = r$beta_family, draw = r$draw, task = r$task,
    file_id = sprintf("p%02d_%s", i, gsub("[^A-Za-z0-9]+", "_", sub("^[a-z]+:[a-z]+:", "", r$design)))))
})
names(pilot) <- vapply(pilot, `[[`, "", "file_id")
saveRDS(pilot, file.path(out_dir, "pilot_designs.rds"))
cat(length(pilot), "pilot designs:\n")
print(psel[, c("design", "ada_rpe", "uni_rpe", "ada_rev", "ada_rev_tw", "ada_bad_tw")])
