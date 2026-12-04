## Scaled fallback (prior.control$zero = "scaled") against the formal run -> results/scaled_compare.md
##   Rscript inst/simulation/data_prior_weights/scaled_compare.R   (package root)
## Inputs: results/<study>_formal_rows.csv.gz and results/<study>_scaled_rows.csv.gz
## (collect_prior.R on Argon), results/prior_scale_check_scaled.csv (prior_scale_check.R),
## and the baseline panel (../sign_baseline_panel/results) for the lasso's CV minimum.
## All comparisons use the CV-minimum cell and pair the replicates (splits).
## Classes: L / W / H = lower / within / higher by one paired SE; GM = geometric
## mean over designs of the ratio of mean errors.
HERE <- "inst/simulation/data_prior_weights"
PD <- file.path(HERE, "results")
BP <- "inst/simulation/sign_baseline_panel/results"
rd <- function(f) read.csv(gzfile(f), stringsAsFactors = FALSE)
out <- character()
put <- function(...) out <<- c(out, paste0(...))
md_table <- function(df) {
  df[] <- lapply(df, as.character)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
}
cls <- function(d) { se <- sd(d) / sqrt(length(d)); if (mean(d) < -se) "L" else if (mean(d) > se) "H" else "W" }
lwh <- function(k) sprintf("%d / %d / %d", sum(k == "L"), sum(k == "W"), sum(k == "H"))
gm <- function(r) exp(mean(log(r[is.finite(r) & r > 0])))
cmp <- function(X, a, b, ids) {
  A <- X[X$sel == a & X$id %in% ids, c("id", "rep", "e")]
  B <- X[X$sel == b & X$id %in% ids, c("id", "rep", "e")]
  m <- merge(A, B, by = c("id", "rep"))
  m <- m[is.finite(m$e.x) & is.finite(m$e.y), ]
  if (!nrow(m)) return(NULL)
  do.call(rbind, lapply(split(m, m$id), function(z) data.frame(id = z$id[1], c = cls(z$e.x - z$e.y),
    r = mean(z$e.x) / mean(z$e.y), n = nrow(z))))
}
cd <- function(p) if (is.null(p)) "" else sprintf("%s (%.3f)", lwh(p$c), gm(p$r))
both <- function(study) {
  f <- rd(file.path(PD, paste0(study, "_formal_rows.csv.gz")))
  s <- rd(file.path(PD, paste0(study, "_scaled_rows.csv.gz")))
  cols <- intersect(names(f), names(s))
  X <- rbind(f[cols], s[cols])
  X <- X[X$rule == "min" & is.na(X$error), ]
  stopifnot(!anyDuplicated(X[c("id", "rep", "method")]))
  X$sel <- X$method
  X
}
panel <- function(P, mcol, ecol) {
  P <- P[P$rule == "min" & P[[mcol]] == "lasso", ]
  data.frame(id = P$id, rep = P$rep, sel = "lasso min", e = P[[ecol]])
}
## Study 1
X1 <- both("designed"); X1$e <- X1$rpe
P1 <- rd(file.path(BP, "rashomon_rows.csv.gz")); P1 <- P1[P1$kind == "main", ]
X1 <- rbind(X1[c("id", "rep", "sel", "e")], panel(P1, "method", "rpe"))
ids1 <- unique(X1$id[X1$sel == "uni"])
## Study 2
X2 <- both("semisynth"); X2$e <- X2$err
X2 <- rbind(X2[c("id", "rep", "sel", "e")], panel(rd(file.path(BP, "semisynth22_rows.csv.gz")), "method", "err"))
dsn <- read.csv("inst/sign_prior_data/simulation/results/sim_designs.csv", stringsAsFactors = FALSE)
g2 <- dsn$id[dsn$family == "gaussian" & dsn$level == "real"]
b2 <- dsn$id[dsn$family == "binomial" & dsn$level == "real"]
## Study 3
X3 <- both("robust"); X3$e <- X3$rpe
X3 <- rbind(X3[c("id", "rep", "sel", "e")], panel(rd(file.path(BP, "robust_rows.csv.gz")), "fit", "rpe"))
D3 <- c("m1_snr1", "m1", "m6", "m6_snr10", "boston", "cps")
## Study 4
X4 <- both("observed")
O <- rd(file.path(BP, "observed_rows.csv.gz"))
X4 <- merge(X4, unique(O[, c("id", "family")]), by = "id")
X4$e <- ifelse(X4$family == "gaussian", X4$mse, X4$misclass)
O <- O[is.na(O$error), ]; O$rep <- O$split
O$e <- ifelse(O$family == "gaussian", O$mse, O$misclass)
X4 <- rbind(X4[c("id", "rep", "sel", "e")], panel(O, "method", "e"))

put("# Scaled fallback against the formal run")
put("")
put("CV minimum, paired replicates. L / W / H: designs where the first fit is lower / within / higher ",
  "than the second by one paired SE; GM: geometric mean over designs of the ratio of mean errors. ",
  "Study 3 'formal designs' are m1 at SNR 1, m6, Boston and CPS; 'new designs' are m1 at SNR 51 and ",
  "m6 at SNR 10, fitted only in the scaled run (no panel baselines there).")
put("")
G <- list(`Study 1 (17)` = list(X1, ids1), `Study 2 Gaussian (51)` = list(X2, g2),
  `Study 2 binary (15)` = list(X2, b2), `Study 3 formal designs (4)` = list(X3, D3[c(1, 3, 5, 6)]),
  `Study 3 new designs (2)` = list(X3, D3[c(2, 4)]), `Study 4 (22)` = list(X4, unique(X4$id)))
CMP <- list(c("suni2D_lasso_scaled", "suni2D_lasso"), c("suni2D_relaxed_scaled", "suni2D_relaxed"),
  c("suni2D_lasso_scaled", "uni"), c("suni2D_relaxed_scaled", "uni"),
  c("suni2D_lasso", "uni"), c("suni2D_relaxed", "uni"),
  c("suni2D_lasso_scaled", "lasso min"), c("suni2D_relaxed_scaled", "lasso min"),
  c("suni2D_lasso", "lasso min"), c("suni2D_relaxed", "lasso min"))
lab <- function(v) sub("suni2D_", "", sub("_scaled", " scaled", v))
res <- do.call(rbind, lapply(CMP, function(cc) data.frame(Comparison = paste(lab(cc[1]), "vs", lab(cc[2])),
  t(vapply(G, function(g) cd(cmp(g[[1]], cc[1], cc[2], g[[2]])), "")), check.names = FALSE)))
put("## S1. Paired comparisons")
put("")
out <- c(out, md_table(res))

put("## S2. Study 3 mean RPE")
put("")
SEL3 <- c("uni", "suni2D_lasso", "suni2D_lasso_scaled", "suni2D_relaxed", "suni2D_relaxed_scaled", "lasso min")
t3 <- do.call(rbind, lapply(D3, function(s) data.frame(Design = s, t(vapply(SEL3, function(v) {
  z <- X3$e[X3$id == s & X3$sel == v]
  if (length(z)) sprintf("%.4f", mean(z)) else ""
}, "")), check.names = FALSE)))
names(t3) <- c("Design", "no prior", "lasso", "lasso scaled", "relaxed", "relaxed scaled", "lasso CV min")
out <- c(out, md_table(t3))
cl3 <- do.call(rbind, lapply(D3, function(s) {
  f <- function(a, b) { p <- cmp(X3, a, b, s); if (is.null(p)) "" else sprintf("%s %.3f", p$c, p$r) }
  data.frame(Design = s, `lasso scaled vs lasso` = f("suni2D_lasso_scaled", "suni2D_lasso"),
    `relaxed scaled vs relaxed` = f("suni2D_relaxed_scaled", "suni2D_relaxed"),
    `lasso scaled vs no prior` = f("suni2D_lasso_scaled", "uni"),
    `relaxed scaled vs no prior` = f("suni2D_relaxed_scaled", "uni"),
    `lasso vs no prior` = f("suni2D_lasso", "uni"), `relaxed vs no prior` = f("suni2D_relaxed", "uni"),
    check.names = FALSE)
}))
put("Class and ratio of mean RPE:")
put("")
out <- c(out, md_table(cl3))

put("## S3. Study 1 per setting, scaled vs unscaled")
put("")
p1 <- cmp(X1, "suni2D_lasso_scaled", "suni2D_lasso", ids1)
p1r <- cmp(X1, "suni2D_relaxed_scaled", "suni2D_relaxed", ids1)
m1 <- merge(p1, p1r, by = "id")
out <- c(out, md_table(data.frame(Setting = m1$id, `lasso scaled / lasso` = sprintf("%s %.3f", m1$c.x, m1$r.x),
  `relaxed scaled / relaxed` = sprintf("%s %.3f", m1$c.y, m1$r.y), check.names = FALSE)))

put("## S4. Dropped predictors above the kept median, unscaled -> scaled")
put("")
put("Mean per replicate over the lasso prior's full-data first stage (prior_scale_check.R). ",
  "Right-sign / wrong-sign: dropped signals whose marginal sign is the true / the wrong one. ",
  "The kept coefficients are identical in the two runs in every replicate.")
put("")
S <- read.csv(file.path(PD, "prior_scale_check_scaled.csv"), stringsAsFactors = FALSE)
stopifnot(all(S$kept_same))
S$grp <- ifelse(S$study == "Study 1", sub("_.*", "", S$id), S$id)
GR <- c("mixS", "mixN", "mixD", D3)
mech <- do.call(rbind, lapply(c("suni2D_lasso", "suni2D_relaxed"), function(v) do.call(rbind, lapply(GR, function(g) {
  z <- S[S$method == v & S$grp == g, ]
  f <- function(a, b) sprintf("%.2f -> %.2f", mean(z[[a]]), mean(z[[b]]))
  data.frame(Prior = lab(v), Design = g, `Dropped right-sign signals` = sprintf("%.2f", mean(z$dropped_ok)),
    `Right-sign above` = f("above_ok", "scaled_above_ok"),
    `Wrong-sign above` = f("above_wrong", "scaled_above_wrong"),
    `Nulls above` = f("above_null", "scaled_above_null"), check.names = FALSE)
}))))
out <- c(out, md_table(mech))

put("## S5. kappa and run time")
put("")
put("kappa is undefined when the first stage keeps no predictor or drops none; the scaled fit ",
  "then equals the unscaled one. Seconds are not comparable across the two runs in Study 3, ",
  "whose scaled run adds the designs m1 and m6_snr10.")
put("")
kap <- do.call(rbind, lapply(c("designed", "semisynth", "robust", "observed"), function(st) {
  s <- rd(file.path(PD, paste0(st, "_scaled_rows.csv.gz")))
  s <- s[s$rule == "min" & grepl("scaled", s$method), ]
  do.call(rbind, lapply(split(s, s$method), function(z) {
    q <- quantile(z$prior_kappa, c(.1, .5, .9), na.rm = TRUE)
    data.frame(Study = st, Prior = lab(z$method[1]), `kappa 10%` = sprintf("%.3f", q[1]),
      `kappa median` = sprintf("%.3f", q[2]), `kappa 90%` = sprintf("%.3f", q[3]),
      `Fits changed (kappa defined)` = sprintf("%.0f%%", 100 * mean(is.finite(z$prior_kappa))),
      `median seconds` = sprintf("%.1f", median(z$seconds)), check.names = FALSE)
  }))
}))
out <- c(out, md_table(kap))
sec <- do.call(rbind, lapply(c("designed", "semisynth", "robust", "observed"), function(st) {
  f <- rd(file.path(PD, paste0(st, "_formal_rows.csv.gz")))
  f <- f[f$rule == "min" & f$method %in% c("uni", "suni2D_lasso", "suni2D_relaxed"), ]
  a <- tapply(f$seconds, f$method, median)
  data.frame(Study = st, `no prior` = sprintf("%.1f", a["uni"]), lasso = sprintf("%.1f", a["suni2D_lasso"]),
    relaxed = sprintf("%.1f", a["suni2D_relaxed"]), check.names = FALSE)
}))
put("Median seconds per fit in the formal run, for reference:")
put("")
out <- c(out, md_table(sec))
writeLines(out, file.path(PD, "scaled_compare.md"))
cat("wrote", file.path(PD, "scaled_compare.md"), "\n")
