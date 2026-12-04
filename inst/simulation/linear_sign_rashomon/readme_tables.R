## Compact per-setting tables for the README.
## Rscript readme_tables.R [results_dir]  -> results/readme_tables.md
args <- commandArgs(trailingOnly = TRUE)
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "sign_rashomon_settings.R"))
res_dir <- if (length(args) >= 1L) args[1L] else file.path(here, "results")
S <- readRDS(file.path(res_dir, "summary.rds"))
long <- S$long
f <- function(x, d) formatC(x, digits = d, format = "f")
ROWS <- c(
  adalasso_uni = "adalasso_uni (CV min)",
  uniLasso = "uniLasso (CV min)",
  plain_ada05 = "adalasso_uni path, 1/2-SE rule",
  plain_ada1 = "adalasso_uni path, 1-SE rule",
  plain_anch05 = "**suni2D, 1/2-SE rule**",
  plain_anch1 = "**suni2D, 1-SE rule**",
  plain_orc_tw0 = "best signs in 1-SE set, tau = 0 only",
  plain_orc_tw = "best signs in 1-SE set, suni2D grid",
  prior_anch1 = "suni2D + true-sign prior, 1-SE rule")
COLS <- c(rpe = "RPE", rpe_minus_ada0 = "paired RPE difference", rev = "reversed",
  bad_tw = "bad twists", conf_ok = "conflict signs (of 2)", zero = "signals at 0",
  fp = "false pos.")
tab <- function(s) {
  d <- designs[[s]]
  nsig <- sum(sapply(d$blocks, function(b) sum(b$coef != 0)))
  hdr <- c(paste0("| ", s, " | ", paste(COLS, collapse = " | "), " |"),
    paste0("|---|", paste(rep("---:", length(COLS)), collapse = "|"), "|"))
  body <- vapply(names(ROWS), function(k) {
    v <- vapply(names(COLS), function(m) {
      z <- long[long$setting == s & long$method == k & long$metric == m, ]
      if (!nrow(z)) return("")
      if (m %in% c("rpe", "rpe_minus_ada0")) paste0(f(z$mean, 3), " (", f(z$se, 3), ")")
      else f(z$mean, 2)
    }, "")
    paste0("| ", ROWS[[k]], " | ", paste(v, collapse = " | "), " |")
  }, "")
  c(sprintf("**%s** (n = %d, p = %d, SNR %g, %d signals):", s, d$n, d$p, d$snr, nsig), "",
    hdr, body, "")
}
SEL <- intersect(c("mixS_snr5", "mixN_snr5", "mixD_snr5", "mixD_snr10", "mixD_E98_snr5",
  "mixD_snr5_n200", "mixS_snr2", "mixS_snr20"), unique(long$setting))
writeLines(unlist(lapply(SEL, tab)), file.path(res_dir, "readme_tables.md"))
cat("wrote", file.path(res_dir, "readme_tables.md"), "\n")
