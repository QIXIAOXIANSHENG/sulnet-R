## Markdown tables for the README from the formal-sweep summary.
##
## Usage: Rscript tables_negativity_formal.R results/formal
##
## Writes results_dir/tables.md: for each sweep, mean population RPE of
## every method (median in brackets for suni2D and lasso), the CV tau
## classes, and paired RPE differences of suni2D against the main
## comparators (mean, SE).

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1L] else "results/formal"
z <- readRDS(file.path(results_dir, "summary.rds"))
mem <- z$memberships
sweep_label <- c(snr = "SNR", n = "n", p = "p", s = "s")

num <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", formatC(signif(x, digits), digits = digits,
    format = "fg", big.mark = ",", flag = "#"))
}
clean <- function(x) sub("[.]$", "", x)
pm <- function(m, s) {
  sprintf("%s%s (%s)", ifelse(m > 0, "+", ""), clean(num(m, 3)),
    clean(num(s, 2)))
}
md <- function(df) {
  out <- c(
    paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---:", ncol(df)), collapse = "|"), "|")
  )
  for (i in seq_len(nrow(df))) {
    out <- c(out, paste0("| ", paste(df[i, ], collapse = " | "), " |"))
  }
  out
}

rpe <- z$method[z$method$criterion == "rpe", ]
get <- function(id, method, col = "mean") {
  rpe[rpe$id == id & rpe$method == method, col]
}
pd <- z$paired[z$paired$criterion == "rpe", ]
pair <- function(id, comp) {
  x <- pd[pd$id == id & pd$comparator == comp, ]
  pm(x$mean_difference, x$se_difference)
}

lines <- character()
for (sw in names(sweep_label)) {
  rows <- mem[mem$sweep == sw, c("id", sw)]
  names(rows)[2L] <- "x"
  rows <- rows[order(rows$x), ]
  rows <- rows[rows$id %in% z$tau$id, ]
  value <- format(rows$x, big.mark = ",", scientific = FALSE, trim = TRUE)
  reps <- z$tau$n_reps[match(rows$id, z$tau$id)]
  a <- data.frame(
    v = value, reps = reps,
    suni2D = sprintf("%s [%s]", clean(num(sapply(rows$id, get, "suni2D"))),
      clean(num(sapply(rows$id, get, "suni2D", "median")))),
    tau0 = clean(num(sapply(rows$id, get, "suni_tau0"))),
    strict = clean(num(sapply(rows$id, get, "suni_strict"))),
    uniLasso = clean(num(sapply(rows$id, get, "uniLasso"))),
    uniLasso_loo = clean(num(sapply(rows$id, get, "uniLasso_loo"))),
    lasso = sprintf("%s [%s]", clean(num(sapply(rows$id, get, "lasso"))),
      clean(num(sapply(rows$id, get, "lasso", "median")))),
    ada1 = clean(num(sapply(rows$id, get, "adalasso_uni"))),
    adag = clean(num(sapply(rows$id, get, "adalasso_uni_gamma"))),
    adal = clean(num(sapply(rows$id, get, "adalasso_lasso"))),
    stringsAsFactors = FALSE
  )
  names(a) <- c(sweep_label[[sw]], "reps", "suni2D [median]",
    "tau = 0 row", "strict row", "uniLasso", "uniLasso LOO",
    "lasso [median]", "adaLasso uni g=1", "adaLasso uni tuned g",
    "adaLasso lasso")
  t <- z$tau[match(rows$id, z$tau$id), ]
  b <- data.frame(
    v = value,
    zero = sprintf("%.2f", t$cv_tau_zero),
    interior = sprintf("%.2f", t$cv_tau_interior),
    strict = sprintf("%.2f", t$cv_tau_strict),
    ratio = clean(num(t$cv_ratio_median_interior, 2)),
    oracle_int = sprintf("%.2f", t$oracle_tau_interior),
    d0 = sapply(rows$id, pair, "suni_tau0"),
    ds = sapply(rows$id, pair, "suni_strict"),
    dg = sapply(rows$id, pair, "adalasso_uni_gamma"),
    dl = sapply(rows$id, pair, "lasso"),
    da = sapply(rows$id, pair, "adalasso_lasso"),
    stringsAsFactors = FALSE
  )
  names(b) <- c(sweep_label[[sw]], "P(tau=0)", "P(interior)", "P(strict)",
    "median tau/zeta (interior)", "oracle interior",
    "vs tau = 0 row", "vs strict row", "vs adaLasso uni tuned g",
    "vs lasso", "vs adaLasso lasso")
  lines <- c(lines, sprintf("### %s sweep", sweep_label[[sw]]), "",
    "Mean population RPE:", "", md(a), "",
    "CV tau choice and paired RPE differences, suni2D minus comparator (SE):",
    "", md(b), "")
}
writeLines(lines, file.path(results_dir, "tables.md"))
message("wrote ", file.path(results_dir, "tables.md"))
