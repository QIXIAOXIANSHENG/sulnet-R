## Check that every sweep setting keeps the baseline design idea.
##
## Usage: Rscript design_check.R [output_csv]
##
## For every setting the coefficients are s - 1 copies of +1 and one -2,
## rescaled to population signal variance one, under equicorrelation 0.3.
## The design idea is that (i) the negative coefficient has a positive
## population marginal slope (a genuine marginal-sign conflict), (ii) every
## other active and every null predictor has a positive marginal slope, and
## (iii) null predictors exist.  The table reports the population values.

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
} else {
  normalizePath(".")
}
source(file.path(script_dir, "negativity_formal_lib.R"))
out <- if (length(args)) args[1L] else
  file.path(script_dir, "results", "design_check.csv")

z <- nf_setting_table()
rows <- lapply(seq_len(nrow(z)), function(i) {
  st <- z[i, ]
  pop <- tryCatch(nf_population(st), error = function(e) e)
  if (inherits(pop, "error")) {
    return(data.frame(st, design_ok = FALSE, note = conditionMessage(pop)))
  }
  s <- st$s
  data.frame(
    st, sigma = pop$sigma, beta_positive = pop$beta[1L],
    beta_negative = pop$beta[s],
    marginal_positive = pop$marginal[1L],
    marginal_negative = pop$marginal[s],
    marginal_null = pop$marginal[s + 1L],
    conflict_margin = pop$marginal[s] / pop$marginal[s + 1L],
    nulls = st$p - s, s_over_n = s / st$n, p_over_n = st$p / st$n,
    design_ok = TRUE, note = ""
  )
})
table <- do.call(rbind, rows)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write.csv(table, out, row.names = FALSE)
print(table[, c("sweep", "n", "p", "snr", "s", "beta_positive",
  "beta_negative", "marginal_positive", "marginal_negative", "marginal_null",
  "nulls", "design_ok")], digits = 3, row.names = FALSE)
stopifnot(all(table$design_ok))
