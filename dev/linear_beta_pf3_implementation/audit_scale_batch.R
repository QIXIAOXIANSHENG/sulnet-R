## Run the frozen endpoint audit without its shared summary step.
## Suitable for disjoint parallel ranges while primary results are arriving.
for (expression in parse("dev/linear_beta_pf3_implementation/audit_scale_boundaries.R")) {
  if (is.call(expression) && identical(expression[[1L]], as.name("<-")) &&
      identical(expression[[2L]], as.name("files"))) break
  eval(expression, envir = .GlobalEnv)
}
