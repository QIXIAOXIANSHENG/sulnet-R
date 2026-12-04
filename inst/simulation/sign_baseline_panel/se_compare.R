## Run on Argon from ~/sulnet/sign_panel after the rashomon study:
##   ./r.sh se_compare.R
## Compare suni2D's per-observation CV SE (archived Rset$ref_se at the tau = 0
## endpoint minimum) with the fold-level SE of standalone adalasso_uni at its own
## minimum, same replicate and folds.
files <- list.files("results/rashomon", pattern = "rds$", full.names = TRUE)
out <- do.call(rbind, parallel::mclapply(files, function(f) {
  r <- readRDS(f)
  if (r$kind != "main") return(NULL)
  a <- readRDS(file.path("~/sulnet/sign_rashomon/results/reps", basename(f)))
  if (is.null(a$Rset) || !isTRUE(a$Rset[["ref_is_ada"]] == 1)) return(NULL)
  cu <- r$cuts
  data.frame(id = r$id, rep = r$rep, suni_cvm = a$Rset[["ref_cvm"]], suni_se = a$Rset[["ref_se"]],
    ada_cvm = cu$min[cu$baseline == "adalasso_uni"], ada_se = cu$se[cu$baseline == "adalasso_uni"],
    lasso_se = cu$se[cu$baseline == "lasso"])
}, mc.cores = 8))
out$ratio <- out$suni_se / out$ada_se
cat(nrow(out), "replicates with the tau = 0 endpoint as reference\n")
print(summary(out$ratio))
print(aggregate(cbind(ratio, suni_se, ada_se, cvm_diff = suni_cvm - ada_cvm) ~ id, out, median), digits = 3)
write.csv(out, gzfile("results/rashomon_se_compare.csv.gz"), row.names = FALSE)
