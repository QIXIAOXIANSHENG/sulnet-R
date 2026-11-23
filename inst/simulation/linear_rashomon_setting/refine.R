## Sourced by rashomon.R refine, before opening any confirmation seeds.
discovery <- lapply(list.files(file.path(OUT, "screen_n500_noise025"),
                              pattern = "[.]rds$", full.names = TRUE), readRDS)
stopifnot(length(discovery) == 50L)
step <- 10^(5/24)
zr <- unlist(lapply(discovery, function(r) {
  if (r$comparisons$unilasso$event) r$comparisons$unilasso$chosen$zeta / r$scale["zmax"]
}))
tr <- unlist(lapply(discovery, function(r) {
  if (r$comparisons$unilasso$event) r$comparisons$unilasso$chosen$tau / r$scale["tmax"]
}))
bounds <- list(z = range(zr) * c(1/step, step),
               t = c(min(tr[tr > 0])/step, min(1, max(tr)*step)))
## Expand the already saturated tau boundary by one decade; explicitly retain
## tau=0, whose domain boundary cannot be extended towards negative values.
expanded <- initial_rule
expanded$trel <- sort(unique(c(expanded$trel, 10, 1e-6, 1e-7)), decreasing = TRUE)
local_rule <- function(k) {
  list(zrel = sort(unique(c(expanded$zrel, logseq(bounds$z[2], bounds$z[1], k))), decreasing = TRUE),
       trel = sort(unique(c(expanded$trel, logseq(bounds$t[2], bounds$t[1], k))), decreasing = TRUE))
}
rules <- list(initial = initial_rule, expanded = expanded,
              local31 = local_rule(31L), local61 = local_rule(61L), local121 = local_rule(121L))
checks <- list()
for (nm in names(rules)) {
  checks[[nm]] <- run_rep(160001L, -.3, rules[[nm]],
                          file.path(OUT, "refinement", paste0(nm, ".rds")), TRUE,
                          n = 500L, sigma = .25)
}
tab <- do.call(rbind, lapply(names(checks), function(nm) {
  r <- checks[[nm]]
  cbind(grid = nm, nzeta = length(r$rule$zrel), ntau = length(r$rule$trel),
        r$comparisons$unilasso$chosen)
}))
write.csv(tab, file.path(OUT, "refinement", "stability.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
a <- checks$local61$comparisons$unilasso
b <- checks$local121$comparisons$unilasso
stopifnot(a$event, b$event, a$chosen$H == b$chosen$H,
          abs(a$chosen$CV - b$chosen$CV) < 1e-4,
          max(abs(a$coef - b$coef)) < .005)
## A frozen rule contains no truth-based adaptation on confirmation data.
freeze <- list(b2 = -.3, n = 500L, p = 20L, sigma = .25,
               rule = rules$local61, local_bounds = bounds,
               discovery_seeds = 160001:160050, confirmation_seeds = 910001:910500,
               generated_at = format(Sys.time(), tz = "UTC"),
               source_hashes = source_hashes,
               stability = c(CV = abs(a$chosen$CV - b$chosen$CV),
                             coefficient = max(abs(a$coef - b$coef))))
path <- file.path(OUT, "frozen_design.rds")
if (file.exists(path)) {
  old <- readRDS(path)
  stopifnot(identical(old$rule, freeze$rule), old$n == freeze$n,
            old$sigma == freeze$sigma, old$b2 == freeze$b2)
} else saveRDS(freeze, path)
write.csv(data.frame(axis = c(rep("zeta/zmax", length(freeze$rule$zrel)),
                              rep("tau/tmax", length(freeze$rule$trel))),
                     value = c(freeze$rule$zrel, freeze$rule$trel)),
           file.path(OUT, "frozen_grid_relative.csv"), row.names = FALSE)
write.csv(data.frame(file = names(source_hashes), md5 = as.character(source_hashes)),
          file.path(OUT, "method_source_hashes.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
