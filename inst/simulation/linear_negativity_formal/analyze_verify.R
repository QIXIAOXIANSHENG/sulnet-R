## Grid analysis of the verification scan.
##
## Usage:
##   Rscript analyze_verify.R results/verify
##
## The verification replicates store the complete suni2D CV surface (cvm) and
## the exact population-RPE surface (rpe) on the wide grid.  CV can therefore
## be replayed on any subgrid without refitting: rows are tau values, columns
## zeta values, and a subgrid is a set of rows and columns of the same fits.
## The fold fits are warm-started along the full grid, so a replayed subgrid
## is the selection rule restricted to those cells, not a refit on a coarser
## path; with eps = 1e-12 the two coincide to solver accuracy.
##
## Writes results_dir/subgrid_summary.csv and results_dir/selection_detail.csv.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1L] else "results/verify"
files <- list.files(file.path(results_dir, "reps"), pattern = "[.]rds$",
  full.names = TRUE)
saved <- lapply(files, readRDS)
saved <- saved[!vapply(saved, function(z) is.null(z$details$suni$matrices),
  FALSE)]
if (!length(saved)) stop("no replicate stores the suni2D matrices")
message(length(saved), " replicates with stored surfaces")

m1 <- saved[[1L]]$details$suni$matrices
tau_log <- log10(m1$tau_rel)
zeta_log <- log10(m1$zeta_rel)
ntau <- length(tau_log)
zero_row <- which(m1$tau_rel == 0)
strict_row <- 1L
near <- function(values, targets) {
  unique(vapply(targets, function(t) which.min(abs(values - t)), 0L))
}
all_cols <- seq_along(zeta_log)
old_cols <- which(zeta_log >= -4 - 1e-9)
odd_cols <- seq(1L, length(zeta_log), by = 2L)
positive <- setdiff(seq_len(ntau), zero_row)

## Each subgrid: tau rows (always including exact zero) and zeta columns.
subgrids <- list(
  full = list(rows = seq_len(ntau), cols = all_cols),
  tau_half_decade = list(
    rows = c(near(tau_log[positive], seq(3, -7, by = -0.5)), zero_row),
    cols = all_cols
  ),
  tau_one_decade = list(
    rows = c(near(tau_log[positive], seq(3, -7, by = -1)), zero_row),
    cols = all_cols
  ),
  tau_auto_like = list(
    rows = c(near(tau_log[positive], seq(0, -4, length.out = 10)), zero_row),
    cols = all_cols
  ),
  tau_auto_like_zeta_old = list(
    rows = c(near(tau_log[positive], seq(0, -4, length.out = 10)), zero_row),
    cols = old_cols
  ),
  zeta_old = list(rows = seq_len(ntau), cols = old_cols),
  zeta_half_density = list(rows = seq_len(ntau), cols = odd_cols),
  tau_half_decade_zeta_half = list(
    rows = c(near(tau_log[positive], seq(3, -7, by = -0.5)), zero_row),
    cols = odd_cols
  ),
  tau_up_to_1 = list(
    rows = c(which(tau_log <= 0 & is.finite(tau_log)), zero_row),
    cols = all_cols
  )
)

select <- function(m, rows, cols) {
  cvm <- m$cvm[rows, cols, drop = FALSE]
  k <- which(cvm == min(cvm, na.rm = TRUE), arr.ind = TRUE)
  ## suni2D's tie rule: largest tau, then largest zeta (first column).
  k <- k[order(-m$tau_rel[rows[k[, 1L]]], k[, 2L]), , drop = FALSE][1L, ]
  it <- rows[k[1L]]
  iz <- cols[k[2L]]
  list(it = it, iz = iz, rpe = m$rpe[it, iz], neg = m$negtheta[it, iz],
    tau_rel = m$tau_rel[it], zeta_rel = m$zeta_rel[iz])
}
classify <- function(m, s) {
  if (m$tau_rel[s$it] == 0) "zero" else if (s$neg == 0) "strict" else
    "interior"
}

rows <- list()
detail <- list()
for (name in names(subgrids)) {
  g <- subgrids[[name]]
  res <- lapply(saved, function(z) {
    m <- z$details$suni$matrices
    s <- select(m, g$rows, g$cols)
    s0 <- select(m, zero_row, g$cols)
    ss <- select(m, strict_row, g$cols)
    oracle <- min(m$rpe[g$rows, g$cols], na.rm = TRUE)
    c(
      b = z$b, rpe = s$rpe, rpe_tau0 = s0$rpe, rpe_strict = ss$rpe,
      rpe_ada = z$criteria["adalasso_uni", "rpe"],
      rpe_ada_gamma = z$criteria["adalasso_uni_gamma", "rpe"],
      rpe_unilasso = z$criteria["uniLasso", "rpe"],
      oracle = oracle,
      oracle_tau0 = min(m$rpe[zero_row, g$cols], na.rm = TRUE),
      class_zero = classify(m, s) == "zero",
      class_interior = classify(m, s) == "interior",
      class_strict = classify(m, s) == "strict",
      ratio = m$tau_rel[s$it] / m$zeta_rel[s$iz],
      zeta_end = as.numeric(s$iz == max(g$cols)),
      tau0_zeta_end = as.numeric(s0$iz == max(g$cols))
    )
  })
  res <- do.call(rbind, res)
  detail[[name]] <- data.frame(subgrid = name, res)
  diff <- function(a, b) {
    v <- res[, a] - res[, b]
    c(mean(v), sd(v) / sqrt(length(v)), mean(v < 0))
  }
  d0 <- diff("rpe", "rpe_tau0")
  da <- diff("rpe", "rpe_ada")
  dg <- diff("rpe", "rpe_ada_gamma")
  ds <- diff("rpe", "rpe_strict")
  interior <- res[, "class_interior"] == 1
  rows[[name]] <- data.frame(
    subgrid = name, n_tau = length(g$rows), n_zeta = length(g$cols),
    n_reps = nrow(res),
    rpe = mean(res[, "rpe"]), rpe_se = sd(res[, "rpe"]) / sqrt(nrow(res)),
    rpe_tau0 = mean(res[, "rpe_tau0"]), rpe_strict = mean(res[, "rpe_strict"]),
    diff_tau0 = d0[1L], diff_tau0_se = d0[2L], win_tau0 = d0[3L],
    diff_strict = ds[1L], diff_strict_se = ds[2L],
    diff_ada = da[1L], diff_ada_se = da[2L], win_ada = da[3L],
    diff_ada_gamma = dg[1L], diff_ada_gamma_se = dg[2L], win_ada_gamma = dg[3L],
    p_zero = mean(res[, "class_zero"]), p_interior = mean(interior),
    p_strict = mean(res[, "class_strict"]),
    ratio_median_interior = if (any(interior)) {
      stats::median(res[interior, "ratio"])
    } else NA_real_,
    zeta_end = mean(res[, "zeta_end"]),
    tau0_zeta_end = mean(res[, "tau0_zeta_end"]),
    oracle = mean(res[, "oracle"]), oracle_tau0 = mean(res[, "oracle_tau0"])
  )
}
summary <- do.call(rbind, rows)
rownames(summary) <- NULL
write.csv(summary, file.path(results_dir, "subgrid_summary.csv"),
  row.names = FALSE)
write.csv(do.call(rbind, detail), file.path(results_dir,
  "selection_detail.csv"), row.names = FALSE)
print(summary, digits = 4, row.names = FALSE)
