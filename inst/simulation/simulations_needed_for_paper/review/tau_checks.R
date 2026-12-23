## Run from simulations_needed_for_paper. No additional data are generated.
## Rscript review/tau_checks.R
## Add "replay" to run the two targeted checks with sulnet 0.5.2.
suppressPackageStartupMessages(library(Matrix))
PAPER_COMMON_DIR <- normalizePath("common/linear")
source(file.path(PAPER_COMMON_DIR, "paper_lib.R"))
source(file.path(PAPER_COMMON_DIR, "designs.R"))
source(file.path(PAPER_COMMON_DIR, "summary_lib.R"))
studies <- c("study1_benchmarks", "study2_sensitivity", "study3_incorrect_priors",
             "study4_informative_priors", "study5_rashomon")
dirs <- file.path(studies, "linear")
load_tasks <- function(i) {
  e <- new.env()
  e$STUDY_DIR <- dirs[i]
  sys.source(file.path(dirs[i], "tasks.R"), e)
  e
}
records <- function(i) list_reps(file.path(dirs[i], "results", "reps"), prefer_refined = FALSE)

# Count each fit once in its home study, even if reused in other tables.
# Work with the original info rows, including only one L1 fit per direction.
check_setting <- function(files, i) {
  n_single <- n_missing <- n_fits <- 0L
  pairs <- list()
  for (f in files) {
    r <- readRDS(f)
    stopifnot(r$status == "ok")
    for (part in list(if (i <= 2L) r else r$core, r$fits)) {
      if (is.null(part)) next
      x <- part$info
      n_missing <- n_missing + sum(!is.finite(x$cvm))
      inf <- x[x$rule == "tauInf", , drop = FALSE]
      n_fits <- n_fits + nrow(inf)
      stopifnot(all(inf$pen2 == Inf | (inf$n2 == 1L & inf$pen2 == 0)))
      n_single <- n_single + sum(inf$n2 == 1L)
    }
    if (i != 4L || !startsWith(r$setting, "T_")) next
    inf <- r$fits$info
    cf <- as.matrix(r$fits$coef)
    ids <- inf$id[grepl("[.]marg[.]tau0$", inf$id)]
    other <- sub("[.]marg[.]", ".orac.", ids)
    a <- inf[match(ids, inf$id), ]
    b <- inf[match(other, inf$id), ]
    stopifnot(all(a$pen2 == 0), all(b$pen2 == 0), all(a$i1 == b$i1),
              max(abs(a$pen1 - b$pen1)) < 1e-12)
    active <- as.numeric(r$truth$beta) != 0
    # All T_* designs have the same signal pattern within each block of four.
    # Compute population error directly from the equicorrelation matrices.
    risk <- function(key) {
      u <- cf[, key, drop = FALSE]
      D <- u[-1L, , drop = FALSE] - as.numeric(r$truth$beta)
      if (grepl("correlated", r$setting)) {
        sums <- rowsum(D, rep(seq_len(nrow(D) / 10L), each = 10L))
        q <- (colSums(D^2) + colSums(sums^2)) / 2
      } else {
        sums <- rowsum(D[active, , drop = FALSE], rep(1:3, each = 4L))
        q <- colSums(D[!active, , drop = FALSE]^2) +
          (colSums(D[active, , drop = FALSE]^2) + colSums(sums^2)) / 2
      }
      ((u[1L, ] - r$truth$a0)^2 + q) / r$truth$sigma^2
    }
    pairs[[length(pairs) + 1L]] <- data.frame(setting = r$setting, rep = r$rep,
      weights = sub("[.]marg[.]tau0$", "", ids), zeta = a$pen1,
      abs_cv_diff = abs(a$cvm - b$cvm),
      rpe_marg = risk(ids), rpe_orac = risk(other),
      support_marg = colSums(cf[-1L, ids, drop = FALSE] != 0),
      support_orac = colSums(cf[-1L, other, drop = FALSE] != 0), row.names = NULL)
  }
  list(counts = data.frame(study = i, setting = r$setting, files = length(files),
           tauInf_rows = n_fits, tauInf_returned_zero = n_single, missing_cvm_rows = n_missing),
       pairs = do.call(rbind, pairs))
}
checks <- list()
for (i in seq_along(dirs)) {
  message(studies[i])
  checks <- c(checks, lapply(records(i), check_setting, i = i))
}
counts <- do.call(rbind, lapply(checks, "[[", "counts"))
write.csv(counts, "review/tau_counts.csv", row.names = FALSE)
print(aggregate(cbind(files, tauInf_rows, tauInf_returned_zero, missing_cvm_rows) ~ study,
                counts, sum))
pairs <- do.call(rbind, lapply(checks, "[[", "pairs"))
pairs$abs_rpe_diff <- abs(pairs$rpe_marg - pairs$rpe_orac)
pairs <- pairs[order(-pairs$abs_rpe_diff), ]
print(with(pairs, c(pairs = nrow(pairs), max_cv_diff = max(abs_cv_diff),
  rpe_above_001 = sum(abs_rpe_diff > 0.001), rpe_above_01 = sum(abs_rpe_diff > 0.01),
  different_support_size = sum(support_marg != support_orac))))
write.csv(pairs[pairs$abs_rpe_diff > 0.001 | pairs$support_marg != pairs$support_orac, ],
          "review/study4_tau0_flags.csv", row.names = FALSE)

if ("replay" %in% commandArgs(trailingOnly = TRUE)) {
  stopifnot(as.character(packageVersion("sulnet")) == "0.5.2")
  # Replay the CPS singleton with explicit endpoints to check the two CV losses.
  s3 <- load_tasks(3)
  row <- subset(s3$study_settings(), setting == "cps")
  r <- readRDS(records(3)$cps[8L])
  stopifnot(r$rep == 8L)
  d <- real_data(row, r$rep)
  print(subset(r$fits$info, id == "max_sp:true.tauInf"))
  cv <- sulnet::cv.suni2D(d$x, d$y, foldid = d$foldid, method = "zeta_tau",
    beta = as.numeric(r$priors[, "true"]), prior.anchor = "max", sign.penalty = "prior",
    standardize = FALSE, tau = c(Inf, 0))
  print(sel_suni(cv, c("tauInf", "tau0"))$info)

  # Refit the most discrepant pair at its saved zeta and tau = 0 only.
  # This checks numerical accuracy at a fixed penalty, without retuning.
  s4 <- load_tasks(4)
  worst <- pairs[1L, ]
  stopifnot(worst$weights == "L1")
  row <- subset(s4$study_settings(), setting == worst$setting)
  d <- matched_data(row, worst$rep)
  r <- readRDS(records(4)[[worst$setting]][worst$rep])
  stopifnot(r$rep == worst$rep)
  guide_abs <- max(abs(cor(d$x, d$y))) * sd(d$y) / apply(d$x, 2L, sd)
  z <- worst$zeta
  check_coef <- function(cf) {
    residual <- d$y - cf[1L] - drop(d$x %*% cf[-1L])
    score <- drop(crossprod(d$x, residual)) / nrow(d$x) * guide_abs
    kkt <- ifelse(cf[-1L] != 0, abs(score - z * sign(cf[-1L])), pmax(abs(score) - z, 0))
    c(rpe = (cf[1L]^2 + d$truth$quad(matrix(cf[-1L] - d$truth$beta))) / d$truth$sigma^2,
      support = sum(cf[-1L] != 0), max_kkt_over_zeta = max(kkt) / z)
  }
  print(worst)
  for (dir in c("marg", "orac")) {
    key <- paste("L1", dir, "tau0", sep = ".")
    prior <- s4$two_level_prior(sign(d$truth$beta), integer(), 1, dir == "orac")
    fit <- sulnet::suni2D(d$x, d$y, beta = prior(d$x, d$y), method = "zeta_tau",
      standardize = FALSE, prior.anchor = "max", zeta = z, tau = 0,
      eps = 1e-15, maxit = 1e6)
    stopifnot(max(abs(abs(fit$beta) - guide_abs)) < 1e-12)
    message(key)
    print(rbind(saved = check_coef(as.numeric(r$fits$coef[, key])),
                refit = check_coef(c(fit$gamma0[1L, 1L], as.numeric(fit$gamma[[1L]][, 1L])))))
  }
}
