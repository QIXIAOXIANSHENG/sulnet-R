## Study 4 (benefits of informative priors): task definitions for
## common/linear/run_linear.R. See README.md in this folder.
##
## 4A  How much are correct directions worth? (settings "A_*")
##   Designs: B5 (clean_aligned), B6 (clean_conflict), B6c (correlated_conflict)
##   at n = 200, p = 500, SNR 3 (the Study 2 baseline data, whose core panel
##   is reused), and BostonHousing2 rows with the sparse semi-synthetic truth
##   (253 training rows, 12 predictors, 8 signals; data seed 91e6 + rep of
##   sign_prior_robustness, core panel fitted here).
##   Oracle directions on a random 0, 25, 50, 75, 100% of the signals, nested:
##   one random ordering of the signals per replicate (seed 41e6 + rep;
##   Boston 91e6 + 7e5 + rep), the first round(c * s) covered.
##   Interface "sign" (directions only): prior d_j |cor(x_j, y)|, sample
##   marginal direction where no sign is given, recomputed in every training
##   fold, prior.anchor = "median" (the marginal magnitudes are kept; at
##   tau = 0 the weights are the univariate ones). cov0 is univariate SUNI.
##   B6/B6c: "target" gives the correct directions of the three signals whose
##   population marginal sign is wrong (compare with cov25, also 3 signals).
##   Boston: "domain" = the documented domain signs (10 labels), with the
##   sign, max and max_sp interfaces of Study 3.
## 4B  How much is imperfect knowledge of predictor relevance worth?
##   (settings "T_*", Theorem 4 of the manuscript, thm:favored)
##   Designs: B6, B6c, B5 at p = 500, and B6 at p = 250, 1000, 2000 (a subset
##   of the information rows). Data = the Study 2 settings with those p.
##   Every predictor gets a standardized prior with magnitude L on the favored
##   set G and 1 elsewhere, L in {1, sqrt(log p), 2 sqrt(log p)}, and a
##   direction: "marg" = the sample marginal sign, "orac" = the true sign on
##   the signals and the marginal sign on the nulls; directions are
##   recomputed in every training fold; prior.anchor = "max" (Algorithm 2), so
##   the guides are B L on G and B elsewhere (B = max |cor|). G is drawn per
##   replicate before the response is used (seed 42e6 + rep): random orderings
##   of the signals and of the nulls, G = the first a signals and b nulls
##   (nested across rows); the same G and directions for every L. L = 1 does
##   not depend on G (one fit, evaluated against every row's G).
##   Rules per fit include tau0, the matching tau = 0 fit with the same
##   baseline weights.

STUDY4_REPS <- 1:200
COVERAGE <- c(cov25 = 0.25, cov50 = 0.5, cov75 = 0.75, cov100 = 1)
G_ROWS <- list(r12_0 = c(12, 0), r12_6 = c(12, 6), r12_12 = c(12, 12),
  r10_0 = c(10, 0), r10_12 = c(10, 12), r6_0 = c(6, 0), r6_6 = c(6, 6),
  r0_12 = c(0, 12))
G_ROWS_PSWEEP <- c("r12_0", "r12_12", "r10_12", "r6_0", "r0_12")

study_settings <- function() {
  a <- data.frame(
    setting = c("A_B5_clean_aligned", "A_B6_clean_conflict",
      "A_B6c_correlated_conflict", "A_boston"),
    part = "A", kind = c("matched", "matched", "matched", "real"),
    covariance = c("clean", "clean", "correlated", NA),
    pattern = c("aligned", "conflict", "conflict", NA),
    dataset = c(NA, NA, NA, "BostonHousing2"), seed = c(NA, NA, NA, 91e6),
    p = 500L, stringsAsFactors = FALSE)
  t <- data.frame(
    setting = c("T_B6_clean_conflict", "T_B6c_correlated_conflict", "T_B5_clean_aligned",
      "T_B6_clean_conflict_p250", "T_B6_clean_conflict_p1000",
      "T_B6_clean_conflict_p2000"),
    part = "B", kind = "matched",
    covariance = c("clean", "correlated", "clean", "clean", "clean", "clean"),
    pattern = c("conflict", "conflict", "aligned", "conflict", "conflict", "conflict"),
    dataset = NA, seed = NA, p = c(500L, 500L, 500L, 250L, 1000L, 2000L),
    stringsAsFactors = FALSE)
  st <- rbind(a, t)
  st$n <- 200L
  st$snr <- 3
  st$k <- 3L
  st$rows <- ifelse(st$part == "B" & st$p != 500L, "psweep", "all")
  st$cost <- ifelse(st$part == "A", ifelse(st$kind == "real", 30, 150),
    ifelse(st$rows == "all", 700, 400 * (st$p / 500)^1.2))
  for (j in which(st$kind == "real")) {
    dat <- real_designs()[[st$dataset[j]]]
    st$n[j] <- nrow(dat$x) %/% 2L
    st$p[j] <- ncol(dat$x)
    st$snr[j] <- var(drop(dat$x %*% dat$beta)) / dat$sigma^2
    st$k[j] <- NA_integer_
  }
  st
}

study_reps <- function(row) STUDY4_REPS

sign_prior_fun <- function(s) {
  function(x, y) {
    r <- suppressWarnings(drop(stats::cor(x, y)))
    r[!is.finite(r)] <- 0
    ifelse(s != 0, s, sign(r)) * abs(r)
  }
}

## eval + selections of a list of named suni2D selection sets
collect_sets <- function(sets, d, prs = NULL, Gs = NULL) {
  a <- assemble(lapply(sets, `[`, c("coef", "info")), ncol(d$x))
  metrics <- do.call(rbind, lapply(names(sets), function(nm) {
    cf <- sets[[nm]]$coef
    colnames(cf) <- paste(nm, colnames(cf), sep = ".")
    eval_coef(cf, d$truth, pr = prs[[nm]], G = Gs[[nm]])
  }))
  list(metrics = metrics, info = a$info, coef = sparse_coef(a$coef),
    suni = lapply(lapply(sets, `[[`, "diag"), suni_diag_summary, truth = d$truth))
}

## ------------------------------------------------------------ 4A
run_coverage <- function(row, rep, d) {
  st <- sign(d$truth$beta)
  S <- which(st != 0)
  set.seed(if (row$kind == "real") row$seed + 7e5 + rep else 41e6 + rep)
  ord <- S[sample.int(length(S))]
  pri <- list(cov0 = double(length(st)))
  for (nm in names(COVERAGE)) {
    cov <- ord[seq_len(round(COVERAGE[[nm]] * length(S)))]
    pri[[nm]] <- replace(double(length(st)), cov, st[cov])
  }
  if (length(d$truth$conflict) && row$kind == "matched") {
    pri$target <- replace(double(length(st)), d$truth$conflict, st[d$truth$conflict])
  }
  rec <- new_recorder()
  sets <- list()
  prs <- list()
  for (nm in names(pri)) {
    name <- paste("sign", nm, sep = ":")
    pr <- pri[[nm]]
    s <- record(rec, name, sel_suni(cv_suni_foldprior(d$x, d$y, d$foldid,
      sign_prior_fun(pr), list(prior.anchor = "median"))))
    if (!is.null(s)) {
      sets[[name]] <- s
      prs[[name]] <- pr
    }
  }
  if (row$kind == "real") {
    dom <- as.numeric(d$truth$theory_prior)
    pri$domain <- dom
    for (ifc in c("sign", "max", "max_sp")) {
      name <- paste(ifc, "domain", sep = ":")
      fun <- switch(ifc,
        sign = function() cv_suni_foldprior(d$x, d$y, d$foldid, sign_prior_fun(dom),
          list(prior.anchor = "median")),
        max = function() fit_suni_cv(d$x, d$y, d$foldid, beta = dom,
          extra = list(prior.anchor = "max")),
        max_sp = function() fit_suni_cv(d$x, d$y, d$foldid, beta = dom,
          extra = list(prior.anchor = "max", sign.penalty = "prior")))
      s <- record(rec, name, sel_suni(fun()))
      if (!is.null(s)) {
        sets[[name]] <- s
        prs[[name]] <- dom
      }
    }
  }
  fits <- collect_sets(sets, d, prs = prs)
  core <- NULL
  if (row$kind == "real") core <- panel_result(fit_panel(d$x, d$y, d$foldid), d$truth)
  list(fits = fits, core = core, order = ord,
    priors = Matrix::Matrix(do.call(cbind, pri), sparse = TRUE),
    truth = truth_summary(d$truth), seconds = rec$seconds, warnings = rec$warnings,
    errors = rec$errors)
}

## ------------------------------------------------------------ 4B
two_level_prior <- function(st, G, L, oracle) {
  m <- rep(1, length(st))
  m[G] <- L
  function(x, y) {
    r <- suppressWarnings(drop(stats::cor(x, y)))
    r[!is.finite(r)] <- 0
    dir <- sign(r)
    dir[dir == 0] <- 1
    if (oracle) dir[st != 0] <- st[st != 0]
    dir * m
  }
}
## Realized relative guide magnitudes on the standardized scale (should be L)
guide_ratio <- function(guide, x, y, G) {
  g <- abs(guide) * apply(x, 2L, stats::sd) / stats::sd(y)
  inG <- seq_along(g) %in% G
  c(ratio = if (any(inG) && any(!inG)) stats::median(g[inG]) / stats::median(g[!inG]) else NA,
    spread_in = if (any(inG)) diff(range(g[inG])) / stats::median(g[inG]) else NA,
    spread_out = diff(range(g[!inG])) / stats::median(g[!inG]))
}

run_theorem4 <- function(row, rep, d) {
  st <- sign(d$truth$beta)
  p <- length(st)
  S <- which(st != 0)
  N <- which(st == 0)
  set.seed(42e6 + rep)
  permS <- S[sample.int(length(S))]
  permN <- N[sample.int(length(N))]
  rows <- if (row$rows == "all") names(G_ROWS) else G_ROWS_PSWEEP
  Gs <- lapply(G_ROWS[rows], function(ab) c(permS[seq_len(ab[1])], permN[seq_len(ab[2])]))
  Ls <- c(L1 = 1, L2 = sqrt(log(p)), L3 = 2 * sqrt(log(p)))
  rec <- new_recorder()
  sets <- list()
  ratios <- list()
  fit_one <- function(name, G, L, dir) {
    s <- record(rec, name, sel_suni(cv_suni_foldprior(d$x, d$y, d$foldid,
      two_level_prior(st, G, L, dir == "orac"), list(prior.anchor = "max"))))
    if (!is.null(s)) {
      sets[[name]] <<- s
      ratios[[name]] <<- c(L = L, guide_ratio(s$diag$guide, d$x, d$y, G))
    }
  }
  for (dir in c("marg", "orac")) {
    fit_one(paste("L1", dir, sep = "."), integer(0), 1, dir)
    for (r in rows) {
      for (l in c("L2", "L3")) fit_one(paste(r, l, dir, sep = "."), Gs[[r]], Ls[[l]], dir)
    }
  }
  ## the L = 1 fits evaluated against every row's G
  ev <- list()
  for (nm in names(sets)) {
    parts <- strsplit(nm, ".", fixed = TRUE)[[1]]
    targets <- if (parts[1] == "L1") rows else parts[1]
    for (r in targets) {
      cf <- sets[[nm]]$coef
      lab <- if (parts[1] == "L1") paste(r, nm, sep = ".") else nm
      colnames(cf) <- paste(lab, colnames(cf), sep = ".")
      ev[[lab]] <- eval_coef(cf, d$truth, G = Gs[[r]])
    }
  }
  a <- assemble(lapply(sets, `[`, c("coef", "info")), p)
  list(fits = list(metrics = do.call(rbind, ev), info = a$info, coef = sparse_coef(a$coef),
    suni = lapply(lapply(sets, `[[`, "diag"), suni_diag_summary, truth = d$truth)),
    G = Gs, L = Ls, ratios = do.call(rbind, ratios), truth = truth_summary(d$truth),
    seconds = rec$seconds, warnings = rec$warnings, errors = rec$errors)
}

run_task <- function(row, rep) {
  d <- if (row$kind == "real") real_data(row, rep) else matched_data(row, rep)
  with_glmnet_control(if (row$part == "A") run_coverage(row, rep, d) else
    run_theorem4(row, rep, d))
}
