## Numerical follow-up. Run from simulations_needed_for_paper with the same library.
## Rscript common/linear/refine_linear.R <shard> <shards> <workers> [output] [regex]
## Source RDS files stay under results/reps. Write independent complete replacements
## under output/<study>/refined/<setting> or directly into results/refined.
suppressPackageStartupMessages({
  library(Matrix)
  library(glmnet)
  library(uniLasso)
  library(sulnet)
})
PAPER_COMMON_DIR <- normalizePath("common/linear")
source("common/linear/paper_lib.R")
source("common/linear/designs.R")
stopifnot(as.character(packageVersion("sulnet")) == "0.5.2",
          as.character(packageVersion("glmnet")) == "5.2",
          as.character(packageVersion("uniLasso")) == "2.11")
dirs <- c("study1_benchmarks", "study2_sensitivity", "study3_incorrect_priors",
          "study4_informative_priors", "study5_rashomon")
studies <- lapply(dirs, function(dir) {
  e <- new.env(parent = globalenv())
  e$STUDY_DIR <- file.path(dir, "linear")
  sys.source(file.path(e$STUDY_DIR, "tasks.R"), e)
  e$settings <- e$study_settings()
  e
})

get_data <- function(i, e, row, b) {
  if (i == 1L) return(switch(row$gen, lt = lt_data(row, b),
                              b1 = b1_data(row, b), b2 = b2_data(row, b)))
  if (i == 5L) {
    des <- e$design_of(row$setting)
    d <- e$design_data(des, b, des$seed)
    d$uni_slope <- first_uni(d$x, d$y)
    blk <- d$blk
    d$truth <- list(beta = d$beta, sigma = d$sigma, a0 = 0,
                    quad = function(D) e$quad_form(D, blk), conflict = d$conflict)
    return(d)
  }
  if (identical(row$kind, "real")) real_data(row, b) else matched_data(row, b)
}

# Explicit constrained CV is required only where the full grid collapsed.
# Supplying the endpoints together keeps the fold-level hard constraint explicit.
fix_hard <- function(part, r, d, e) {
  j <- which(part$info$rule == "tauInf" & part$info$pen2 == 0)
  if (!length(j)) return(part)
  stopifnot(all(part$info$n2[j] == 1L))
  cf <- as.matrix(part$coef)
  for (k in j) {
    m <- part$info$method[k]
    pr <- NULL
    if (startsWith(m, "suni_")) {
      beta <- SUNI_GUIDES[[sub("^suni_", "", m)]]
      cv <- fit_suni_cv(d$x, d$y, d$foldid, beta, list(tau = c(Inf, 0)))
    } else {
      lab <- strsplit(m, ":", fixed = TRUE)[[1L]]
      pr <- as.numeric(r$priors[, lab[2]])
      extra <- list(prior.anchor = if (lab[1] == "sign") "median" else "max",
                    tau = c(Inf, 0))
      if (lab[1] == "max_sp") extra$sign.penalty <- "prior"
      cv <- if (lab[1] == "sign") {
        cv_suni_foldprior(d$x, d$y, d$foldid, e$sign_prior_fun(pr), extra)
      } else fit_suni_cv(d$x, d$y, d$foldid, pr, extra)
    }
    sel <- sel_suni(cv, "tauInf")
    id <- part$info$id[k]
    z <- part$info[part$info$id == paste0(m, ".tau0"), ]
    stopifnot(nrow(z) == 1L, abs(cv$zeta[z$i1] - z$pen1) < 1e-9 * max(1, z$pen1),
              is.infinite(sel$info$pen2), is.finite(sel$info$cvm))
    part$info[k, names(sel$info)] <- sel$info
    cf[, id] <- sel$coef[, 1]
    part$metrics[id, ] <- eval_coef(sel$coef, d$truth, pr = pr)[1L, colnames(part$metrics)]
    part$suni[[m]]$hard_endpoint_separate <- TRUE
    part$suni[[m]]$hard_zero_cv_diff <- cv$cvm[2L, z$i1] - z$cvm
  }
  part$coef <- sparse_coef(cf)
  part
}

# Keep CV scores, tuning rules, and selected penalties exactly as saved.
# Re-solve each distinct selected cell directly at higher precision. At zero,
# sign reversal leaves the objective invariant, so solve once for both directions.
tight_4b <- function(r, d, e) {
  x <- d$x
  y <- d$y
  st <- sign(d$truth$beta)
  inf <- r$fits$info
  cf <- as.matrix(r$fits$coef)
  original <- cf
  saved <- new.env(parent = emptyenv())
  diag <- list()
  for (m in unique(inf$method)) {
    words <- strsplit(m, ".", fixed = TRUE)[[1]]
    gkey <- if (length(words) == 2L) "equal" else words[1]
    G <- if (gkey == "equal") integer(0) else r$G[[gkey]]
    level <- words[length(words)-1L]
    oracle <- tail(words, 1L) == "orac"
    prior <- e$two_level_prior(st, G, r$L[[level]], oracle)(x, y)
    for (k in which(inf$method == m)) {
      z <- inf$pen1[k]
      t <- inf$pen2[k]
      id <- inf$id[k]
      key <- paste(gkey, level, if (t == 0) "zero" else tail(words, 1L),
                   inf$i1[k], sprintf("%.17g", t))
      if (is.null(saved[[key]])) {
        fit <- sulnet::suni2D(x, y, beta = prior, method = "zeta_tau", standardize = FALSE,
          prior.anchor = "max", zeta = z, tau = t, eps = 1e-14, maxit = 2000000L)
        v <- c(fit$gamma0[1, 1], as.numeric(fit$gamma[[1]][, 1]))
        stopifnot(all(is.finite(v)), fit$jerr == 0)
        score <- drop(crossprod(x, y - v[1] - drop(x %*% v[-1]))) * fit$beta / nrow(x)
        theta <- v[-1] * sign(fit$beta)
        res <- ifelse(theta > 0, abs(score - z),
                      ifelse(theta < 0, abs(score + z + t), pmax(0, score - z, -score - z - t)))
        saved[[key]] <- list(coef = v, z = z, kkt = max(res) / z)
      }
      ans <- saved[[key]]
      stopifnot(abs(z - ans$z) < 1e-12)
      cf[, id] <- ans$coef
      inf$n_twist[k] <- sum(ans$coef[-1] * prior < 0)
      diag[[id]] <- c(kkt_over_zeta = ans$kkt, max_coef_change = max(abs(original[, id] - ans$coef)))
    }
  }
  r$fits$info <- inf
  r$fits$coef <- sparse_coef(cf)
  r$numerics$precision <- do.call(rbind, diag)
  # L1 was fitted once and scored against every G row.
  ids <- rownames(r$fits$metrics)
  for (g in names(r$G)) {
    subids <- ids[startsWith(ids, paste0(g, "."))]
    keys <- sub("^[^.]+\\.(L1\\.)", "\\1", subids)
    r$fits$metrics[subids, ] <- eval_coef(cf[, keys, drop = FALSE], d$truth, G = r$G[[g]])
  }
  r
}

# Extend the original log spacing. Record a separate sensitivity analysis.
extend_m4 <- function(r, d) {
  lapply(setNames(names(SUNI_GUIDES), names(SUNI_GUIDES)), function(g) {
    m <- paste0("suni_", g)
    info <- r$info[r$info$method == m & r$info$rule == "min", ]
    zmax <- info$pen1 / (1e-4)^((info$i1 - 1) / (info$n1 - 1))
    z <- zmax * (1e-4)^((0:149) / 99)
    cv <- fit_suni_cv(d$x, d$y, d$foldid, SUNI_GUIDES[[g]], list(zeta = z))
    sel <- sel_suni(cv)
    list(info = sel$info, metrics = eval_coef(sel$coef, d$truth), coef = sparse_coef(sel$coef))
  })
}
extend_region <- function(r, d, e) {
  # The plain and oracle directions have equal magnitudes. Each uses its own
  # numerical zeta path. The loss reference always comes from the plain grid.
  z <- e$extend_zeta(r$main$grid$zeta, 1e-8)
  cv <- fit_suni_cv(d$x, d$y, d$foldid, extra = list(zeta = z,
                     tau.grid = "negative_threshold", ntau = 20L))
  a <- e$analyze_suni(cv, d)
  stopifnot(max(abs(a$grid$cvm[seq_len(r$long$nzeta), ] - r$long$plain$grid$cvm)) < 1e-7)
  pr <- function(xx, yy) {
    s <- sign(d$beta)
    corxy <- drop(cor(xx, yy))
    ifelse(s == 0, sign(corxy), s) * abs(corxy)
  }
  cp <- e$cv_suni_prior2(d$x, d$y, d$foldid, pr, extend_to = 1e-8)
  ap <- e$analyze_suni(cp, d, list(cvm = a$Rset[["ref_cvm"]], se = a$Rset[["ref_se"]],
                                   ref_is_ada = a$Rset[["ref_is_ada"]]))
  strip <- function(an) an[c("rules", "Rset", "rule_coef", "W")]
  list(plain = strip(a), prior = strip(ap), nzeta = length(z), ratio = min(z)/max(z))
}

refine_one <- function(src) {
  r <- readRDS(src)
  i <- match(r$study, dirs)
  e <- studies[[i]]
  row <- e$settings[e$settings$setting == r$setting, ]
  stopifnot(nrow(row) == 1L, r$status == "ok", is.null(r$numerics))
  start <- proc.time()[[3]]
  warns <- character()
  r$numerics <- list(version = 1L, source = unname(tools::md5sum(src)), versions = versions())
  out <- withCallingHandlers(with_glmnet_control({
    d <- get_data(i, e, row, r$rep)
    stopifnot(all(d$truth$beta == as.numeric(r$truth$beta)), d$truth$sigma == r$truth$sigma)
    if (i < 3L) r <- fix_hard(r, r, d, e)
    if (!is.null(r$core)) r$core <- fix_hard(r$core, r, d, e)
    if (!is.null(r$fits)) r$fits <- fix_hard(r$fits, r, d, e)
    if (i == 4L && row$part == "B") r <- tight_4b(r, d, e)
    if (i == 1L && r$setting == "M4") r$numerics$long <- extend_m4(r, d)
    if (i == 5L) r$numerics$deep <- extend_region(r, d, e)
    r
  }), warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  out$numerics$warnings <- unique(warns)
  out$numerics$seconds <- proc.time()[[3]] - start
  out
}

args <- commandArgs(TRUE)
shard <- as.integer(args[1]); shards <- as.integer(args[2]); cores <- as.integer(args[3])
stopifnot(shard >= 1L, shard <= shards, cores > 0L)
out <- if (length(args) >= 4 && args[4] != "-") args[4] else ""
# The task manifest is frozen against the uncorrected run.
targets <- read.csv("common/linear/refine_tasks.csv", stringsAsFactors = FALSE)
if (length(args) >= 5L) targets <- targets[grepl(args[5], targets$file), , drop = FALSE]
targets <- targets[(seq_len(nrow(targets)) - 1L) %% shards == shard - 1L, , drop = FALSE]
worker <- function(j) {
  src <- targets$file[j]
  dest <- if (!nzchar(out)) sub("/reps/", "/refined/", src) else
    file.path(out, sub("/linear/results/reps/", "/refined/", src))
  if (file.exists(dest)) return("exists")
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tryCatch({
    result <- refine_one(src)
    tmp <- paste0(dest, ".tmp", Sys.getpid())
    saveRDS(result, tmp)
    stopifnot(file.rename(tmp, dest))
    "ok"
  }, error = function(err) {
    message(src, " ERROR ", conditionMessage(err))
    "error"
  })
}
if (nrow(targets)) {
  ans <- unlist(parallel::mclapply(seq_len(nrow(targets)), worker, mc.cores = cores,
                                    mc.preschedule = FALSE))
  print(table(ans))
  if (length(ans) != nrow(targets) || any(!ans %in% c("ok", "exists"))) quit(status = 1L)
}
