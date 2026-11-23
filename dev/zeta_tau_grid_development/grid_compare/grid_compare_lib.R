## Comparison of the three zeta-tau grid constructions in
## ../zeta_tau_rectangular_grid.md on the Gaussian sign-conflict design of
## inst/simulation/linear_negativity_formal (equicorrelation rho = 0.3,
## s - 1 coefficients +1 and one -2, signal variance one, sigma^2 = 1/SNR).
##
## Everything is solved by the stand-alone solver zt_cd.c (same update and
## stopping rule as suniZTNETpath; tau = infinity as a hard sign constraint),
## so arbitrary (zeta, tau) pair lists can be fitted with warm starts.  The
## installed sulnet package is not used or modified.
##
## Grids (all share one full-data zeta sequence):
##   rect21  rectangular: 0 + 20 log values from tau_max down to 1e-3 tau_max
##           (full-data grid reused in every fold)
##   frac21  zeta-dependent fractions: 0 + 20 log fractions of
##           (1 + delta) tau_sat(zeta_k), 1 down to 1e-3 (full-data pairs
##           reused in every fold; rows with tau_sat = 0 keep only tau = 0)
##   neg21   negative-threshold scale, M = 20: 0, 19 interior, infinity;
##           each fold builds its own rows from its own tau_sat
##   neg21abs  the same full-data pairs as neg21 reused in every fold
##           (ablation: spacing without the per-fold alignment)
##   neg7    negative-threshold scale with the recommended M = 6
## rect21, frac21 and neg21 have the same budget of 21 tau values per zeta.

GC_RHO <- 0.3
GC_NEG <- 2
GC_FOLDS <- 10L

GC_CONFIG <- list(
  K = 100L, zeta_ratio = 1e-5,
  eps = 1e-12, maxit = 100000000L,
  rect_L = 20L, rect_ratio = 1e-3,
  frac_L = 20L, frac_umin = 1e-3, delta = 1e-6,
  neg_M = 20L, neg_M_small = 6L,
  dense_linear = 40L, dense_log10 = seq(-5, -1.25, by = 0.25)
)
## A pilot showed eps = 1e-10 changes the oracle RPE by ~7% at SNR 1e4 (and
## zeta_ratio = 1e-3 cuts off the good region), hence 1e-12 and 1e-5.
## GC_SMOKE=1 shrinks the zeta path for a quick end-to-end check only.
if (nzchar(Sys.getenv("GC_SMOKE"))) {
  GC_CONFIG$K <- 12L
  GC_CONFIG$zeta_ratio <- 1e-2
}

GC_METHODS <- c("rect21", "frac21", "neg21", "neg21abs", "neg7")

## ---------------------------------------------------------------------------
## Solver
## ---------------------------------------------------------------------------

gc_load_solver <- function(dir) {
  so <- file.path(dir, paste0("zt_cd", .Platform$dynlib.ext))
  if (!file.exists(so)) {
    stop("compile the solver first: R CMD SHLIB zt_cd.c (in ", dir, ")")
  }
  if (!is.loaded("zt_cd")) dyn.load(so)
  invisible(so)
}

gc_solve <- function(fs, zeta, tau, hard, pred, init = NULL,
                     cfg = GC_CONFIG) {
  p <- ncol(fs$Fc)
  if (is.null(init)) init <- matrix(0, p, 0L)
  storage.mode(init) <- "double"
  out <- .Call("zt_cd", fs$Fc, fs$yc, as.double(zeta), as.double(tau),
    as.integer(hard), as.integer(pred), init, rep(1, p), rep(1, p),
    as.double(cfg$eps), as.integer(cfg$maxit))
  if (!all(out$conv == 1L)) {
    warning(sum(out$conv != 1L), " pair(s) hit the pass limit")
  }
  out
}

## ---------------------------------------------------------------------------
## Design (same population as linear_negativity_formal)
## ---------------------------------------------------------------------------

gc_population <- function(setting, rho = GC_RHO, negative = GC_NEG) {
  p <- as.integer(setting$p)
  s <- as.integer(setting$s)
  beta <- double(p)
  beta[seq_len(s)] <- 1
  beta[s] <- -negative
  raw_variance <- (1 - rho) * sum(beta^2) + rho * sum(beta)^2
  beta <- beta / sqrt(raw_variance)
  marginal <- (1 - rho) * beta + rho * sum(beta)
  if (!(marginal[s] > 0 && beta[s] < 0)) stop("no marginal-sign conflict")
  list(beta = beta, marginal = marginal, conflict = s, rho = rho,
    sigma = 1 / sqrt(as.numeric(setting$snr)))
}

gc_draw_data <- function(setting, b) {
  n <- as.integer(setting$n)
  p <- as.integer(setting$p)
  pop <- gc_population(setting)
  set.seed(as.integer(setting$seed) + as.integer(b))
  factor <- rnorm(n)
  z <- matrix(rnorm(n * p), n, p)
  noise <- rnorm(n)
  foldid <- sample(rep(seq_len(GC_FOLDS), length.out = n))
  x <- sqrt(pop$rho) * factor + sqrt(1 - pop$rho) * z
  c(pop, list(x = x, y = drop(x %*% pop$beta) + pop$sigma * noise,
    foldid = foldid))
}

## Population relative prediction error of a + x'gamma (true intercept 0).
gc_rpe <- function(intercept, gamma, d) {
  delta <- as.matrix(gamma) - d$beta
  (intercept^2 + (1 - d$rho) * colSums(delta^2) +
    d$rho * colSums(delta)^2) / d$sigma^2
}

## ---------------------------------------------------------------------------
## First stage and paths
## ---------------------------------------------------------------------------

## Univariate least-squares slopes, as betaFIT; F is returned column-centered
## (F_j = x_j beta_j + beta0_j, so centering removes beta0_j).
gc_first_stage <- function(x, y) {
  n <- nrow(x)
  xm <- colMeans(x)
  ym <- mean(y)
  xc <- x - rep(xm, each = n)
  yc <- y - ym
  beta <- drop(crossprod(xc, yc)) / colSums(xc^2)
  list(beta = beta, xm = xm, ym = ym, n = n, yc = yc,
    Fc = xc * rep(beta, each = n))
}

gc_zeta <- function(fs, cfg = GC_CONFIG) {
  zmax <- max(abs(crossprod(fs$Fc, fs$yc))) / fs$n * (1 + 1e-9)
  zmax * cfg$zeta_ratio^((seq_len(cfg$K) - 1L) / (cfg$K - 1L))
}

## tau = infinity path and the KKT saturation value of every zeta.
gc_nn_path <- function(fs, zeta, cfg = GC_CONFIG) {
  K <- length(zeta)
  fit <- gc_solve(fs, zeta, double(K), rep(1L, K), c(0L, seq_len(K - 1L)),
    cfg = cfg)
  grad <- crossprod(fs$Fc, fs$yc - fs$Fc %*% fit$theta) / fs$n
  tau_sat <- pmax(apply(-grad, 2L, max) - zeta, 0)
  list(theta = fit$theta, tau_sat = tau_sat, npass = sum(fit$npass))
}

## ---------------------------------------------------------------------------
## Grids.  One row per (zeta, tau) pair; rows of one zeta are contiguous with
## decreasing tau; pos = 0 is tau = 0 and larger pos means larger tau; hard
## rows are tau = infinity (tau stored as Inf).
## ---------------------------------------------------------------------------

gc_grid_rect <- function(zeta, tau_sat, cfg = GC_CONFIG) {
  L <- cfg$rect_L
  tmax <- (1 + cfg$delta) * max(tau_sat)
  tv <- if (tmax == 0) 0 else
    c(tmax * cfg$rect_ratio^((seq_len(L) - 1L) / (L - 1L)), 0)
  K <- length(zeta)
  data.frame(k = rep(seq_len(K), each = length(tv)),
    pos = rep(rev(seq_along(tv)) - 1L, K), tau = rep(tv, K), hard = 0L)
}

gc_grid_frac <- function(zeta, tau_sat, cfg = GC_CONFIG) {
  L <- cfg$frac_L
  u <- c(cfg$frac_umin^((seq_len(L) - 1L) / (L - 1L)), 0)
  rows <- lapply(seq_along(zeta), function(k) {
    Tk <- (1 + cfg$delta) * max(tau_sat[k], 0)
    if (Tk == 0) {
      data.frame(k = k, pos = 0L, tau = 0, hard = 0L)
    } else {
      data.frame(k = k, pos = rev(seq_along(u)) - 1L, tau = Tk * u, hard = 0L)
    }
  })
  do.call(rbind, rows)
}

gc_grid_neg <- function(zeta, tau_sat, M, kappa = 1) {
  m <- (M - 1L):0L
  rows <- lapply(seq_along(zeta), function(k) {
    rho <- (1 + kappa * max(tau_sat[k], 0) / zeta[k])^(1 / M)
    data.frame(k = k, pos = c(M, m),
      tau = c(Inf, zeta[k] / kappa * (rho^m - 1)),
      hard = c(1L, rep(0L, M)))
  })
  do.call(rbind, rows)
}

gc_builders <- function(cfg = GC_CONFIG) {
  list(
    rect21 = list(fold = FALSE, build = function(z, ts) gc_grid_rect(z, ts, cfg)),
    frac21 = list(fold = FALSE, build = function(z, ts) gc_grid_frac(z, ts, cfg)),
    neg21 = list(fold = TRUE, build = function(z, ts) gc_grid_neg(z, ts, cfg$neg_M)),
    neg21abs = list(fold = FALSE, build = function(z, ts) gc_grid_neg(z, ts, cfg$neg_M)),
    neg7 = list(fold = TRUE, build = function(z, ts) gc_grid_neg(z, ts, cfg$neg_M_small))
  )
}

## Dense full-data reference grid: every method's tau values plus a linear and
## a logarithmic sweep of [0, tau_sat(zeta_k)], and tau = infinity.
gc_grid_dense <- function(zeta, tau_sat, grids, cfg = GC_CONFIG) {
  lin <- seq_len(cfg$dense_linear) / cfg$dense_linear
  lg <- 10^cfg$dense_log10
  rows <- lapply(seq_along(zeta), function(k) {
    ts <- max(tau_sat[k], 0)
    extra <- unlist(lapply(grids, function(g) g$tau[g$k == k & g$hard == 0L]))
    tv <- sort(unique(c(0, ts * c(lin, lg), extra)), decreasing = TRUE)
    data.frame(k = k, pos = NA_integer_, tau = c(Inf, tv),
      hard = c(1L, rep(0L, length(tv))))
  })
  do.call(rbind, rows)
}

## Fit a grid; the first row of every zeta starts from the tau = infinity
## solution at that zeta (column k of nn_theta), later rows from the row above.
gc_fit_grid <- function(fs, zeta, grid, nn_theta, cfg = GC_CONFIG) {
  L <- nrow(grid)
  first <- !duplicated(grid$k)
  pred <- ifelse(first, -grid$k, seq_len(L) - 1L)
  tau <- ifelse(grid$hard == 1L, 0, grid$tau)
  gc_solve(fs, zeta[grid$k], tau, grid$hard, pred, init = nn_theta, cfg = cfg)
}

## Position of tau between the symmetric (0) and sign-constrained (1) fits on
## the negative-threshold log scale; used to compare locations across grids.
gc_position <- function(tau, zeta, tau_sat) {
  s <- ifelse(is.infinite(tau) | tau >= tau_sat, 1,
    log1p(tau / zeta) / log1p(tau_sat / zeta))
  s[tau_sat <= 0] <- 0
  s
}

## ---------------------------------------------------------------------------
## One replicate
## ---------------------------------------------------------------------------

gc_cv_stats <- function(err, nk) {
  nfolds <- nrow(err)
  cvm <- colSums(nk * err) / sum(nk)
  cvsd <- sqrt(colSums(nk * sweep(err, 2L, cvm)^2) / sum(nk) / (nfolds - 1L))
  list(cvm = cvm, cvsd = cvsd)
}

gc_sign_key <- function(theta) {
  apply(sign(theta), 2L, function(s) {
    paste(c(which(s > 0), -1L, which(s < 0)), collapse = ",")
  })
}

gc_run_rep <- function(setting, b, cfg = GC_CONFIG) {
  t0 <- proc.time()[["elapsed"]]
  if (!is.null(setting$zeta_ratio) && !nzchar(Sys.getenv("GC_SMOKE"))) {
    cfg$zeta_ratio <- setting$zeta_ratio
  }
  d <- gc_draw_data(setting, b)
  n <- nrow(d$x)
  fs <- gc_first_stage(d$x, d$y)
  zeta <- gc_zeta(fs, cfg)
  nn <- gc_nn_path(fs, zeta, cfg)
  K <- length(zeta)
  bld <- gc_builders(cfg)
  grids <- lapply(bld, function(z) z$build(zeta, nn$tau_sat))

  ## full-data fits of every grid
  full <- lapply(grids, function(g) gc_fit_grid(fs, zeta, g, nn$theta, cfg))
  coef_of <- function(theta) {
    gamma <- fs$beta * theta
    list(gamma = gamma, a0 = fs$ym - drop(crossprod(fs$xm, gamma)))
  }
  full_rpe <- lapply(full, function(f) {
    cf <- coef_of(f$theta)
    gc_rpe(cf$a0, cf$gamma, d)
  })

  ## dense reference ("ideal" penalties)
  dense <- gc_grid_dense(zeta, nn$tau_sat, grids, cfg)
  dfit <- gc_fit_grid(fs, zeta, dense, nn$theta, cfg)
  dcf <- coef_of(dfit$theta)
  drpe <- gc_rpe(dcf$a0, dcf$gamma, d)
  dneg <- colSums(dfit$theta < 0)
  i_ideal <- which.min(drpe)
  ideal_class <- if (dense$hard[i_ideal] == 0L && dense$tau[i_ideal] == 0) {
    "zero"
  } else if (dneg[i_ideal] == 0L) "strict" else "interior"
  k_row_min <- function(sel) {
    out <- rep(NA_real_, K)
    v <- tapply(drpe[sel], dense$k[sel], min)
    out[as.integer(names(v))] <- v
    out
  }
  dense_rows <- data.frame(
    k = seq_len(K), zeta = zeta, tau_sat = nn$tau_sat,
    rpe_min = k_row_min(rep(TRUE, nrow(dense))),
    rpe_tau0 = k_row_min(dense$hard == 0L & dense$tau == 0),
    rpe_strict = k_row_min(dense$hard == 1L)
  )

  ## cross-validation
  nfolds <- max(d$foldid)
  nk <- tabulate(d$foldid, nfolds)
  err <- lapply(grids, function(g) matrix(NA_real_, nfolds, nrow(g)))
  npass <- setNames(double(length(bld)), names(bld))
  for (f in seq_len(nfolds)) {
    tr <- d$foldid != f
    fsf <- gc_first_stage(d$x[tr, , drop = FALSE], d$y[tr])
    nnf <- gc_nn_path(fsf, zeta, cfg)
    xv <- d$x[!tr, , drop = FALSE] - rep(fsf$xm, each = sum(!tr))
    for (m in names(bld)) {
      gf <- if (bld[[m]]$fold) bld[[m]]$build(zeta, nnf$tau_sat) else grids[[m]]
      stopifnot(nrow(gf) == nrow(grids[[m]]))
      fit <- gc_fit_grid(fsf, zeta, gf, nnf$theta, cfg)
      npass[[m]] <- npass[[m]] + sum(fit$npass)
      pred <- fsf$ym + xv %*% (fsf$beta * fit$theta)
      err[[m]][f, ] <- colMeans((d$y[!tr] - pred)^2)
    }
  }
  cvs <- lapply(err, gc_cv_stats, nk = nk)

  ## baselines from the exact tau = 0 and tau = infinity rows of neg21
  g21 <- grids$neg21
  r0 <- which(g21$pos == 0L)
  rinf <- which(g21$hard == 1L)
  cv21 <- cvs$neg21
  i0 <- r0[which.min(cv21$cvm[r0])]
  iinf <- rinf[which.min(cv21$cvm[rinf])]
  base_i <- if (cv21$cvm[i0] <= cv21$cvm[iinf]) i0 else iinf
  base_name <- if (base_i == i0) "tau0" else "strict"
  thr_1se <- cv21$cvm[base_i] + cv21$cvsd[base_i]
  theta_base <- full$neg21$theta[, base_i]
  base_sign <- sign(theta_base)
  baseline <- c(
    tau0_cvm = cv21$cvm[i0], tau0_rpe = full_rpe$neg21[i0],
    tau0_k = g21$k[i0],
    strict_cvm = cv21$cvm[iinf], strict_rpe = full_rpe$neg21[iinf],
    strict_k = g21$k[iinf],
    base_is_tau0 = as.numeric(base_i == i0),
    base_cvm = cv21$cvm[base_i], base_cvsd = cv21$cvsd[base_i],
    base_rpe = full_rpe$neg21[base_i], thr_1se = thr_1se,
    base_nnz = sum(theta_base != 0), base_neg = sum(theta_base < 0)
  )

  ## per-method summaries
  summarize_grid <- function(m, sel_rows = NULL) {
    g <- grids[[m]]
    if (is.null(sel_rows)) sel_rows <- seq_len(nrow(g))
    g <- g[sel_rows, , drop = FALSE]
    cvm <- cvs[[m]]$cvm[sel_rows]
    th <- full[[m]]$theta[, sel_rows, drop = FALSE]
    rpe <- full_rpe[[m]][sel_rows]
    neg <- colSums(th < 0)
    cls <- ifelse(g$hard == 0L & g$tau == 0, "zero",
      ifelse(neg == 0L, "strict", "interior"))
    i <- which.min(cvm)
    gam_conf <- fs$beta[d$conflict] * th[d$conflict, ]
    inR <- which(cvm <= thr_1se)
    twist <- colSums(sign(th[, inR, drop = FALSE]) != base_sign)
    twisted_any <- if (length(inR)) {
      rowSums(sign(th[, inR, drop = FALSE]) != base_sign) > 0
    } else rep(FALSE, nrow(th))
    pos_s <- gc_position(g$tau, zeta[g$k], nn$tau_sat[g$k])
    list(
      summary = c(
        npairs = nrow(g),
        sel_k = g$k[i], sel_pos = g$pos[i],
        sel_tau = g$tau[i], sel_tau_over_zeta = g$tau[i] / zeta[g$k[i]],
        sel_s = pos_s[i],
        sel_zero = as.numeric(cls[i] == "zero"),
        sel_interior = as.numeric(cls[i] == "interior"),
        sel_strict = as.numeric(cls[i] == "strict"),
        sel_cvm = cvm[i], sel_rpe = rpe[i],
        sel_neg = neg[i], sel_conflict_neg = as.numeric(gam_conf[i] < 0),
        grid_oracle_rpe = min(rpe),
        n_R = length(inR), frac_R = length(inR) / nrow(g),
        R_sign_patterns = length(unique(gc_sign_key(th[, inR, drop = FALSE]))),
        R_rows = length(unique(g$k[inR])),
        R_interior = sum(cls[inR] == "interior"),
        R_twist_max = if (length(inR)) max(twist) else NA,
        R_twist_mean = if (length(inR)) mean(twist) else NA,
        R_twisted_vars = sum(twisted_any),
        R_neg_max = if (length(inR)) max(neg[inR]) else NA,
        R_conflict_neg = as.numeric(any(gam_conf[inR] < 0)),
        R_s_max = if (length(inR)) max(pos_s[inR]) else NA,
        R_s_min = if (length(inR)) min(pos_s[inR]) else NA,
        R_rpe_min = if (length(inR)) min(rpe[inR]) else NA,
        R_rpe_max = if (length(inR)) max(rpe[inR]) else NA
      ),
      pairs = data.frame(k = g$k, pos = g$pos, tau = g$tau, s = pos_s,
        cvm = cvm, cvsd = cvs[[m]]$cvsd[sel_rows], rpe = rpe,
        neg = neg, nnz = colSums(th != 0),
        conflict_neg = gam_conf < 0)
    )
  }
  res <- lapply(names(bld), summarize_grid)
  names(res) <- names(bld)
  ## the two baseline paths alone (tau = 0 row and tau = infinity row)
  res$baseline_rows <- summarize_grid("neg21", sort(c(r0, rinf)))

  list(
    setting = setting, b = b, cfg = cfg,
    zeta = zeta, tau_sat = nn$tau_sat,
    ideal = c(
      rpe = drpe[i_ideal], k = dense$k[i_ideal], tau = dense$tau[i_ideal],
      tau_over_zeta = dense$tau[i_ideal] / zeta[dense$k[i_ideal]],
      s = gc_position(dense$tau[i_ideal], zeta[dense$k[i_ideal]],
        nn$tau_sat[dense$k[i_ideal]]),
      zero = as.numeric(ideal_class == "zero"),
      interior = as.numeric(ideal_class == "interior"),
      strict = as.numeric(ideal_class == "strict"),
      rpe_tau0 = min(dense_rows$rpe_tau0), rpe_strict = min(dense_rows$rpe_strict),
      n_dense = nrow(dense)
    ),
    dense_rows = dense_rows,
    baseline = baseline,
    methods = lapply(res, `[[`, "summary"),
    pairs = lapply(res[names(bld)], `[[`, "pairs"),
    npass = npass,
    unconverged = sum(dfit$conv != 1L) +
      sum(vapply(full, function(f) sum(f$conv != 1L), 0)),
    seconds = proc.time()[["elapsed"]] - t0,
    node = Sys.info()[["nodename"]]
  )
}

## ---------------------------------------------------------------------------
## Settings and resumable task runner (claims survive all.q eviction)
## ---------------------------------------------------------------------------

## zeta_ratio is the lower end of the shared zeta path.  The low-SNR control
## uses the note's default 1e-3: below it the noise-fitting fits converge
## very slowly at n = p, and the oracle there moves by < 1%.
GC_SETTINGS <- data.frame(
  id = c("conflict_p300", "conflict_p300_snr1e5", "conflict_p1000",
    "control_snr10"),
  n = c(300L, 300L, 300L, 300L), p = c(300L, 300L, 1000L, 300L),
  s = c(100L, 100L, 100L, 100L), snr = c(1e4, 1e5, 1e4, 10),
  seed = c(51000000L, 54000000L, 52000000L, 53000000L),
  zeta_ratio = c(1e-5, 1e-5, 1e-5, 1e-3),
  stringsAsFactors = FALSE
)

gc_setting <- function(id) {
  z <- GC_SETTINGS[GC_SETTINGS$id == id, , drop = FALSE]
  if (nrow(z) != 1L) stop("unknown setting: ", id)
  as.list(z)
}

gc_rep_file <- function(dir, id, b) {
  file.path(dir, sprintf("%s_b%03d.rds", id, as.integer(b)))
}

gc_claim <- function(file, run, stale_hours) {
  if (file.exists(file)) return(FALSE)
  lock <- paste0(file, ".lock")
  owner_file <- file.path(lock, "owner")
  if (!dir.create(lock, showWarnings = FALSE)) {
    owner <- tryCatch(readLines(owner_file, n = 1L, warn = FALSE),
      error = function(e) "", warning = function(w) "")
    if (!length(owner)) owner <- ""
    age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "hours"))
    earlier_run <- nzchar(owner) && owner != run$id &&
      sub(":.*", "", owner) == run$job
    if (!(earlier_run || (!is.na(age) && age > stale_hours))) return(FALSE)
    if (file.exists(file)) return(FALSE)
  }
  writeLines(run$id, owner_file)
  Sys.setFileTime(lock, Sys.time())
  TRUE
}

gc_task <- function(id, b, dir, run = NULL, stale_hours = Inf,
                    cfg = GC_CONFIG) {
  file <- gc_rep_file(dir, id, b)
  if (!is.null(run)) {
    if (!gc_claim(file, run, stale_hours)) return("skipped")
    on.exit(unlink(paste0(file, ".lock"), recursive = TRUE), add = TRUE)
  } else if (file.exists(file)) {
    return("skipped")
  }
  tryCatch({
    warns <- character()
    out <- withCallingHandlers(gc_run_rep(gc_setting(id), b, cfg),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    out$warnings <- unique(warns)
    tmp <- sprintf("%s.tmp%d", file, Sys.getpid())
    saveRDS(out, tmp)
    if (!file.rename(tmp, file)) stop("cannot rename ", tmp)
    sprintf("ok %s b%d %.0fs", id, b, out$seconds)
  }, error = function(e) sprintf("ERROR %s b%d: %s", id, b, conditionMessage(e)))
}
