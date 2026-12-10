## la_rect vs la_ratio at given solver tolerances (local data).
## Usage: Rscript diag_eps.R <model> <reps> <eps,eps,...> <maxit>
##   e.g. Rscript diag_eps.R lin4 1:3 1e-11 1e6
if (nzchar(Sys.getenv("LA_RLIB"))) .libPaths(c(Sys.getenv("LA_RLIB"), .libPaths()))
suppressPackageStartupMessages({ library(MASS); library(sulnet) })
## Run from the package root; set LA_RLIB to the library holding sulnet.
source("dev/lambda_alpha_grid_development/design_compare/la_lib.R")
args <- commandArgs(TRUE)
model <- args[1]
reps <- eval(parse(text = args[2]))
epss <- as.numeric(strsplit(args[3], ",")[[1]])
maxit <- as.numeric(args[4])
m <- MODELS[[model]]
out <- list()
for (b in reps) {
  d <- get_data(model, b)
  cal <- calibrate(d, m$family, m$lf)
  g <- build_grids(cal)
  for (eps in epss) {
    for (name in c("la_rect", "la_ratio")) {
      t0 <- proc.time()[[3]]
      cv <- if (name == "la_rect") {
        cv.suni2D(d$x, d$y, foldid = d$foldid, family = m$family,
          method = "lambda_alpha", lambda = g$rect$lambda, alpha = g$rect$alpha,
          standardize = FALSE, lambda.factor = m$lf, eps = eps, maxit = maxit)
      } else {
        cv.suni2D(d$x, d$y, foldid = d$foldid, family = m$family,
          method = "zeta_tau", zeta = g$ratio$zeta, tau = g$ratio$tau,
          standardize = FALSE, lambda.factor = m$lf, eps = eps, maxit = maxit)
      }
      sec <- proc.time()[[3]] - t0
      sel <- cv$cv.min
      if (name == "la_rect") {
        z <- sel$lambda * (1 - sel$alpha); r <- sel$alpha / (1 - sel$alpha)
      } else {
        z <- sel$zeta; r <- 1 + sel$tau / sel$zeta
      }
      cf <- as.numeric(coef(cv, s = "cv.min")[[1]])
      lk <- as.numeric(predict(cv, d$xtest, s = "cv.min", type = "link")[[1]])
      cm <- matrix(cf[-1], ncol = 1, dimnames = list(NULL, "m"))
      lm <- matrix(lk, ncol = 1, dimnames = list(NULL, "m"))
      crit <- if (m$family == "gaussian") {
        crit_env$eval_criteria(cm, lm, d$gamma, d$mu_new, d$sigma)["m", "rpe"]
      } else {
        crit_env$eval_criteria_binom(cm, lm, d$gamma, d$eta_new)["m", "rpe_kl"]
      }
      row <- data.frame(model = model, b = b, eps = eps, method = name,
        seconds = sec, npass = cv$suni2D.fit$npass, na = sum(is.na(cv$cvm)), cvm_min = min(cv$cvm, na.rm = TRUE),
        zeta = z, ratio = r, err = crit)
      print(row, row.names = FALSE)
      out[[length(out) + 1L]] <- row
    }
  }
}
res <- do.call(rbind, out)
saveRDS(res, sprintf("dev/lambda_alpha_grid_development/design_compare/checks/eps_%s_%s.rds", model, args[3]))
w <- reshape(res[, c("b", "eps", "method", "seconds", "err", "cvm_min")],
  idvar = c("b", "eps"), timevar = "method", direction = "wide")
w$err_diff <- w$err.la_rect - w$err.la_ratio
w$time_ratio <- w$seconds.la_rect / w$seconds.la_ratio
print(w, row.names = FALSE)
print(aggregate(cbind(err_diff, time_ratio) ~ eps, w, mean))
