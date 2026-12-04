## Truths for the semi-synthetic simulation, built from each sign-prior
## dataset's real response. Writes <out>/sim_designs.rds and sim_designs.csv.
##   Rscript make_sim_designs.R <prepared_sign_dir> <out_dir>
##
## Three truths per dataset (coefficients on the original predictor scale):
##   fit     the full-data fit: OLS (gaussian; ridge with CV lambda.min when
##           n < 3p) or logistic regression (binomial; ridge logistic if the
##           fit does not converge or separates). Dense. Its signs disagree
##           with the theory prior wherever the data do.
##   sparse  the support of the lasso at lambda.1se (cv.glmnet, 10 folds),
##           refitted by OLS / logistic regression.
##   theory  the fit's magnitudes with the prior's signs on every signed
##           predictor, rescaled to the fit's signal variance: the theory
##           prior is right by construction.
## Two signal levels: "real" (gaussian: sigma = the fit's residual SD;
## binomial: the fitted linear predictor) and "strong" (gaussian: sigma / 2;
## binomial: slopes doubled). Gaussian intercepts make the mean of mu equal
## the mean of y; binomial intercepts keep the fitted prevalence.
args <- commandArgs(trailingOnly = TRUE)
prep <- args[1]
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(glmnet))

## theory truth: the prior's signs on the fit's magnitudes, rescaled so the
## signal variance var(x beta) equals the fit's (forcing signs on collinear
## predictors would otherwise change the signal-to-noise ratio)
theory_beta <- function(b, prior, x) {
  bc <- ifelse(prior != 0, prior * abs(b), b)
  s0 <- stats::sd(drop(x %*% b))
  s1 <- stats::sd(drop(x %*% bc))
  if (s1 > 0) bc * s0 / s1 else bc
}
match_intercept <- function(slope_eta, target) {
  stats::uniroot(function(a) mean(plogis(a + slope_eta)) - target, c(-50, 50))$root
}

files <- list.files(file.path(prep, c("gaussian", "binomial")), "\\.rds$", full.names = TRUE)
designs <- list()
info <- list()
for (f in files) {
  dat <- readRDS(f)
  x <- dat$x
  y <- dat$y
  n <- nrow(x)
  p <- ncol(x)
  prior <- unname(dat$prior)
  sdx <- apply(x, 2, stats::sd)
  seed <- sum(utf8ToInt(dat$id))
  if (dat$family == "gaussian") {
    if (n >= 3 * p) {
      fit <- lm(y ~ x)
      bA <- unname(coef(fit)[-1])
      bA[is.na(bA)] <- 0
      sigA <- summary(fit)$sigma
      howA <- "OLS"
    } else {
      set.seed(seed)
      cv <- cv.glmnet(x, y, alpha = 0, nfolds = 10)
      bA <- as.numeric(coef(cv, s = "lambda.min"))[-1]
      sigA <- sqrt(min(cv$cvm))
      howA <- "ridge"
    }
    set.seed(seed + 1L)
    cvl <- cv.glmnet(x, y, nfolds = 10)
    S <- which(as.numeric(coef(cvl, s = "lambda.1se"))[-1] != 0)
    if (!length(S)) S <- which(as.numeric(coef(cvl, s = "lambda.min"))[-1] != 0)
    if (!length(S)) S <- which.max(abs(cor(x, y)))
    rf <- lm(y ~ x[, S, drop = FALSE])
    bB <- double(p)
    bB[S] <- unname(coef(rf)[-1])
    bB[is.na(bB)] <- 0
    sigB <- summary(rf)$sigma
    bC <- theory_beta(bA, prior, x)
    truths <- list(fit = list(beta = bA, sigma = sigA, how = howA),
      sparse = list(beta = bB, sigma = sigB, how = "lasso 1se + OLS"),
      theory = list(beta = bC, sigma = sigA, how = paste(howA, "with prior signs")))
    for (tn in names(truths)) for (lv in c("real", "strong")) {
      tr <- truths[[tn]]
      sig <- if (lv == "real") tr$sigma else tr$sigma / 2
      a <- mean(y) - sum(colMeans(x) * tr$beta)
      mu <- a + drop(x %*% tr$beta)
      designs[[length(designs) + 1L]] <- list(dataset = dat$id, family = "gaussian",
        truth = tn, level = lv, beta = tr$beta, a = a, sigma = sig, sdx = sdx, how = tr$how,
        r2 = stats::var(mu) / (stats::var(mu) + sig^2))
    }
  } else {
    fit <- suppressWarnings(glm(y ~ x, family = binomial))
    etaA <- fit$linear.predictors
    if (!fit$converged || any(is.na(coef(fit))) || max(abs(etaA)) > 15) {
      set.seed(seed)
      cv <- cv.glmnet(x, y, alpha = 0, nfolds = 10, family = "binomial")
      bA <- as.numeric(coef(cv, s = "lambda.min"))[-1]
      howA <- "ridge logistic"
    } else {
      bA <- unname(coef(fit)[-1])
      howA <- "logistic"
    }
    target <- mean(y)
    set.seed(seed + 1L)
    cvl <- cv.glmnet(x, y, nfolds = 10, family = "binomial")
    S <- which(as.numeric(coef(cvl, s = "lambda.1se"))[-1] != 0)
    if (!length(S)) S <- which(as.numeric(coef(cvl, s = "lambda.min"))[-1] != 0)
    rf <- suppressWarnings(glm(y ~ x[, S, drop = FALSE], family = binomial))
    bB <- double(p)
    bB[S] <- unname(coef(rf)[-1])
    bB[is.na(bB)] <- 0
    bC <- theory_beta(bA, prior, x)
    truths <- list(fit = list(beta = bA, how = howA),
      sparse = list(beta = bB, how = "lasso 1se + logistic"),
      theory = list(beta = bC, how = paste(howA, "with prior signs")))
    for (tn in names(truths)) for (lv in c("real", "strong")) {
      b <- truths[[tn]]$beta * if (lv == "real") 1 else 2
      se <- drop(x %*% b)
      a <- match_intercept(se, target)
      pr <- plogis(a + se)
      designs[[length(designs) + 1L]] <- list(dataset = dat$id, family = "binomial",
        truth = tn, level = lv, beta = b, a = a, sigma = NA_real_, sdx = sdx,
        how = truths[[tn]]$how, r2 = 1 - mean(pr * (1 - pr)) / (target * (1 - target)))
    }
  }
}
for (i in seq_along(designs)) {
  d <- designs[[i]]
  designs[[i]]$id <- sprintf("%s_%s_%s", d$dataset, d$truth, d$level)
  designs[[i]]$seed <- 9e8 + 1e4 * i
}
names(designs) <- vapply(designs, `[[`, "", "id")
tab <- do.call(rbind, lapply(designs, function(d) {
  dat <- readRDS(file.path(prep, d$family, paste0(d$dataset, ".rds")))
  pr <- unname(dat$prior)
  st <- sign(d$beta)
  data.frame(id = d$id, dataset = d$dataset, family = d$family, truth = d$truth,
    level = d$level, how = d$how, n = nrow(dat$x), p = ncol(dat$x), signals = sum(st != 0),
    signed = sum(pr != 0), signed_signals = sum(pr != 0 & st != 0),
    prior_wrong = sum(pr != 0 & st != 0 & pr != st),
    ## signals whose correlation with the true linear predictor has the
    ## other sign (population sign conflicts on the real predictors)
    univariate_wrong = sum(st != 0 & sign(drop(suppressWarnings(cor(dat$x, dat$x %*% d$beta)))) != st,
      na.rm = TRUE),
    r2 = round(d$r2, 3))
}))
saveRDS(designs, file.path(out_dir, "sim_designs.rds"))
write.csv(tab, file.path(out_dir, "sim_designs.csv"), row.names = FALSE)
print(tab[, -6], row.names = FALSE)
