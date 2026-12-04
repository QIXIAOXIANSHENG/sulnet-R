## Prepare the sign-prior datasets for the Argon runs: read each CSV written by
## make_sign_data.R as the real-data rerun reads its data, draw 100 random
## 50-50 splits (seed sum(utf8ToInt(name)), as for the binomial real data),
## attach the sign prior aligned to the columns of x, and save
## <out_dir>/<family>/<id>.rds plus <out_dir>/datasets.csv. Also writes
## sign_check.csv: for every signed predictor, the prior against the sign of
## the full-data univariate slope and of the full-data OLS (gaussian) or
## logistic (binomial) fit.
## Run locally from the package root:
##   Rscript inst/sign_prior_data/prepare_sign_data.R [out_dir]
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "prepared_sign"
nsplit <- 100L
src <- "inst/sign_prior_data"
source("inst/true_data_argon/real_data_lib.R")
meta <- read.csv(file.path(src, "datasets.csv"), stringsAsFactors = FALSE)
pri <- read.csv(file.path(src, "sign_priors.csv"), stringsAsFactors = FALSE)

rows <- list()
checks <- list()
for (i in seq_len(nrow(meta))) {
  name <- meta$name[i]
  fam <- meta$family[i]
  path <- file.path(src, "data", fam, paste0(name, ".csv"))
  dat <- if (fam == "gaussian") read_real_data(path) else read_binary_data(path)
  x <- as.matrix(dat$x)
  storage.mode(x) <- "double"
  y <- as.numeric(drop(dat$y))
  pr <- pri[pri$dataset == name, ]
  prior <- pr$sign[match(colnames(x), pr$variable)]
  if (anyNA(prior) || ncol(x) != nrow(pr)) stop(name, ": prior does not match the columns")
  names(prior) <- colnames(x)
  seed <- sum(utf8ToInt(name))
  set.seed(seed)
  splits <- draw_splits(y, fam, nsplit)
  id <- gsub("[^A-Za-z0-9._-]", "_", name)
  out <- list(name = name, id = id, family = fam, x = x, y = y, splits = splits,
    seed = seed, prior = prior, info = c(n = nrow(x), p = ncol(x)),
    source = basename(path))
  dir.create(file.path(out_dir, fam), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, file.path(out_dir, fam, paste0(id, ".rds")))
  rows[[i]] <- data.frame(family = fam, name = name, id = id, seed = seed,
    n = nrow(x), p = ncol(x), ntrain = length(splits[[1]]$train),
    n_y1 = if (fam == "binomial") sum(y) else NA, n_signed = sum(prior != 0),
    source = basename(path))

  ## signs of the full-data fits
  if (fam == "gaussian") {
    uni <- drop(cor(x, y))
    full <- coef(lm(y ~ x))[-1]
  } else {
    uni <- apply(x, 2, function(v) coef(suppressWarnings(glm(y ~ v, family = binomial)))[2])
    full <- coef(suppressWarnings(glm(y ~ x, family = binomial)))[-1]
  }
  s <- which(prior != 0)
  checks[[i]] <- data.frame(family = fam, dataset = name, variable = colnames(x)[s],
    prior = prior[s], univariate = sign(uni[s]), full_fit = sign(full[s]),
    full_fit_t = NA_real_)
  if (fam == "gaussian") {
    tt <- summary(lm(y ~ x))$coefficients
  } else {
    tt <- summary(suppressWarnings(glm(y ~ x, family = binomial)))$coefficients
  }
  tt <- tt[match(paste0("x", colnames(x)[s]), rownames(tt)), 3]
  checks[[i]]$full_fit_t <- round(tt, 2)
  message(sprintf("%-26s %-8s n %5d p %3d signed %3d: univariate disagrees %2d, full fit disagrees %2d",
    name, fam, nrow(x), ncol(x), length(s), sum(sign(uni[s]) != prior[s]),
    sum(sign(full[s]) != prior[s], na.rm = TRUE)))
}
index <- do.call(rbind, rows)
write.csv(index, file.path(out_dir, "datasets.csv"), row.names = FALSE)
chk <- do.call(rbind, checks)
rownames(chk) <- NULL
write.csv(chk, file.path(src, "sign_check.csv"), row.names = FALSE)
