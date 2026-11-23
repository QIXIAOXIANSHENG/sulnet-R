## Prepare the real datasets for the Argon rerun: read every dataset as the old
## true_dataset.R scripts did, draw its 100 splits with the old seed, and save
## x, y and the splits as <out_dir>/<family>/<id>.rds, with an index
## <out_dir>/datasets.csv. Run locally from the package root:
##   Rscript inst/true_data_argon/prepare_real_data.R <out_dir>
##
## Seeds of the old runs (found by refitting the old split-1 and split-2
## lasso, 2026-11-16):
##   linear CSV  set.seed(i), i = position of the CSV in case-insensitive
##               alphabetical order (airfoil_self_noise 1, cahousing 2,
##               computer 3, Concrete_Data 4, debutanizer 5, ...)
##   linear .rds the seeds in old_seeds_high_dim below: positions in a
##               case-insensitive listing of high_dim_data that held one more
##               file (between Koussounadis2014 and Rhee2006) than today
##   binomial    set.seed(sum(utf8ToInt(name)))
## As a check, the old lasso of split 1 (the old code: cv.glmnet with glmnet's
## defaults, which did not change) is refitted and compared with the saved old
## result in inst/<family>_true_data/results. id is the name with characters
## other than letters, digits, '.', '_' and '-' replaced by '_'.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "prepared"
nsplit <- 100L
suppressPackageStartupMessages(library(glmnet))
source("inst/true_data_argon/real_data_lib.R")

## old lasso of split 1 (old fit_methods / fit_methods_binom), default glmnet
old_lasso_split1 <- function(dat) {
  sp <- dat$splits[[1]]
  xtrain <- dat$x[sp$train, , drop = FALSE]
  keep <- apply(xtrain, 2, function(v) any(v != v[1]))
  xval <- dat$x[-sp$train, keep, drop = FALSE]
  yval <- dat$y[-sp$train]
  if (dat$family == "gaussian") {
    center <- mean(dat$y[sp$train])
    scale <- sd(dat$y[sp$train])
    fit <- cv.glmnet(xtrain[, keep, drop = FALSE],
      (dat$y[sp$train] - center) / scale, foldid = sp$foldid)
    pred <- center + scale * as.numeric(predict(fit, xval, s = "lambda.min"))
    err <- mean((pred - yval)^2)
  } else {
    fit <- cv.glmnet(xtrain[, keep, drop = FALSE], dat$y[sp$train],
      family = "binomial", foldid = sp$foldid)
    link <- as.numeric(predict(fit, xval, s = "lambda.min", type = "link"))
    err <- mean(abs(yval - (1 + sign(link)) / 2))
  }
  c(err = err, support = sum(as.numeric(coef(fit, s = "lambda.min"))[-1] != 0))
}

prepare_one <- function(family, name, path, seed, reader, old_dir) {
  dat <- reader(path)
  x <- as.matrix(dat$x)
  storage.mode(x) <- "double"
  y <- as.numeric(drop(dat$y))
  set.seed(seed)
  splits <- draw_splits(y, family, nsplit)
  id <- gsub("[^A-Za-z0-9._-]", "_", name)
  info <- c(n = nrow(x), p = ncol(x))
  if (family == "binomial") info <- c(info, n_y1 = sum(y))
  out <- list(name = name, id = id, family = family, x = x, y = y,
    splits = splits, seed = seed, info = info, source = basename(path))
  dir.create(file.path(out_dir, family), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, file.path(out_dir, family, paste0(id, ".rds")))

  ## check against the old result
  new1 <- old_lasso_split1(out)
  old_file <- file.path(old_dir, paste0(name, ".rds"))
  old1 <- if (file.exists(old_file)) {
    r <- readRDS(old_file)$raw[[1]]
    c(err = unname(r["lasso", 1]), support = unname(r["lasso", "support"]))
  } else {
    c(err = NA, support = NA)
  }
  ok <- isTRUE(abs(new1[["err"]] - old1[["err"]]) <=
    1e-6 * max(1, abs(old1[["err"]])) && new1[["support"]] == old1[["support"]])
  message(sprintf("%-9s %-36s n %6d p %6d seed %5d  lasso split 1: new %.6g/%d old %.6g/%s  %s",
    family, name, nrow(x), ncol(x), seed, new1[["err"]], new1[["support"]],
    old1[["err"]], old1[["support"]], if (ok) "match" else "DIFFERENT"))
  data.frame(family = family, name = name, id = id, seed = seed,
    n = nrow(x), p = ncol(x), ntrain = length(splits[[1]]$train),
    n_y1 = if (family == "binomial") sum(y) else NA,
    source = basename(path), old_lasso_split1 = old1[["err"]],
    new_lasso_split1 = new1[["err"]], split_check = ok)
}

rows <- list()

## Linear: CSVs, then the high-dimensional .rds files with a numeric response.
csv_list <- list.files("./inst/linear_true_data/data", pattern = "csv",
  full.names = TRUE)
csv_list <- csv_list[order(tolower(basename(csv_list)))]
old_seeds_high_dim <- c(brca1 = 1, Golub1999 = 2, Koussounadis2014 = 3,
  pollution = 4, Rhee2006 = 6, Scheetz2006 = 7, whoari = 8)
for (i in seq_along(csv_list)) {
  name <- sub("\\.csv$", "", basename(csv_list[i]))
  rows[[length(rows) + 1L]] <- prepare_one("gaussian", name, csv_list[i], i,
    read_real_data, "./inst/linear_true_data/results")
}
rds_list <- list.files("./inst/linear_true_data/high_dim_data",
  pattern = "\\.rds$", full.names = TRUE)
for (i in seq_along(rds_list)) {
  name <- sub("\\.rds$", "", basename(rds_list[i]))
  if (!is.numeric(read_high_dim_data(rds_list[i])$y)) {
    message("skipping ", name, ": the response is not numeric")
    next
  }
  rows[[length(rows) + 1L]] <- prepare_one("gaussian", name, rds_list[i],
    old_seeds_high_dim[[name]], read_high_dim_data,
    "./inst/linear_true_data/results")
}

## Binomial: every CSV with at least 3 training rows per class.
csv_list <- list.files("./inst/binomial_true_data/data/csv",
  pattern = "\\.csv$", full.names = TRUE)
for (path in csv_list) {
  name <- sub("\\.csv$", "", basename(path))
  y <- read_binary_data(path)$y
  if (min(table(y)) %/% 2 < 3) {
    message("skipping ", name, ": too few rows in the smaller class")
    next
  }
  rows[[length(rows) + 1L]] <- prepare_one("binomial", name, path,
    sum(utf8ToInt(name)), read_binary_data, "./inst/binomial_true_data/results")
}

index <- do.call(rbind, rows)
write.csv(index, file.path(out_dir, "datasets.csv"), row.names = FALSE)
message(sum(index$split_check), " of ", nrow(index),
  " datasets reproduce the old split-1 lasso")
