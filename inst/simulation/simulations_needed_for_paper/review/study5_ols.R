# Study 5. Check the small-penalty limit directly on the same folds.
suppressPackageStartupMessages({library(Matrix); library(data.table)})
PAPER_COMMON_DIR <- normalizePath("common/linear")
for (f in c("paper_lib.R","designs.R","summary_lib.R")) source(file.path(PAPER_COMMON_DIR,f))
STUDY_DIR <- "study5_rashomon/linear"
e <- new.env()
sys.source(file.path(STUDY_DIR,"tasks.R"), e)
out <- "output/checks"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
one <- function(f) {
  r <- readRDS(f)
  design <- e$design_of(r$setting)
  d <- e$design_data(design, r$rep, design$seed)
  X <- cbind(1,d$x)
  fit <- function(idx) {
    res <- lm.fit(X[idx,,drop=FALSE], d$y[idx])
    stopifnot(res$rank == ncol(X))
    res$coefficients
  }
  beta <- fit(seq_len(nrow(X)))
  pred <- rep(NA_real_,nrow(X))
  for (i in unique(d$foldid)) {
    test <- d$foldid == i
    pred[test] <- X[test,,drop=FALSE] %*% fit(!test)
  }
  cv <- mean((d$y - pred)^2)
  norm_sq <- function(a) (a[1]^2 + e$quad_form(matrix(a[-1]),d$blk)) / d$sigma^2
  rpe <- norm_sq(beta - c(0,d$beta))
  rbindlist(lapply(c("main","long","deep"),function(g) {
    t <- switch(g,main=r$main,long=r$long$plain,deep=r$numerics$deep$plain)
    nz <- switch(g,main=nrow(t$grid$cvm),long=r$long$nzeta,deep=r$numerics$deep$nzeta)
    a <- t$rules["ada0",]
    cf <- t$rule_coef[,match("ada0",rownames(t$rules))]
    stopifnot(abs(norm_sq(cf-c(0,d$beta)) - a["rpe"]) < 1e-10)
    data.table(setting=r$setting,rep=r$rep,grid=g,last=a["k"]==nz,
      ols=rpe,adaptive=a["rpe"],delta=a["rpe"]-rpe,dist=sqrt(norm_sq(cf-beta)),
      cv_diff=(a["cvm"]-cv)/d$sigma^2)
  }))
}
fs <- list.files(file.path(STUDY_DIR,"results","refined"),pattern="[.]rds$",recursive=TRUE,full.names=TRUE)
stopifnot(length(fs)==600L)
d <- rbindlist(lapply(fs,one))
fwrite(d,file.path(out,"ols_records.csv.gz"))
a <- d[,.(n=.N,ols=mean(ols),adaptive=mean(adaptive),delta=mean(delta),se=mc_se(delta),
          mean_abs=mean(abs(delta)),max_abs=max(abs(delta)),dist=mean(dist),
          cv_diff=mean(cv_diff),cv_max=max(abs(cv_diff))),by=.(setting,grid,last)]
fwrite(a,file.path(out,"ols.csv"))
print(a[last & grid=="deep"])
