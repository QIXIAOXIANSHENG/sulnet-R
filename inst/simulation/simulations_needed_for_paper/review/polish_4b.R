# Optional final polish of Study 4B selected cells with KKT error / zeta > 1e-4.
# Run after refine_linear.R and before verify_refinements.R and the summaries.
suppressPackageStartupMessages({library(sulnet); library(Matrix); library(data.table)})
PAPER_COMMON_DIR <- normalizePath("common/linear")
source("common/linear/paper_lib.R")
source("common/linear/designs.R")
STUDY_DIR <- "study4_informative_priors/linear"
e <- new.env()
sys.source(file.path(STUDY_DIR,"tasks.R"), e)
settings <- e$study_settings()
# theta is the coefficient on x * guide. The penalty slopes on the two
# sides are z and -(z+t). Re-solve the stationarity equations, deleting
# crossings at zero and adding violated inactive constraints until certified.
polish <- function(x,y,guide,z,t,b) {
  p <- ncol(x)
  n <- nrow(x)
  X <- sweep(scale(x,scale=FALSE),2,guide,"*")
  yc <- y - mean(y)
  a <- drop(crossprod(X,yc))/n
  u <- b[-1]/guide
  slope <- function(s) ifelse(s > 0, z, -z-t)
  score <- function(u) drop(crossprod(X,yc - drop(X %*% u)))/n
  error <- function(u) {
    g <- score(u)
    max(ifelse(u!=0,abs(g-slope(u)),pmax(0,g-z,-g-z-t)))/z
  }
  objective <- function(u) mean((yc-drop(X%*%u))^2)/2 + z*sum(abs(u)) +
    if (any(u<0)) t*sum(-u[u<0]) else 0
  old <- objective(u)
  before <- error(u)
  A <- which(u!=0)
  A <- A[order(-abs(u[A]))]
  if (length(A) >= n) A <- A[seq_len(n-1L)]
  u[-A] <- 0
  dir <- sign(u)
  # Dense covariance on the visited columns only.
  for (iter in seq_len(5000)) {
    if (length(A)) {
      XA <- X[,A,drop=FALSE]
      R <- chol(crossprod(XA)/n)
      inv <- function(v) backsolve(R,forwardsolve(t(R),v))
      target <- inv(a[A]-slope(dir[A]))
      fail <- which(target * dir[A] <= 0)
      if (length(fail)) {
        ratio <- abs(u[A[fail]])/(abs(u[A[fail]])+abs(target[fail]))
        ratio[is.nan(ratio)] <- 0
        leave <- fail[which.min(ratio)]
        u[A] <- u[A]+min(ratio)*(target-u[A])
        u[A[leave]] <- 0
        A <- A[-leave]
        next
      }
      u[A] <- target
    }
    g <- score(u)
    violation <- pmax(0,g-z,-g-z-t)
    violation[A] <- 0
    if (max(violation) <= z*1e-9) break
    j <- which.max(violation)
    dir[j] <- sign(g[j])
    if (length(A)==n-1L) {
      # Exchange columns along the null direction at full centered rank.
      v <- -inv(drop(crossprod(XA,X[,j]))/n)*dir[j]
      hit <- which(v*dir[A]<0)
      stopifnot(length(hit)>0)
      eta <- -u[A[hit]]/v[hit]
      k <- hit[which.min(eta)]
      u[A] <- u[A]+min(eta)*v
      u[A[k]] <- 0
      u[j] <- min(eta)*dir[j]
      A <- A[-k]
    }
    A <- c(A,j)
  }
  after <- error(u)
  stopifnot(after<1e-7,objective(u) <= old+1e-12)
  b <- u*guide
  list(coef=c(mean(y-drop(x%*%b)),b),before=before,after=after,iter=iter)
}
fs <- list.files(file.path(STUDY_DIR,"results","refined"),pattern="^T_.*[.]rds$",recursive=TRUE,full.names=TRUE)
stopifnot(length(fs)==1200L)
apply_one <- function(path) {
  r <- readRDS(path)
  P <- r$numerics$precision
  keys <- rownames(P)[P[,1]>1e-4]
  if (!length(keys)) return(r$numerics$polish)
  d <- matched_data(settings[settings$setting==r$setting,],r$rep)
  info <- r$fits$info
  B <- as.matrix(r$fits$coef)
  orig <- as.matrix(readRDS(sub("/refined/","/reps/",path))$fits$coef)
  log <- list()
  for (id in keys) {
    k <- match(id,info$id)
    nm <- info$method[k]
    a <- strsplit(nm,".",fixed=TRUE)[[1]]
    G <- if(length(a)>2) r$G[[a[1]]] else integer(0)
    prior <- e$two_level_prior(sign(d$truth$beta), G, r$L[[a[length(a)-1]]], tail(a,1)=="orac")(d$x,d$y)
    g <- suni2D(d$x,d$y,beta=prior,standardize=FALSE,method="zeta_tau",prior.anchor="max",zeta=100,tau=0)$beta
    fit <- polish(d$x,d$y,g,info$pen1[k],info$pen2[k],B[,id])
    stopifnot(abs(fit$before - P[id,1]) < 1e-6)
    log[[id]] <- data.frame(setting=r$setting,rep=r$rep,id=id,before=fit$before,
      after=fit$after,iterations=fit$iter,change=max(abs(fit$coef-B[,id])))
    B[,id] <- fit$coef
    P[id,] <- c(fit$after,max(abs(orig[,id]-fit$coef)))
    info$n_twist[k] <- sum(fit$coef[-1]*prior < 0)
  }
  r$fits$coef <- sparse_coef(B)
  r$fits$info <- info
  r$numerics$precision <- P
  r$numerics$polish <- do.call(rbind,log)
  ids <- rownames(r$fits$metrics)
  for (g in names(r$G)) {
    subids <- ids[startsWith(ids,paste0(g,"."))]
    idx <- sub("^[^.]+\\.(L1\\.)","\\1",subids)
    r$fits$metrics[subids,] <- eval_coef(B[,idx,drop=FALSE],d$truth,G=r$G[[g]])
  }
  stage <- tempfile(fileext=".rds")
  saveRDS(r,stage)
  stopifnot(identical(readRDS(stage)$numerics$polish,r$numerics$polish))
  stopifnot(file.copy(stage,path,overwrite=TRUE))
  message(r$setting, " / ", r$rep, " / ",length(keys))
  r$numerics$polish
}
res <- rbindlist(lapply(fs,apply_one))
dir.create("output/checks",recursive=TRUE,showWarnings=FALSE)
fwrite(res,"output/checks/polish.csv")
print(summary(res$after))
