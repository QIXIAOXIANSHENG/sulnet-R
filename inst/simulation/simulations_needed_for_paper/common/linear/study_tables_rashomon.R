# Extend the saved Rashomon rule summaries with coefficient error and
# exact support recovery. No model fitting or changes to the RDS files.
# Called from study_tables.R, from simulations_needed_for_paper.
ras_data <- function() {
  old <- readres(5,"summary_long")
  sets <- unique(old$setting)
  base <- c("adalasso_uni","uniLasso","uniLasso_loo")
  one <- function(f) {
    a <- readRDS(f)
    stopifnot(a$status=="ok",!is.null(a$numerics$deep))
    m <- a$main
    beta <- as.numeric(m$beta)
    for_grid <- function(g) {
      p <- switch(g,main=m,long=a$long$plain,deep=a$numerics$deep$plain)
      q <- switch(g,main=m$prior,long=a$long$prior,deep=a$numerics$deep$prior)
      cf <- cbind(m$base_coef,p$rule_coef,q$rule_coef)
      key <- c(base,paste0("plain_",rownames(p$rules)),paste0("prior_",rownames(q$rules)))
      stopifnot(length(key)==ncol(cf),nrow(cf)==length(beta)+1L)
      mat <- as.matrix(cf[-1,,drop=FALSE])
      correct <- colSums(sign(mat)*sign(beta)==1)
      fp <- colSums(mat!=0 & beta==0)
      tp <- colSums(mat!=0 & beta!=0)
      sse <- colSums((mat-beta)^2)
      data.table(setting=a$setting,rep=a$rep,grid=g,id=key,sse,
         rel_sse=sse/sum(beta^2),intercept_sq=as.numeric(cf[1,])^2,tp,
         exact_signed=as.numeric(correct==sum(beta!=0)&fp==0),
         chk1=correct,chk2=fp,chk3=tp+fp)
    }
    rbindlist(lapply(c("main","long","deep"),for_grid))
  }
  files <- list.files(file.path(dirs[5],"refined"),"[.]rds$",recursive=TRUE,full.names=TRUE)
  stopifnot(length(files)==600L)
  raw <- rbindlist(lapply(files,one))
  stopifnot(!anyDuplicated(raw,by=c("setting","grid","id","rep")))
  z <- raw[,c(list(n=.N),lapply(.SD,mean)),by=.(setting,grid,id),.SDcols=c("sse","rel_sse","intercept_sq","tp","exact_signed","chk1","chk2","chk3")]
  v <- dcast(old[reps>0],setting+grid+method~metric,value.var="mean")
  v <- merge(v,old[metric=="rpe",.(setting,grid,method,mc=se)],by=c("setting","grid","method"))
  setnames(v,c("method","df","zero","rev","conf_ok"),c("id","support","omitted","reversed","conflict_correct"))
  res <- merge(v,z,by=c("setting","grid","id"))
  stopifnot(nrow(res)==3L*3L*33L,all(res$n==200L),max(abs(res$correct-res$chk1))<1e-9,
      max(abs(res$fp-res$chk2))<1e-9,max(abs(res$support-res$chk3))<1e-9)
  res[,c("chk1","chk2","chk3"):=NULL]
  res
}
