# Independent recalculation of the summary and matched-difference statistics.
# Use the saved per-replicate CSVs. No fits are run here.
source("common/linear/report_layout.R")
source("common/linear/summary_lib.R")
rows <- controls <- list()
same <- function(a,b) all(abs(a-b) <= 1e-10*pmax(1,abs(a)))
summ <- function(m) {
  mu <- colMeans(m,na.rm=TRUE)
  n <- colSums(is.finite(m))
  se <- sqrt(colSums(sweep(m,2L,mu)^2,na.rm=TRUE)/(n*(n-1)))
  list(mean=mu,se=se,n=n)
}
for(i in 1:5) {
  d <- fread(file.path(dirs[i],if(i==5)"core_replicates.csv.gz" else "replicates.csv.gz"),
             na.strings=c("NA",""))
  s <- read_study(i,"summary",TRUE)
  p <- read_study(i,"paired",TRUE)
  stopifnot(!anyDuplicated(d[,.(setting,id,rep)]),setequal(d$setting,s$setting),
    all(d$support==d$tp+d$fp),all(d$tp==d$correct+d$reversed),
    all(d[rule=="tauInf",is.infinite(pen2)]),all(d[rule %in% c("tau0","tau0_1se"),pen2==0]),
    all(d[!is.na(tau_inf),tau_inf+tau_zero<=1]))
  setorder(d,setting,id,rep)
  for (nm in unique(d$setting)) {
    a <- d[setting==nm]
    keys <- unique(a$id)
    reps <- unique(a$rep)
    stopifnot(length(reps)==200L,nrow(a)==length(keys)*200L,identical(a$rep,rep(reps,length(keys))))
    support <- unique(a$correct+a$omitted+a$reversed)
    stopifnot(length(support)==1L,all(a$exact_signed==(a$correct==support & a$fp==0)))
    b <- s[setting==nm]
    y <- p[setting==nm]
    for(metric_name in unique(b$metric)) {
      m <- matrix(as.numeric(a[[metric_name]]),nrow=200L,dimnames=list(NULL,keys))
      h <- b[metric==metric_name]
      u <- summ(m[,h$id,drop=FALSE])
      stopifnot(same(u$mean,h$mean),same(u$se,h$se),all(u$n==h$n))
      hm <- y[metric==metric_name]
      if(!nrow(hm))next
      v <- summ(m[,hm$id,drop=FALSE]-m[,hm$ref,drop=FALSE])
      stopifnot(same(v$mean,hm$diff),same(v$se,hm$se),all(v$n==hm$n))
    }
    rows[[length(rows)+1L]] <- data.table(study=i,setting=nm,s=support,replicates=length(reps),
      selections=length(keys),measurements=nrow(b),contrasts=uniqueN(y,by=c("id","ref")),paired=nrow(y),
      no_cv=sum(!is.finite(a$cvm)),errors=0L)
    if (i %in% 3:4 && !startsWith(nm,"T_")) {
      for(ru in c("tau0","tau0_1se")) {
        ref <- if(i==4) "sign:cov0" else if(nm=="cps_ntgrid") "none" else "suni_uni"
        ref <- paste(ref,ru,sep=".")
        key <- a[rule==ru & startsWith(id,"sign:") & id!=ref,id]
        loss <- if (nm %in% c("cps","cps_ntgrid","A_boston")) "rpe_test" else "rpe"
        y0 <- a[id==ref]
        for (k in unique(key)) {
          h <- a[id==k]
          gap <- h[[loss]]-y0[[loss]]
          controls[[length(controls)+1]] <- data.table(study=i,setting=nm,id=k,reference=ref,
            n=length(gap),k_diff=sum(h$i1!=y0$i1),support_diff=sum(h$support!=y0$support),
            max_cv=max(abs(h$cvm-y0$cvm)),mean=mean(gap),se=mc_se(gap),
            mean_abs=mean(abs(gap)),max_abs=max(abs(gap)))
        }
      }
    }
  }
  message("Study ",i," complete")
}
r <- rbindlist(rows)
print(r[,lapply(.SD,sum),.SDcols=c("selections","measurements","contrasts","paired","no_cv")])
stopifnot(nrow(r)==135L)
fwrite(r,"output/checks/summary_audit.csv")
ct <- rbindlist(controls)
print(ct[,.(max_abs=max(max_abs),max_mean=max(abs(mean)),changed=sum(k_diff)),by=study])
fwrite(ct,"output/checks/direction_controls.csv")
d <- read_study(5,"sign_fate")
z <- fread("review/study5_transitions.csv")
a <- merge(d,z,by=c("setting","grid","method"))
stopifnot(nrow(a)==66,all(a$correct_lost.x==a$correct_lost.y),all(a$correct_gained.x==a$correct_gained.y))
b <- merge(read_study(5,"rashomon_set"),fread("review/study5_region_checks.csv"),by=c("setting","grid","variant"))
stopifnot(nrow(b)==12,all(b$reps_ada_rev.x==b$reps_ada_rev.y),same(b$p_member_true_sign.x,b$p_member_true_sign.y))
