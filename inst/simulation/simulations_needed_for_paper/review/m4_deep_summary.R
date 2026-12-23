# Additional grid for Model 4. Run after review/verify_refinements.R.
suppressPackageStartupMessages({library(data.table);library(Matrix)})
source("common/linear/summary_lib.R")
root <- "study1_benchmarks/linear/results"
out <- "output/checks"
paths <- file.path(root,"m4_deep",sprintf("M4_r%04d.rds",1:200))
src <- file.path(root,"reps","M4",basename(paths))
hash <- unname(tools::md5sum(src))
a <- rbindlist(lapply(seq_along(paths),function(i) {
  r <- readRDS(paths[i])
  stopifnot(r$rep==i,identical(hash[i],r$source),all(r$info$n1==199L),
    all(is.finite(r$metrics[,"rpe"])),r$versions[["sulnet"]]=="0.5.2",
    identical(rownames(r$metrics),r$info$rule),all(r$metrics[,"correct"]+r$metrics[,"reversed"]+r$metrics[,"omitted"]==30),
    is.infinite(r$info$pen2[r$info$rule=="tauInf"]))
  cbind(data.table(rep=i,computed=r$computed,warnings=paste(r$warnings,collapse=" | ")),as.data.table(r$info),as.data.table(r$metrics))
}))
a[,id:=paste0("suni_relaxed.",rule)]
x <- fread(file.path(out,"ext_records.csv.gz"))
a <- merge(a,x[startsWith(id,"suni_relaxed."),.(id,rep,old,new,old_k,new_k)],by=c("rep","id"))
stopifnot(nrow(a)==1000)
fwrite(a,file.path(out,"m4_deep_records.csv.gz"))
b <- a[,.(n=.N,main=mean(old),long=mean(new),deep=mean(rpe),delta=mean(rpe-new),se=mc_se(rpe-new),
         main_end=mean(old_k==100),long_end=mean(new_k==150),beyond=mean(i1>150),
         deep_end=mean(i1==199),computed=mean(computed),n_warn=sum(nzchar(warnings))),by=rule]
fwrite(b,file.path(out,"m4_deep.csv"))
a[, ':='(tau_zero=as.numeric(pen2==0),tau_inf=as.numeric(is.infinite(pen2)),
         zeta_first=as.numeric(i1==1),zeta_last=as.numeric(i1==n1))]
fwrite(group_stats(as.data.frame(a),"id"),file.path(out,"m4_deep_metrics.csv"))
print(b)
print(head(unique(substr(a$warnings,1,90)),6))
