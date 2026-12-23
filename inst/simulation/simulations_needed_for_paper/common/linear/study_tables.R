# Compact study PDFs with mathematical designs and directly comparable outcomes.
# Run from inst/simulation/simulations_needed_for_paper
# Rscript --vanilla common/linear/study_tables.R [1,2,3,4,5]
# Dependencies: data.table, pdfLaTeX (TeX Live), pdfinfo.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
options(stringsAsFactors=FALSE)
dirs <- file.path(c("study1_benchmarks","study2_sensitivity","study3_incorrect_priors",
                     "study4_informative_priors","study5_rashomon"),"linear","results")
readres <- function(i,x) fread(file.path(dirs[i],paste0(x,".csv")),na.strings=c("NA",""))
checks <- function(x) fread(file.path("output/checks",paste0(x,".csv")))
source("common/linear/study_tables_rashomon.R")
arg <- commandArgs(trailingOnly=TRUE)
pick <- if(length(arg)) as.integer(strsplit(arg[1],",",fixed=TRUE)[[1]]) else 1:5
stopifnot(all(pick%in%1:5))
dest <- "output/pdf"
dir.create(dest,showWarnings=FALSE,recursive=TRUE)
dest <- normalizePath(dest,winslash="/")
tmp <- file.path(tempdir(),"pdfs")
dir.create(tmp,showWarnings=FALSE)
if (nzchar(Sys.getenv("SUNI_TABLE_BUILD"))) {
  tmp <- Sys.getenv("SUNI_TABLE_BUILD")
  dir.create(tmp,recursive=TRUE,showWarnings=FALSE)
}
prefix <- c("01_benchmarks","02_sensitivity","03_incorrect_priors","04_informative_priors","05_rashomon")
titles <- c("Benchmark models","Sensitivity to signal strength and dimension","Incorrect prior directions",
            "Informative directions and predictor relevance","The Rashomon region")
core <- c("lasso","adalasso_uni","adalasso_lasso","uniLasso_loo","uniLasso","asymLASSO",
          "suni_uni","suni_lasso","suni_enet","suni_ridge","suni_relaxed")
methods <- c("Lasso","Adaptive / marginal","Adaptive / lasso","uniLasso / LOO","uniLasso / full",
             "Asymmetric lasso","SUNI / marginal","SUNI / lasso","SUNI / elastic net","SUNI / ridge","SUNI / relaxed")
metric <- c("rpe","sse","rel_sse","intercept_sq","support","tp","fp","correct","omitted","reversed","conflict_correct","exact_signed","sign_acc")
heads <- c(rpe="RPE (SE)",rpe_test="Test (SE)",sse="SSE",rel_sse="Rel.",intercept_sq="Int.@textsuperscript{2}",
           support="Size",tp="TP",fp="FP",correct="Right",omitted="Miss",reversed="Rev.",conflict_correct="Conf.",
           exact_signed="Exact",sign_acc="Agree",viol="Viol.",end="Last",bad_tw="Bad",good_tw="Good",frac="Frac.")
widths <- c(rpe=77,rpe_test=77,sse=38,rel_sse=38,intercept_sq=41,support=40,tp=35,fp=35,
            correct=35,omitted=35,reversed=34,conflict_correct=34,exact_signed=36,sign_acc=36,
            viol=33,end=34,bad_tw=34,good_tw=34,frac=34)
W <- function(s) strsplit(s," ",fixed=TRUE)[[1]]
to_tex <- function(s) gsub("@","\\",s,fixed=TRUE)
paste0s <- function(...) paste0(...,collapse="")
num <- function(x,d=3) {
  y <- sprintf(paste0("%.",d,"f"),x)
  y[!is.na(x)&x==0] <- "0"
  y[is.na(x)] <- "--"
  y
}
score <- function(x) {
  y <- num(x)
  large <- is.finite(x)&abs(x)>=10
  y[large] <- num(x[large],2)
  tiny <- is.finite(x)&abs(x)>0&abs(x)<.001
  y[tiny] <- num(x[tiny],4)
  very <- tiny & abs(x)<.0001
  y[very] <- sprintf("%.5f",x[very])
  y[very & abs(x)<1e-5] <- "$<10^{-5}$"
  y
}
count <- function(x) {
  y <- num(x,2)
  small <- is.finite(x)&x>0&x<0.1
  y[small] <- sub("0$","",num(x[small],3))
  y
}
pct <- function(x) num(100*x,1)
# Avoid rounding sign agreement of 99.99% to perfection.
agree <- function(x) {
  z <- pct(x)
  z[is.finite(x)&x<1&x>=.9995] <- "$>99.9$"
  z
}
wide <- function(x,by=c("setting","id")) {
  stopifnot(!anyDuplicated(x,by=c(by,"metric")))
  v <- dcast(x,as.formula(paste(paste(by,collapse="+"),"~metric")),value.var="mean")
  for (nm in c("rpe","rpe_test")) {
    use <- x[metric==nm]
    if(nrow(use)) {
      k <- match(do.call(paste,v[,..by]),do.call(paste,use[,..by]))
      v[,(if(nm=="rpe") "mc" else "test_mc"):=use$se[k]]
    }
  }
  v
}
std <- function(i) {
  d <- readres(i,if(i==5)"core_summary" else "summary")
  d <- d[grepl("[.](min|1se)$",id)]
  stopifnot(all(d[metric%in%c(metric_list,"rpe_test"),n]==200))
  v <- wide(d)
  # A missing conflict subgroup is legitimate. Other outcomes must be
  # complete independently of whether prediction is evaluated on test rows.
  stopifnot(all(is.finite(as.matrix(v[,setdiff(metric_list,c("rpe","conflict_correct")),with=FALSE]))),
            max(abs(v$tp-v$correct-v$reversed))<1e-8,
            all(v$sign_acc>=0 & v$sign_acc<=1),all(v$exact_signed>=0 & v$exact_signed<=1))
  if("rpe_test"%in%names(v)) {
    v[is.na(rpe),c("rpe","mc","rpe_test","test_mc"):=list(rpe_test,test_mc,NA_real_,NA_real_)]
  }
  stopifnot(all(is.finite(v$rpe)),all(is.finite(v$mc)),max(abs(v$tp+v$fp-v$support))<1e-8)
  v
}
metric_list <- metric
value <- function(z,k) {
  if(!k%in%names(z))return(rep("--",nrow(z)))
  x <- z[[k]]
  if(k%in%c("rpe","rpe_test")) {
    s <- if(k=="rpe") z$mc else z$test_mc
    return(ifelse(is.na(x),"--",paste0(score(x),"@,(",score(s),")")))
  }
  if(k=="sign_acc")return(agree(x))
  if(k%in%c("exact_signed","end"))return(pct(x))
  if(k%in%c("sse","intercept_sq","rel_sse","frac"))return(score(x))
  count(x)
}
pairs_of <- function(x,k) {
  a <- x[match(paste0(k,".min"),id)]
  b <- x[match(paste0(k,".1se"),id)]
  stopifnot(!anyNA(a$id),!anyNA(b$id))
  list(a,b)
}
# Page layout. Each row has one or two aligned groups of outcomes.
# Typeset mathematics with LaTeX. @ is a backslash in the strings below.
preamble <- r"---(@RequirePackage{fix-cm}
@documentclass[10pt]{article}
@usepackage[T1]{fontenc}
@usepackage[default,tabular,lining]{sourcesanspro}
@usepackage{amsmath,amssymb}
@usepackage{newtxmath}
@usepackage[paperwidth=1260pt,paperheight=1040pt,left=32pt,right=32pt,top=24pt,bottom=24pt]{geometry}
@usepackage{xcolor,graphicx}
@usepackage[hidelinks,bookmarksopen=true,bookmarksnumbered=false]{hyperref}
@definecolor{ink}{HTML}{102F48}
@definecolor{sub}{HTML}{425F71}
@definecolor{sea}{HTML}{006961}
@definecolor{wash}{HTML}{EFF5F7}
@definecolor{soft}{HTML}{E3F2EE}
@definecolor{sky}{HTML}{E0EAF0}
@definecolor{line}{HTML}{C2D2D9}
@definecolor{snow}{HTML}{F5F8F9}
@definecolor{clay}{HTML}{93431B}
@pagestyle{empty}
@setlength{@parindent}{0pt}@setlength{@parskip}{0pt}
@setlength{@fboxsep}{0pt}
@newcommand{@fs}[1]{@fontsize{#1pt}{@fpeval{1.22*#1}pt}@selectfont}
@newcommand{@gap}[1]{@par@vskip#1pt@relax}
@newbox@bodybox
@newbox@mycell
@newcommand{@cell}[3]{@begingroup@setbox@mycell=@hbox{#3}@dimen0=#1pt@advance@dimen0 by -5pt
@ifdim@wd@mycell>@dimen0
@ifdim@wd@mycell>1.16@dimen0@typeout{WIDECELL @thepage: @the@wd@mycell@space in @the@dimen0: @detokenize{#3}}@fi
@setbox@mycell=@hbox{@resizebox{@dimen0}{!}{@box@mycell}}@fi
@makebox[#1pt][#2]{@kern2.5pt@box@mycell@kern2.5pt}@endgroup}
@newcommand{@tr}[4]{@nointerlineskip@hbox{@colorbox{#1}{@hbox to @linewidth{@vrule width0pt height @fpeval{.735*#2}pt depth @fpeval{.265*#2}pt@relax@fs{#3}#4@hss}}}}
@newcommand{@txt}[3]{@nointerlineskip@vbox{@hsize=@linewidth@raggedright@fs{#1}@color{#2}#3@strut@par}}
@newcommand{@studybar}[2]{@nointerlineskip@hbox{@color{#1}@rule{@linewidth}{#2pt}}}
@newcommand{@startbody}{@setbox@bodybox=@vbox@bgroup@offinterlineskip}
@newcommand{@finishbody}{@egroup@typeout{HEIGHT @thepage: @the@ht@bodybox}@ifdim@ht@bodybox>964pt@typeout{TALLPAGE @thepage}@fi@box@bodybox}
@newcommand{@studyhead}[3]{@studybar{sea}{2.2}@gap{8}@txt{11}{sea}{@bfseries #1@hfill 200 REPLICATES@quad /@quad 10-FOLD CV}@gap{6}@txt{22}{ink}{@bfseries #2@hfill{@fs{13}@color{sub}#3}}@gap{7}}
@newcommand{@foot}[2]{@vfill@studybar{line}{.65}@gap{6}@txt{10.4}{sub}{@textbf{SUNI}@quad /@quad GAUSSIAN SIMULATIONS@hfill CV standard errors use individual observations for SUNI and folds for the other reference methods.@hfill #1@hfill@textbf{@thepage@ / #2}}}
@begin{document}
@color{ink}
)---"
out <- new.env()
init <- function(i) {
  out$i <- i
  out$text <- preamble
  out$pages <- 0L
  out$used <- character()
  out$x <- std(i)
}
emit <- function(...) {out$text <- c(out$text,paste0(...))}
page <- function(t,meta="",bookmark=t) {
  if(out$pages>0L) closepage()
  out$pages <- out$pages+1L
  k <- out$i
  emit("@pdfbookmark[0]{",bookmark,"}{item",out$pages,"}@startbody",
       "@studyhead{STUDY ",sprintf("%02d",k),"@quad /@quad ",toupper(titles[k]),"}{",t,"}{",meta,"}")
}
closepage <- function() {
  emit("@finishbody@foot{",titles[out$i],"}{ZZTOTALZZ}@newpage")
}
note <- function(s,pt=12,before=2,after=3,col="sub") emit("@gap{",before,"}@txt{",pt,"}{",col,"}{",s,"}@gap{",after,"}")
tag <- function(a,b="") paste0("@textbf{",a,"}@hfill ",b)
cell <- function(w,s,align="r") paste0("@cell{",sprintf("%.2f",w),"}{",align,"}{",s,"}")
row <- function(cells,bg="white",height=14,pt=11) {
  emit("@tr{",bg,"}{",height,"}{",pt,"}{",paste(cells,collapse=""),"}")
}
band <- function(s,h=19,pt=11.6,bg="soft") {
  row(paste0("@kern5pt@color{sea}",s,"@kern5pt"),bg,h,pt)
}
rubric <- function(txt,pt=11.5) note(txt,pt,2,0)
bld <- function(x) paste0("@textbf{",x,"}")
name_vec <- function(x) paste0("@textcolor{ink}{",x,"}")
panel <- function(hd,weights,left=1,groups=NULL,nside=1,pt=11,height=14,header=TRUE) {
  widths <- 1195.8*weights/sum(weights)
  stopifnot(length(hd)==length(widths),all(widths>0))
  n <- length(widths)
  if (is.null(groups)) groups <- list()
  if(header) {
    if(length(groups)) {
      last <- 0
      strings <- c()
      for(g in groups) {
        z <- as.integer(g[1])
        strings <- c(strings,cell(sum(widths[last+seq_len(z)]),paste0("@color{white}@bfseries ",g[2]),if(last==0)"l" else "c"))
        last <- last+z
      }
      stopifnot(last==n)
      row(strings,"ink",17,11.3)
    }
    row(cell(widths,bld(hd),ifelse(seq_len(n)<=left,"l","r")),"sky",16,10.6)
  }
  function(tab,group=NULL,highlight=NULL,h=height,fontsize=pt) {
    stopifnot(ncol(tab)==n)
    tab <- as.matrix(tab)
    stopifnot(!anyNA(tab))
    for(j in seq_len(nrow(tab))) {
      if(!is.null(group)&&!is.na(group[j])&&nzchar(group[j]))band(group[j],16,10.9)
      v <- tab[j,]
      if (!is.null(nside) && nside>1) {
        l <- left+((n-left)/nside)
        v[(l+1L):n] <- paste0("@textcolor{sea}{",v[(l+1L):n],"}")
      }
      if(!is.null(highlight)) for(ix in highlight) v[ix] <- bld(v[ix])
      row(cell(widths,v,ifelse(seq_len(n)<=left,"l","r")),if(j%%2==1)"white" else "wash",h,fontsize)
    }
  }
}
# Main tables, with the two rules in adjacent blocks.
dual <- function(cols=metric,title="Method",w=130,pt=10.7,h=14.1,cap=c("CV minimum","One-standard-error choice"),hdr=heads) {
  nc <- length(cols)
  panel(c(title,rep(hdr[cols],2)),c(w,rep(widths[cols],2)),1,
     list(c(1,"Estimator"),c(nc,cap[1]),c(nc,cap[2])),2,pt,h)
}
mat <- function(x,cols) do.call(cbind,lapply(cols,function(k)value(x,k)))
dualrows <- function(p,nms,z,cols=metric,group=NULL) {
  stopifnot(length(nms)==nrow(z[[1]]),length(nms)==nrow(z[[2]]))
  p(cbind(nms,mat(z[[1]],cols),mat(z[[2]],cols)),group,highlight=c(2,length(cols)+2))
}
getfits <- function(s,k) {
  tab <- pairs_of(out$x[setting==s],k)
  out$used <- c(out$used,paste(s,c(tab[[1]]$id,tab[[2]]$id)))
  tab
}
metric_note <- paste0("@textbf{Reading the columns.} RPE is mean squared error for the true conditional mean divided by $@sigma^2$. It uses population risk unless indicated. Parentheses give its Monte Carlo SE over 200 replicates. ",
 "SSE is $@|@widehat@gamma-@gamma^*@|_2^2$, Rel. divides it by $@|@gamma^*@|_2^2$, and Int.@textsuperscript{2} is squared intercept error.")
sign_note <- paste0("@textbf{Selection.} Size $=$ selected signals (TP) $+$ selected nulls (FP). Right, Miss and Rev. count correctly signed, omitted and reversed signals. Conf. counts correct signs among signals with opposite marginal direction. ",
 "Exact and Agree are percentages for exact signed support and coordinatewise sign agreement, including nulls. A dash means no eligible group.")
footnotes <- function(extra=NULL,pt=10.9) {
  emit("@gap{6}@studybar{line}{0.65}")
  for(x in c(metric_note,sign_note,extra)) rubric(x,pt)
}
protocol <- paste0("Both choices use the same folds. Adaptive labels identify the pilot. ",
     "LOO denotes leave-one-out univariate fitting. SUNI labels identify the guide.")
normal <- "$x_i@sim N_p(0,@Sigma),@quad y_i=x_i^@top@gamma^*+@varepsilon_i,@quad @varepsilon_i@sim N(0,@sigma^2)$"
eq <- "$E_m(@rho)=(1-@rho)I_m+@rho@mathbf 1@mathbf 1^@top$"
ar <- "$A_m(@rho)_{jk}=@rho^{|j-k|}$"
normalized <- "$@gamma^*=b/@sqrt{b^@top@Sigma b}$"
pat <- c(positive="(1,1,1,1)",aligned="(1,1,-1,-1)",conflict="(1,1,1,-1)")
bname <- c(positive="Positive",aligned="Balanced",conflict="Sign conflict")
cov_string <- function(cov) if(cov=="clean") "@Sigma=I_{k}@otimes E_4(0.5)@,@oplus I_{p-4k}" else "@Sigma=I_{p/10}@otimes E_{10}(0.5)"
blockline <- function(cov,patt) {
  paste0("$",cov_string(cov),"$, where ",eq,". ",
      "In each of the first $k$ blocks set the first four entries of $b$ to $",pat[[patt]],"$. All other entries are zero.")
}
blockmodel <- function(cov,patt) paste0(normal,", with $k=s/4$, ",normalized," and $@sigma^2=1/@mathrm{SNR}$. ",blockline(cov,patt))
finish <- function() {
  closepage()
  x <- out$x
  allowed <- paste(x$setting,x$id)
  stopifnot(setequal(allowed,out$used))
  message("Study ",out$i," covers ",length(allowed)," fitted selections at both rules, ",out$pages," pages")
  nm <- paste0("Study_",prefix[out$i])
  path <- getwd()
  on.exit(setwd(path))
  setwd(tmp)
  tex <- paste0(nm,".tex")
  writeLines(to_tex(gsub("ZZTOTALZZ",as.character(out$pages),c(out$text,"@end{document}"),fixed=TRUE)),tex,useBytes=TRUE)
  for(pass in 1:2) {
    status <- system2("pdflatex",c("-interaction=nonstopmode","-halt-on-error",tex),stdout=paste0(nm,".outlog"),stderr=paste0(nm,".err"))
    if (status!=0) {
      cat(tail(readLines(paste0(nm,".outlog"),warn=FALSE),22),sep="\n")
      stop("Compilation failed for ",nm)
    }
  }
  l <- readLines(paste0(nm,".log"),warn=FALSE)
  warn <- grep("Overfull|TALLPAGE|WIDECELL|Missing character|LaTeX Font Warning",l,value=TRUE)
  height <- as.numeric(sub("pt.*","",sub(".*: ","",grep("^HEIGHT ",l,value=TRUE))))
  message("Body height range ",round(min(height))," to ",round(max(height))," pt  /  ",length(warn)," layout warnings")
  if(length(warn))cat(head(unique(warn),7),sep="\n")
  f <- paste0(nm,".pdf")
  n <- as.integer(sub("^Pages: +","",grep("^Pages:",system2("pdfinfo",f,stdout=TRUE),value=TRUE,useBytes=TRUE)))
  if (n!=out$pages || length(warn)) {
    message("Temporary draft only. PDF pages ",n," / ",out$pages)
    stop("Check the temporary build log for ",nm)
  }
  stopifnot(file.copy(f,dest,overwrite=TRUE))
  invisible(TRUE)
}
benchmarks <- function() {
  init(1)
  # The summary sorts the matched designs alphabetically (B5, B6, B4).
  # Bind each heading to the setting ID used by Study 1's summarizer.
  key <- c(B1="B1_indep_n200_p500_s12_snr3",
           B2="B2_ar1blocks_n100_p200_s15_snr3",
           B3="M5",
           B4="clean_positive_n200_p500_snr3",
           B5="clean_aligned_n200_p500_snr3",
           B6="clean_conflict_n200_p500_snr3",
           B7="M10")
  stopifnot(!anyDuplicated(key), all(key %in% out$x$setting))
  lookup <- function(nm)if(nm%in%names(key))unname(key[nm]) else nm
  title <- c(B1="B1  /  Independent predictors",B2="B2  /  Autoregressive blocks",B3="B3  /  M5  /  Pilot-derived signals",
      B4="B4  /  Positive signals",B5="B5  /  Balanced signs",B6="B6  /  Sign conflict",
      B7="B7  /  M10  /  Autoregressive conflict",M1="M1  /  Moderate dependence",M2="M2  /  Strong dependence",
      M3="M3  /  Nearly collinear groups",M4="M4  /  Equicorrelated predictors",M6="M6  /  Independent nulls",
      M7="M7  /  Correlated nulls",M8="M8  /  Stronger conflict",M9="M9  /  Three signals per block")
  arg <- c(B1="200,500,12",B2="100,200,15",B3="100,30,6",B4="200,500,12",B5="200,500,12",B6="200,500,12",
           B7="400,1000,12",M1="100,200,15",M2="100,200,15",M3="100,200,15",M4="300,1000,30",
           M6="200,500,12",M7="400,1000,12",M8="400,1000,12",M9="400,1000,9")
  desc <- c(B1=paste0("$@Sigma=I_p$. For $j@le12$, $b_j=u_j d_j$ with independent $u_j@sim U(0.5,1.5)$ and $P(d_j=@pm1)=1/2$. Redraw $b$ for every replicate. ",normalized,", $@sigma^2=1/3$."),
    B2=paste0("$@Sigma=A_{15}(0.5)@oplus A_{185}(0.5)$. Let $b_{1:15}=(2.5@,@mathbf{1}_5,1.5@,@mathbf{1}_5,0.5@,@mathbf{1}_5)$. ",normalized,", $@sigma^2=1/3$."),
    B3=paste0("$@Sigma=A_{30}(0.8)$. Draw six positions uniformly without replacement and assign independent $b_j@sim U(0.5,1)$. ",
        "Form $y'=Xb+@operatorname{sd}(Xb)z'$ with $z'@sim N_n(0,I_n)$. Set $@gamma^*_j=b_j@widehat b_j$, where $@widehat b_j$ is the marginal slope of $y'$ on $X_j$. Use fresh noise with $@sigma=@operatorname{sd}(X@gamma^*)$."),
    B4="Set $b_{1:12}$ to three copies of $(1,1,1,1)$. Each active predictor has a positive marginal slope.",
    B5="Set $b_{1:12}$ to three copies of $(1,1,-1,-1)$. The population marginal signs agree with all active signs.",
    B6="Set $b_{1:12}$ to three copies of $(1,1,1,-1)$. The fourth marginal slope in each block is positive although its coefficient is negative.",
    B7="$@Sigma=A_{1000}(0.8)$. Put $(1,1,1,-1.5)$ at positions $1$--$4$, $101$--$104$ and $201$--$204$. Set $@sigma^2=(@gamma^{*@top}@Sigma@gamma^*)/3$.",
    M1="$@Sigma=A_{15}(0.5)@oplus A_{185}(0.5)$ and $@gamma^*_{1:15}=(2.5@,@mathbf{1}_5,1.5@,@mathbf{1}_5,0.5@,@mathbf{1}_5)$, with $@sigma=1.5$.",
    M2="$@Sigma=A_{15}(0.95)@oplus A_{185}(0.95)$ and $@gamma^*_{1:15}=(2.5@,@mathbf{1}_5,1.5@,@mathbf{1}_5,0.5@,@mathbf{1}_5)$, with $@sigma=1.5$.",
    M3="For $g=1,2,3$ and $j=1,@ldots,5$, draw $x_{i,5(g-1)+j}=Z_{ig}+0.1U_{igj}$ with independent standard normals. Other columns are independent standard normals. $@gamma^*_{1:15}=1.5@,@mathbf{1}_{15}$ and $@sigma=1.5$.",
    M4="$@Sigma=E_{1000}(0.5)$. Draw $@gamma^*_j@sim U(0,1)$ independently for $j=1,@ldots,30$ in each replicate. Set all other coefficients to zero. The noise standard deviation is $@sigma=0.1$.",
    M6="$@Sigma=(I_3@otimes E_4(0.5))@oplus I_{488}$. Repeat $(1,1,1,-1)$ on the first three four-variable blocks. Set $@sigma=2$.",
    M7="$@Sigma=I_{100}@otimes E_{10}(0.5)$. Assign $(1,1,1,-1)$ to the first four predictors of each of the first three blocks.",
    M8="$@Sigma=I_{100}@otimes E_{10}(0.7)$. Assign $(1,1,1,-1.5)$ to the first four predictors of each of the first three blocks.",
    M9="$@Sigma=I_{100}@otimes E_{10}(0.8)$. Assign $(2,2,-2)$ to the first three predictors of each of the first three blocks.")
  part <- function(k,ts=TRUE,h=15,pt=11.4) {
    cols <- c("rpe",if(ts)"rpe_test",metric[-1])
    band(tag(title[k],paste0("$(n,p,s)=(",arg[k],")$")),20,12)
    note(desc[k],12.1,4,5)
    pp <- dual(cols,h=h,pt=pt,w=122)
    dualrows(pp,methods,getfits(lookup(k),core),cols)
    emit("@gap{8}")
  }
  cases <- list(c("B1","B2","B3"),c("B4","B5","B6"),c("B7","M1","M2"),c("M3","M4"),c("M6","M7","M8","M9"))
  subs <- c("Independent, grouped and pilot-derived signals","Three sign patterns under the same covariance",
            "Autoregressive dependence","Collinearity and high signal strength","Conflict signals in Gaussian blocks")
  hdr <- c(paste0(normal,". ",ar,". Every replicate draws fresh predictors. Unlisted coefficients vanish. B3 uses 100 independent test rows."),
    paste0(normal,". $@Sigma=(I_3@otimes E_4(0.5))@oplus I_{488}$ with ",eq,". Use ",normalized,", $b_{13:500}=0$ and $@sigma^2=1/3$ in every design."),
    paste0(normal,". ",ar,". B7 redraws the design with 100 test rows. M1 and M2 fix training and 30 test rows across replicates. All unlisted coefficients are zero."),
    paste0(normal,". ",eq,". Training and test predictors stay fixed while response noise and folds change. M3 has 30 test rows and M4 has 100."),
    paste0(normal,". ",eq,". Set $@sigma^2=@gamma^{*@top}@Sigma@gamma^*/3$. Unlisted coefficients are zero. Training and 100 test rows are drawn afresh."))
  for(i in 1:5) {
    ks <- cases[[i]]
    page(subs[i],paste(ks,collapse="  /  "))
    note(hdr[i],12.4,0,7)
    if(i==2) note("Here $n$ is training size, $p$ is dimension and $s$ is the number of active slopes. The common scaling gives unit signal variance and a signal-to-noise ratio of three. Predictors are drawn afresh.",12,0,6)
    if(i==5) {
      cols <- c("rpe","rpe_test",metric[-1])
      pp <- dual(cols,h=13.85,pt=10.8,w=122)
      for (j in ks) {
        band(tag(paste0(title[j],"@qquad ",desc[j]),paste0("$(n,p,s)=(",arg[j],")$")),23,11.8)
        dualrows(pp,methods,getfits(j,core),cols)
      }
    } else for(j in ks)part(j,startsWith(lookup(j),"M"),if(i==4)16 else 15.35,11.2)
    if(i==4) {
      band(tag("M4  /  Sensitivity to the smallest penalty","Original grid and targeted extensions"),19)
      note("The original 100 zeta values reach $10^{-4}@zeta_{@max}$. Extending the same log spacing to 150 and 199 values reaches approximately $10^{-6}$ and $10^{-8}$ times $@zeta_{@max}$. Only the relaxed guide was extended to 199.",11.4)
      a <- checks("m4")[grepl("[.]min$",id)]
      a <- a[match(paste0(core[7:11],".min"),id)]
      z <- checks("m4_deep")[rule=="min"]
      p <- panel(c("SUNI guide","RPE","Size","Last (@%)","RPE","Size","Last (@%)","RPE","Size","Last (@%)"),
                 c(2,rep(1,9)),groups=list(c(1,"CV minimum"),c(3,"100 values"),c(3,"150 values"),c(3,"199 values")),height=14)
      p(cbind(sub("SUNI / ","",methods[7:11]),score(a$old),count(a$old_support),pct(a$old_end),score(a$new),count(a$new_support),
             pct(a$new_end),c(rep("--",4),score(z$deep)),c(rep("--",4),count(checks("m4_deep_metrics")[id=="suni_relaxed.min" & metric=="support",mean])),
             c(rep("--",4),pct(z$deep_end))))
      note("Last is the percentage choosing the smallest zeta. The relaxed guide hits the boundary in 200, 151 and 0 replicates respectively. Its original RPE is sensitive to truncation. Dashes indicate grids that were not run.",11.2,4,0)
    }
    footnotes(paste0(if (i!=2)"Test is RPE on the finite test sample. ","Unlisted slopes are zero. ",protocol),if(i==5)10.3 else 11)
  }
  finish()
}

if(1%in%pick) benchmarks()
sensitivity <- function() {
  init(2)
  st <- readres(2,"settings")
  stopifnot(nrow(st)==102L)
  sweeps <- c(snr="Signal-to-noise ratio",n="Sample size",p="Number of predictors",s="Number of signals")
  lab <- c(snr="@mathrm{SNR}",n="n",p="p",s="s")
  for (sc in unique(st$scenario)) {
    a <- st[scenario==sc]
    cov <- a$covariance[1]
    pt <- a$pattern[1]
    family <- paste(bname[[pt]],if(cov=="clean")"independent nulls" else "correlated nulls",sep=" / ")
    for (v in names(sweeps)) {
      x <- a[sweep%in%c("base",v)]
      x <- x[order(x[[v]])]
      stopifnot(nrow(x)==5,all(x$s==4*x$k))
      fix <- c(n="n=200",p="p=500",s="s=12",snr="@mathrm{SNR}=3")
      page(paste(family,sweeps[[v]],sep="   /   "),paste0("$",paste(fix[names(fix)!=v],collapse=",@quad "),"$"))
      note(blockmodel(cov,pt),12,0,5)
      pp <- dual(h=12.5,pt=10.3)
      for (j in seq_len(nrow(x))) {
        vj <- x[[v]][j]
        msg <- paste0("$",lab[[v]],"=",vj,"$",
          if(x$sweep[j]=="base")"@quad /@quad Shared reference" else "")
        tag2 <- if(pt=="conflict")if(x$k[j]==1)"One signal opposes its population marginal direction" else paste0("$",x$k[j],"$ signals oppose their population marginal direction") else "No population sign conflicts"
        band(tag(msg,tag2),15.5,11.2)
        dualrows(pp,methods,getfits(x$setting[j],core))
      }
      footnotes("One factor varies per page. The shared reference is repeated for readability. The 24 sweeps contain 102 distinct settings. Adaptive labels identify the pilot and SUNI labels identify the guide. LOO means leave-one-out.",10.6)
    }
  }
  # One compact diagnostic across all six central designs.
  page("Where does the sign penalty land?","$n=200,@quad p=500,@quad s=12,@quad @mathrm{SNR}=3$","Sign penalty at the common reference")
  note(paste0("For each selected $@zeta$, let $@tau_{@rm sat}$ denote the first sign penalty giving the constrained solution. ",
    "The first four columns within each rule partition all 200 selections. Every entry is a percentage."),12)
  note("Compatible means $@tau_{@rm sat}=0$. Otherwise Zero means $@tau=0$, Interior means $0<@tau<@tau_{@rm sat}$ and Saturated means $@tau@geq@tau_{@rm sat}$. The last column counts choices at the smallest $@zeta$.",12,0,7)
  ta <- readres(2,"tau_categories")
  hdr <- c("Compatible","Zero","Interior","Saturated","Last zeta")
  tb <- panel(c("SUNI guide",rep(hdr,2)),c(1.6,rep(1,10)),groups=list(c(1,"Guide"),c(5,"CV minimum"),c(5,"One-standard-error choice")),nside=2,height=19,pt=12.5)
  va <- function(x)do.call(cbind,lapply(x[,.(compatible,zero,interior,saturated,zeta_last)],pct))
  for(sc in unique(st$scenario)) {
    u <- st[scenario==sc & sweep=="base"]
    s <- u$setting
    sel <- pairs_of(ta[setting==s],core[7:11])
    band(tag(paste(bname[u$pattern],if(u$covariance=="clean")"independent nulls" else "correlated nulls",sep=" / "),
             paste0("$b_{@mathrm{block}}=",pat[u$pattern],"$ on active coordinates")),22,12)
    tb(cbind(sub("SUNI / ","",methods[7:11]),va(sel[[1]]),va(sel[[2]])))
  }
  footnotes2 <- "Sign compatibility is a property of the full-data solution. A training fold can still disagree. The one-SE rule uses each method's own CV uncertainty. Empty lasso pilots yielded intercept-only predictions in 128 replicates across the 102 settings."
  note(footnotes2,11.8,9,0)
  finish()
}
if(2%in%pick) sensitivity()
# Mathematical descriptions shared by the two external-prior studies.
name_b <- function(s) {
  if(startsWith(s,"cps"))return(if(s=="cps") "CPS1985 / rectangular grid" else "CPS1985 / negative-threshold grid")
  if(s=="A_boston")return("Boston housing / observed predictors")
  if(grepl("B6c",s)) return("B6c / sign conflict with correlated nulls")
  if(grepl("B6",s))return("B6 / sign conflict with independent nulls")
  if(grepl("B4",s))return("B4 / positive signals with independent nulls")
  "B5 / balanced signs with independent nulls"
}
metadata <- function(s) {
  if(startsWith(s,"cps"))return("$n=267,@ p=15,@ s=9,@ @mathrm{SNR}@approx0.523$")
  if(s=="A_boston")return("$n=253,@ p=12,@ s=8,@ @mathrm{SNR}@approx3.424$")
  p <- if(grepl("_p[0-9]+$",s))sub(".*_p","",s) else 500
  paste0("$n=200,@ p=",p,",@ s=12,@ @mathrm{SNR}=3$")
}
real <- readRDS("common/linear/data/real_designs.rds")
description <- function(s) {
  if(startsWith(s,"cps")||s=="A_boston") {
    isC <- startsWith(s,"cps")
    d <- real[[if(isC)"CPS1985" else "BostonHousing2"]]
    b <- paste(sprintf("%.6f",d$beta[d$beta!=0]),collapse=",")
    return(paste0("Randomly split the ",nrow(d$x)," observed predictor rows in half. On training rows simulate $y_i=",
      sprintf("%.5f",d$a),"+x_i^@top@gamma^*+@varepsilon_i$, $@varepsilon_i@sim N(0,",sprintf("%.6f",d$sigma),"^2)$. ",
      "Score against the true mean on the other half. ",
      "The fixed truth comes from least squares on the lasso one-SE support $S=@{",paste(which(d$beta!=0),collapse=","),"@}$. ",
      "In design-column order $@gamma^*_S=(",b,")$ (rounded), $@gamma^*_{S^c}=0$. ",
      if(isC)"Columns in order are education, experience, Hispanic, other ethnicity, non-South, female, union, married, technical, services, office, sales, management, construction and other sector." else
      "Columns in order are crime, zoning, industry, river, nitrogen oxides, rooms, age, distance, highway access, tax, pupil-teacher ratio and lower-status share."))
  }
  pt <- if(grepl("B4",s)) "positive" else if(grepl("B5",s)) "aligned" else "conflict"
  blockmodel(if(grepl("B6c",s))"correlated" else "clean",pt)
}
scenes <- c(true="All signals correct",half="Half covered",flip25="Reverse 25@%",flip50="Reverse 50@%",
  flipall="Reverse 100@%",true_noise="Correct + nulls",noise="Nulls only",random="All random",
  flipall_noise="Reversed + nulls",mix="Mixed labels")
ifaces <- c(sign="Directions",max="Max. anchor",max_sp="Supplied only")
label_prior <- function(k) paste(scenes[sub("^.*:","",k)],ifaces[sub(":.*$","",k)],sep=" / ")
robustness <- function() {
  init(3)
  sets <- unique(out$x$setting)
  tr <- readres(3,"transitions")
  for(s in sets) {
    cps <- startsWith(s,"cps")
    nt <- s=="cps_ntgrid"
    base <- if(nt)"none" else core
    labels <- if(nt)"SUNI / no labels" else methods
    page(name_b(s),metadata(s))
    note(description(s),12.1,0,3)
    note(paste0("@textbf{Prior information.} Let $r_j$ be the sample correlation in the fitting fold. Directions use $d_j|r_j|$ with the marginal sign on unlabeled variables. ",
      "The maximum anchor sets labeled magnitudes to $@max_k|r_k|$ and retains $|r_j|$ elsewhere. Supplied only keeps these weights and applies the sign penalty only to labeled predictors. Viol. counts nonzero estimates opposing labels."),11.7,1,4)
    k <- sub("[.]min$","",out$x[setting==s & grepl("^[^:]+:.*[.]min$",id),id])
    k <- k[order(match(sub(".*:","",k),names(scenes)),match(sub(":.*","",k),names(ifaces)))]
    stopifnot(length(k)==27)
    cols <- c(metric,"viol")
    h <- if(nt)18.4 else 14.7
    pp <- dual(cols,"Method or prior / interface",w=173,pt=10.65,h=h)
    band(tag("Reference methods",if(nt)"Same CPS split and folds as the rectangular grid" else "No externally supplied directions"),18)
    dualrows(pp,labels,getfits(s,base),cols)
    group <- rep("",length(k))
    group[match(c("sign:true","sign:flip25","sign:true_noise","sign:mix"),k)] <-
      c(tag("Correct directions",if(cps)"Draw 5 of 9 signals uniformly for half coverage" else "Draw 6 of 12 signals uniformly for half coverage"),
        tag("Incorrect directions on active predictors",if(cps)"Reverse 2, 4 or 9 of 9 labels" else "Reverse 3, 6 or 12 of 12 labels"),
        tag("Random directions on null predictors","Every null receives a fair sign. All random also assigns fair signs to signals"),
        tag("Mixture of partial coverage, errors and null labels",if(cps)"Label 5 signals, reverse 2 and label 6 nulls" else "Label 6 signals, reverse 2 and label 12 nulls"))
    dualrows(pp,label_prior(k),getfits(s,k),cols,group)
    footnotes(paste0(if(cps)"RPE uses held-out rows. " else "RPE uses the population covariance. ",
       if(nt)"The alternate grid uses 20 sign-penalty positions at each zeta. The other ten reference methods are unchanged on the preceding page. " else "",
       "When every variable has a label, the two maximum-anchor fits coincide and are listed once. The same labels are shared across interfaces."),10.8)
  }
  cols <- W("bad_true bad_omitted bad_follow ok_true nopr_true fp_pr fp_follow viol")
  hh <- c("Recovered","Omitted","Followed","Good","Unlabeled","Null FP","Follow FP","Viol.")
  for(ix in list(1:3,4:5)) {
    page(if(ix[1]==1)"Where do incorrect signs go? / Gaussian designs" else "Where do incorrect signs go? / CPS1985",
         "Signal-level outcomes")
    note("The first three columns for each rule partition the mean number of incorrectly labeled signals. Recovered means the true sign was estimated. Followed means the estimate took the incorrect supplied sign.",12)
    note("Good and Unlabeled count correct signs among correctly labeled and unlabeled signals. Null FP counts selected labeled nulls, Follow FP counts those with the supplied sign, and Viol. counts all disagreements with supplied labels.",12,1,6)
    h <- if(length(ix)==3)14.45 else 20
    pp <- panel(c("Prior / interface","Wrong",hh,hh),c(210,45,rep(58,16)),1,
       list(c(2,"Supplied information"),c(8,"CV minimum"),c(8,"One-standard-error choice")),2,11.5,h)
    for(s in sets[ix]) {
      z <- tr[setting==s]
      ids <- z[rule=="min" & n_bad>0,sub("[.]min$","",id)]
      res <- pairs_of(z,ids)
      fun <- function(v) do.call(cbind,lapply(v[,..cols],count))
      band(tag(name_b(s),metadata(s)),19)
      pp(cbind(label_prior(ids),count(res[[1]]$n_bad),fun(res[[1]]),fun(res[[2]])))
      for(v in res)stopifnot(max(abs(v$bad_true+v$bad_omitted+v$bad_follow-v$n_bad))<1e-7)
    }
    note("All entries are mean counts across 200 replicates. Only settings with at least one incorrectly labeled active coefficient across the run are included. The all-random scenario has a random number of wrong labels.",11.3,8,0)
  }
  finish()
}
if(3%in%pick) robustness()
informative <- function() {
  init(4)
  sa <- c("A_B5_clean_aligned","A_B6_clean_conflict","A_B6c_correlated_conflict","A_boston")
  sb <- c("T_B5_clean_aligned","T_B6c_correlated_conflict","T_B6_clean_conflict","T_B6_clean_conflict_p250",
          "T_B6_clean_conflict_p1000","T_B6_clean_conflict_p2000")
  th <- readres(4,"theorem4")
  for(ii in list(1:2,3:4)) {
    page(if(ii[1]==1)"4A   /   Correct directions in independent-null designs" else "4A   /   Correlated nulls and observed Boston rows",
        "Coverage of active signs")
    note(paste0("For coverage $q$, label the first $@operatorname{round}(qs)$ signals in a random permutation of the active set $S$. Use the same permutation at all $q$. ",
        "A labeled variable has guide $d_j|r_j|$ with $d_j=@operatorname{sign}(@gamma_j^*)$ and $r_j$ the training-fold correlation. Others retain the marginal direction. Targeted labels cover the three conflict signals."),12.1,0,6)
    for(s in sa[ii]) {
      band(tag(name_b(s),metadata(s)),21,12.4)
      note(description(s),11.9,3,5)
      v <- paste0("sign:cov",seq(0,100,25))
      target <- grepl("B6",s)
      dom <- s=="A_boston"
      k <- c(core,v,if(target)"sign:target",if(dom)paste0(names(ifaces),":domain"))
      nm <- c(methods,paste0("SUNI / ",seq(0,100,25),"@% coverage"),if(target)"SUNI / targeted",if(dom)paste("Domain",ifaces,sep=" / "))
      cols <- c(metric,"viol")
      pp <- dual(cols,"Method or prior",w=157,h=if(ii[1]==3)14.1 else 15.6,pt=10.7)
      gp <- rep("",length(k))
      gp[12] <- tag("Supplied directions","Viol. counts disagreements with supplied nonzero labels")
      dualrows(pp,nm,getfits(s,k),cols,gp)
      emit("@gap{8}")
    }
    if(ii[1]==3) {
      note(paste0("@textbf{Boston domain prior.} In the same variable order, $d=(-1,1,0,1,-1,1,0,-1,1,-1,-1,-1)$. Zero denotes no label. ",
        "The maximum anchor sets labeled magnitudes to $@max_k|r_k|$. Supplied only restricts the sign penalty to labeled predictors. Boston RPE uses held-out rows."),11.3,0,3)
    }
    footnotes(paste0("Coverage uses simulated truth. Zero coverage uses the marginal guide.",if(ii[1]==3)" The Boston domain prior is fixed independently of the simulated outcomes."),10.8)
  }
  getg <- function(s) unique(th[setting==s,.(Grow,G_signals,G_nulls)])
  gtext <- function(g) paste0("$|G@cap S|=",g$G_signals,",@quad |G@setminus S|=",g$G_nulls,"$")
  for(s in sb) {
    p <- if(grepl("_p[0-9]+$",s))as.numeric(sub(".*_p","",s)) else 500
    gs <- getg(s)
    page(paste("4B",name_b(s),sep="   /   "),metadata(s),paste("4B",name_b(s),"p =",p))
    note(description(s),12,0,3)
    note(paste0("Draw the favored set $G$ before the response by taking prefixes of independent random orderings of signals and nulls. ",
       "For fold correlations $r_j$, set $B=@max_j|r_j|$. Use standardized guide magnitude $BL$ on $G$ and $B$ elsewhere. Marginal uses $@operatorname{sign}(r_j)$. ",
       "Oracle replaces signal directions with their true signs. $L_2=@sqrt{@log p}=",sprintf("%.3f",sqrt(log(p))),"$ and $L_3=2L_2=",sprintf("%.3f",2*sqrt(log(p))),"$."),11.9,1,6)
    many <- nrow(gs)==8L
    pp <- dual(w=130,h=if(many)12.38 else 17.55,pt=if(many)10.65 else 11)
    band(tag("Reference methods","No favored set"),16,11)
    dualrows(pp,methods,getfits(s,core))
    band(tag("Equal guide magnitudes","$L=1$ gives the same fit across all choices of $G$"),16,11)
    d <- getfits(s,paste0(gs$Grow[1],".L1.",c("marg","orac")))
    dualrows(pp,c("Marginal","Oracle"),d)
    # Only group-specific scores change under L = 1.
    for (j in seq_len(nrow(gs))) {
      if(j>1) {
        alt <- getfits(s,paste0(gs$Grow[j],".L1.",c("marg","orac")))
        for (q in 1:2) stopifnot(identical(as.matrix(alt[[q]][,..metric_list]),as.matrix(d[[q]][,..metric_list])))
      }
      k <- paste0(gs$Grow[j],".",c("L2.marg","L2.orac","L3.marg","L3.orac"))
      band(tag(paste0("Favored set  /  ",gs$G_signals[j]," signals and ",gs$G_nulls[j]," nulls"),gtext(gs[j])),if(many)16 else 20,11.2)
      dualrows(pp,c("$L_2$ / marginal","$L_2$ / oracle","$L_3$ / marginal","$L_3$ / oracle"),getfits(s,k))
    }
    footnotes("Oracle rows use simulated truth. Selected penalties follow the original CV search. The full-data coefficients were recomputed at tighter tolerance. The following group tables separate predictors inside and outside the favored set.",10.5)
  }
  parts <- W("fp_in_G fp_out_G fav_correct fav_reversed over_correct over_reversed")
  hh <- c("FP in","FP out","Right in","Rev. in","Right out","Rev. out")
  for(ix in list(1:2,3:4,5:6)) {
    page("4B   /   Recovery inside and outside the favored set",paste0("Group counts   /   ",match(ix[1],c(1,3,5))," of 3"),
         paste("4B Group recovery",match(ix[1],c(1,3,5))))
    note("Each row specifies $a=|G@cap S|$ favored signals, $b=|G@setminus S|$ favored nulls and the magnitude ratio $L$. The two groups contain $a$ and $12-a$ active predictors. Within either group, omissions equal its signal count minus correct and reversed signals.",12,0,3)
    note("FP counts selected nulls. Right counts signals estimated with their true sign. Rev. counts signals estimated with the opposite sign. Each entry is the mean over the same 200 replicates. Equal magnitudes give a common fit that is scored separately against each $G$.",11.8,0,6)
    sp <- list(c(3,"Favored set"),c(6,"Marginal / CV minimum"),c(6,"Marginal / one SE"),c(6,"Oracle / CV minimum"),c(6,"Oracle / one SE"))
    n <- sum(vapply(sb[ix],function(s)nrow(getg(s))*3,0))
    pp <- panel(c("$a$","$b$","$L$",rep(hh,4)),c(30,30,43,rep(42,24)),left=0,groups=sp,nside=1,pt=11.2,height=min(21,688/n))
    for(s in sb[ix]) {
      x <- th[setting==s]
      g <- getg(s)
      band(tag(name_b(s),metadata(s)),24,12)
      first <- x[direction=="marg" & rule=="min"]
      a <- first$G_signals
      b <- first$G_nulls
      key <- paste(first$Grow,first$L)
      sets <- list()
      for (dr in c("marg","orac")) for(ru in c("min","1se")) {
        vals <- x[direction==dr & rule==ru]
        vals <- vals[match(key,paste(Grow,L))]
        stopifnot(max(abs(vals$fav_correct+vals$fav_reversed+vals$fav_omitted-a))<1e-8,
                  max(abs(vals$over_correct+vals$over_reversed+vals$over_omitted-(12-a)))<1e-8)
        m <- do.call(cbind,lapply(vals[,..parts],count))
        if(ru=="1se")m[] <- paste0("@textcolor{sea}{",m,"}")
        sets[[length(sets)+1L]] <- m
      }
      ord <- order(match(first$Grow,g$Grow),first$L)
      tab <- cbind(a,b,num(first$Lval,2),do.call(cbind,sets))
      pp(tab[ord,,drop=FALSE],highlight=1:3)
    }
    note("The guide ratios are $1$, $@sqrt{@log p}$ and $2@sqrt{@log p}$. Oracle directions use the true signs only on active predictors. A set with no signals has zero recoveries inside by construction.",11.6,6,0)
  }
  finish()
}
if(4%in%pick) informative()
region <- function() {
  init(5)
  x <- ras_data()
  designs <- readRDS("common/linear/data/rashomon_pilot_designs.rds")
  allsets <- unique(out$x$setting)
  sets <- unlist(lapply(c("^mix","^p16","^p12"),grep,x=allsets,value=TRUE))
  stopifnot(length(sets)==3L)
  # The original grid analysis uses zero for an empty conflict set.
  # Use the same dash as the core table for this case.
  empty <- out$x[,.(none=all(is.na(conflict_correct))),by=setting][none==TRUE,setting]
  stopifnot(all(x[setting%in%empty,conflict_correct]==0))
  x[setting%in%empty,conflict_correct:=NA_real_]
  f <- readres(5,"sign_fate")
  r <- readres(5,"rashomon_set")
  nm <- c("5A   /   Mixed blocks and weak signals","5B   /   Computers","5B   /   Equity premium")
  meta <- c("$n=500,@ p=60,@ s=38,@ @mathrm{SNR}=5$","$n=250,@ p=9,@ s=9,@ @mathrm{SNR}=1$","$n=100,@ p=12,@ s=11,@ @mathrm{SNR}=5$")
  info <- function(i) {
    note(paste0(normal,", with fresh independent rows, ",normalized," and $@sigma^2=1/@mathrm{SNR}$. ",
         if(i==1)eq else "Use the fixed empirical correlation matrix $@Sigma$ and a fixed pilot draw $b$ (rounded below)."),12.2,0,2)
    if(i==1) {
      note(paste0("$@Sigma=(I_2@otimes E_4(0.5))@oplus(I_3@otimes E_5(0.95))@oplus I_{37}$. ",
        "Concatenate two copies of $2(1,1,1,-1)$, three of $(1,0.5,0.5,0.5,0.5)$, fifteen entries of $0.4$ and twenty-two zeros to form $b$. Use replicates 101--300 after the exploratory runs."),11.9,1,6)
    } else {
      b <- designs[[sets[i]]]$beta_raw
      order <- if(i==2)"speed, log hard disk, log RAM, screen, CD, multimedia, premium, ads, trend" else
                        "DP, DY, EP, SVAR, BM, NTIS, TBL, LTY, LTR, DFY, DFR, lagged inflation"
      note(paste0(if(i==2)"Dense normal draw" else "Theory-signed uniform draw", " $b=(",paste(num(b,4),collapse=","),")$. Column order is ",order,
        ". This design was selected in a pilot. Replicates 1001--1200 use fresh simulated data."),11.9,1,6)
    }
  }
  rules <- W("ada0 uniInf ada05 ada1 cvmin cv1se anch0 anch05 anch1 tau0se tau1 orc_tw0 orc_rev orc_tw orc_W")
  labs <- c("Adaptive min","Constrained min","Adaptive / half SE","Adaptive / 1 SE","SUNI / min","SUNI / 1 SE",
      "Anchored / 0 SE","Anchored / half SE","Anchored / 1 SE","Fixed $@zeta$ / 0 SE","Fixed $@zeta$ / 1 SE",
      "Adaptive / fewest bad","Fewest reversals","Fewest bad","Restore reversals")
  get <- function(s,g,v) {
    a <- x[setting==s & grid==g]
    a <- a[match(paste0(v,"_",rules),id)]
    stopifnot(nrow(a)==15L,!anyNA(a$id),all(is.finite(a$rpe)))
    a
  }
  cols <- c(metric,"good_tw","bad_tw")
  gr <- rep("",15)
  gr[12] <- tag("Oracle selection within the region","These four rules also use the true coefficients to choose a grid cell")
  key <- paste0("@textbf{Selection.} The shared cutoff is $C_*+h@,@mathrm{SE}_*$, with $C_*$ the better of the plain adaptive ($@tau=0$) and constrained ($@tau=@infty$) CV minima. ",
    "The region uses $h=1$. Adaptive takes the largest eligible $@zeta$. Anchored favors sign saturation without decreasing either threshold. Fixed $@zeta$ varies only $@tau$. SUNI uses its own two-dimensional minimum and SE.")
  key2 <- paste0("@textbf{Signs.} Good and Bad count nonzero estimates opposite to the sample marginal sign that are correct and incorrect, respectively. A selected null counts as incorrect. ",
    "Restore reversals first maximizes recoveries of reversed signals, then removes baseline false positives, then minimizes new errors.")
  for(i in 1:3) {
    s <- sets[i]
    page(nm[i],meta[i])
    info(i)
    band(tag("Reference methods","Each method uses its own CV path"),18)
    pp <- dual(h=14.1,pt=10.9)
    dualrows(pp,methods,getfits(s,core))
    band(tag("Independent fits from the region experiment","CV minima on the original one-dimensional paths"),18)
    z <- x[setting==s & grid=="main"]
    z <- z[match(c("adalasso_uni","uniLasso","uniLasso_loo"),id)]
    tb <- panel(c("Method",heads[metric]),c(133,widths[metric]*2),height=14.1)
    tb(cbind(methods[c(2,5,4)],mat(z,metric)),highlight=2)
    band(tag("Selection rules on the main grid","100 values of $@zeta$ down to $10^{-4}@zeta_{@max}$, with 20 sign-penalty positions per value"),19)
    pp <- dual(cols,"Selection rule",w=142,pt=10.5,h=14.4,cap=c("Marginal directions","True signal directions / oracle-assisted"))
    dualrows(pp,labs,list(get(s,"main","plain"),get(s,"main","prior")),cols,gr)
    note(key,11.2,4,2)
    note(key2,11.2,0,4)
    band(tag("What happens to the adaptive fit's errors?","Totals across 200 replicates, relative to the adaptive minimum with the same guide"),18)
    ix <- c(2,4:6,8,9,9)
    names <- c(labs[ix[1:6]],"Anchored / 1 SE, oracle guide")
    tr <- f[setting==s & grid=="main"]
    tr <- tr[match(paste0(c(rep("plain_",6),"prior_"),rules[ix]),method)]
    stopifnot(all(tr$rev_to_true+tr$rev_to_zero+tr$rev_still==tr$ada_rev_total),
              all(tr$new_reversals+tr$new_fp==tr$new_wrong_total))
    tb <- panel(c("Rule","Initial rev.","Recovered","Omitted","Still rev.","Initial FP","FP removed","New rev.","New FP","Right lost","Right gained"),
          c(2.5,rep(1,10)),pt=11,height=14.1)
    tb(cbind(names,tr[,.(ada_rev_total,rev_to_true,rev_to_zero,rev_still,ada_fp_total,fp_to_zero,new_reversals,new_fp,correct_lost,correct_gained)]),highlight=c(3,4))
    footnotes("The oracle guide uses true signs for signals and marginal signs for nulls, with training-fold correlation magnitudes and a median anchor. Its anchored and fixed-$@zeta$ rules start at its own adaptive minimum under the shared cutoff.",10.7)
  }
  for(i in 1:3) {
    s <- sets[i]
    page(paste(nm[i]," /  Extended grids"),meta[i])
    note(paste0("These runs reuse the data, folds and model on page ",i,". Extend the original log spacing of $@zeta$ to about $10^{-6}@zeta_{@max}$ and $10^{-8}@zeta_{@max}$, keeping 20 sign-penalty positions. ",
                "Recompute the reference and the one-SE region on each grid."),12,0,6)
    for(v in c("plain","prior")) {
      band(tag(if(v=="plain")"Marginal directions" else "True signal directions / oracle-assisted",
          "The last four rows use the truth for selection"),19)
      pp <- dual(cols,"Selection rule",w=142,pt=10.55,h=14.35,cap=c("150 values of $@zeta$","199 values of $@zeta$"))
      dualrows(pp,labs,list(get(s,"long",v),get(s,"deep",v)),cols,gr)
    }
    band(tag("The one-SE region and grid boundaries","Average over 200 replicates unless restricted below"),20)
    z <- r[setting==s]
    z <- z[order(match(grid,c("main","long","deep")),variant)]
    stopifnot(nrow(z)==6L,all(z$reps==200L))
    last <- function(k) {
      w <- x[setting==s]
      pct(w$last[match(paste(z$grid,paste0(z$variant,"_",k)),paste(w$grid,w$id))])
    }
    tb <- panel(c("Guide","Grid","Cells","Grid @%","Better @%","Fewer rev. @%","Worst RPE","Eligible","None left @%","Any recovery @%","Adaptive @%","SUNI @%"),
         c(1.45,.7,.9,.9,1.05,1.1,1,.85,1.1,1.2,1,1),groups=list(c(2,"Design"),c(5,"Members of the region"),c(3,"Replicates with adaptive reversals"),c(2,"Minimum at last $@zeta$")),pt=11.6,height=16)
    tb(cbind(ifelse(z$variant=="prior","Oracle","Marginal"),rep(c(100,150,199),each=2),count(z$set_size),pct(z$set_share_grid),pct(z$share_better),pct(z$share_fewer_rev),score(z$worst_rpe),z$reps_ada_rev,pct(z$p_member_fixes_all_rev),pct(z$p_member_true_sign),last("ada0"),last("cvmin")))
    note("Cells is mean region size. Grid is its percentage of valid cells. Better is the percentage of members with fewer bad sign changes, at least as many good changes and no new errors relative to the adaptive minimum. Fewer rev. compares reversal counts to the same fit. Worst RPE averages each replicate's maximum in the region.",11.1,5,1)
    note("Eligible counts replicates with at least one adaptive reversal. Among these, None left means some member has zero reversals, allowing deletions. Any recovery means some member restores at least one baseline reversal to the true sign. The last two columns report the percentage of CV minima at the grid boundary.",11.1,1,1)
    footnotes(key2,10.8)
  }
  finish()
}
if(5%in%pick) region()
