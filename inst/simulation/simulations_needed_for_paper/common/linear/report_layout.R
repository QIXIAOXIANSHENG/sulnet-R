# Typeset vector tables, then add a PDF outline with pdfTeX.
# Base graphics use physical points throughout, on a 16 x 12 inch page.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
pdf_dir <- normalizePath("output/pdf", mustWork = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
pdf_dir <- normalizePath(pdf_dir)
dirs <- file.path(c("study1_benchmarks","study2_sensitivity","study3_incorrect_priors",
                    "study4_informative_priors","study5_rashomon"),"linear","results")
read_study <- function(i, name, core = FALSE)
  fread(file.path(dirs[i],paste0(if (core && i == 5) "core_", name, ".csv")))
check <- function(name) fread(file.path("output/checks", paste0(name,".csv")))
labels <- c("Benchmarks","Sensitivity","Incorrect priors","Informative priors","Rashomon region")
short <- function(s) {
  s <- sub("^p16_.*", "Computers", sub("^p12_.*", "Equity premium", s))
  s <- sub("^mixD_snr5$", "mixD", s)
  s <- sub("^B1_.*", "B1   Independent", sub("^B2_.*","B2   AR(1) blocks",s))
  s <- sub("^cps_ntgrid$", "CPS1985   /   negative threshold", sub("^cps$","CPS1985",s))
  s <- sub("^A_boston$", "BostonHousing2",s)
  s <- gsub("(^|_)clean_", "\\1clean ", s)
  s <- gsub("(^|_)correlated_", "\\1correlated ", s)
  s <- sub("^A_","4A   /   ",sub("^T_","4B   /   ",s))
  s <- gsub("_", " ",s)
  s <- gsub("snr","SNR ",s)
  s <- gsub("0p75","0.75",gsub("1p5","1.5",s))
  s
}
ink <- "#132F4A"; slate <- "#486279"; teal <- "#00756D"; wine <- "#923F43"
pale <- "#EEF4F7"; mint <- "#DDF2EB"; line <- "#C9D8E0"; rust <- "#B45227"
fmt <- function(x) {
  if (!is.numeric(x)) return(ifelse(is.na(x), "-", as.character(x)))
  z <- abs(x)
  y <- rep("-",length(x))
  ok <- is.finite(x)
  y[ok & z == 0] <- "0"
  for (i in 0:4) {
    w <- ok & z > 0 & z >= 10^(3-i) & z < 10^(4-i)
    y[w] <- sprintf(paste0("%.", i, "f"), x[w])
  }
  w <- ok & z > 0 & z < .1 & z >= .001
  y[w] <- sprintf("%.4f",x[w])
  w <- ok & ((z > 0 & z < .001) | z >= 10000)
  y[w] <- sub("e([+-])0?", "e\\1", sprintf("%.2e",x[w]))
  w <- ok & x == round(x) & z < 1e6
  y[w] <- sprintf("%.0f",x[w])
  y
}
ms <- function(x,se) ifelse(is.finite(se) & is.finite(x),paste0(fmt(x)," (",fmt(se),")"),fmt(x))
pages <- list()
add <- function(sec, topic, title, subtitle, x, note, left = 1L, nmax = 37L, hi = NULL) {
  if (!nrow(x)) return(invisible(NULL))
  x <- as.data.frame(x,check.names = FALSE)
  stopifnot(ncol(x) >= 2, !anyDuplicated(names(x)))
  x[] <- lapply(x,fmt)
  nr <- nrow(x)
  cuts <- ceiling(nr / nmax)
  # Keep multi-page tables balanced and never leave a single row behind.
  size <- ceiling(nr / cuts)
  for (k in seq_len(cuts)) {
    ix <- seq.int((k-1L)*size+1L, min(nr,k*size))
    pages[[length(pages)+1L]] <<- list(sec=sec,topic=topic,title=title,sub=subtitle,
      x=x[ix,,drop=FALSE],note=note,left=left,hi=hi[ix],
      part=if(cuts>1) paste(k,"/",cuts) else "")
  }
}
raw_table <- function(x, cols, heads) {
  stopifnot(length(cols) == length(heads),all(cols %in% names(x)))
  setNames(as.data.frame(x)[cols], heads)
}
select_table <- function(x,cols,heads) {
  present <- cols %in% names(x)
  raw_table(x,cols[present],heads[present])
}
words <- function(s) strsplit(s, " ", fixed=TRUE)[[1]]
wide <- function(x, keys, value = "mean", metric = "metric") {
  z <- copy(x)
  stopifnot(!anyDuplicated(z[,c(keys,metric),with=FALSE]))
  z[, val := ms(get(value), se)]
  dcast(z, as.formula(paste(paste(keys,collapse="+"),"~",metric)), value.var="val")
}
box <- function(x,y,r,b,fill) rect(x,y,r,b,col=fill,border=NA)
txt <- function(x,y,s,pt=11,clr=ink,bold=FALSE,adj=0) {
  text(x,y,s,cex=pt/10,col=clr,font=if (bold) 2L else 1L,adj=c(adj,.5))
}
measure <- function(s,pt=10,bold=FALSE) strwidth(s,cex=pt/10,font=if (bold) 2L else 1L)
checked <- function(x,y,s,pt=11,clr=ink,bold=FALSE,limit=1078) {
  if (max(measure(s,pt,bold)) > limit) stop("Text too long: ",paste(s,collapse=" "))
  txt(x,y,s,pt,clr,bold)
}
start_page <- function(sec, right, page, total, title, subtitle) {
  par(mar=rep(0,4),xaxs="i",yaxs="i",ps=10,cex=1)
  plot.new()
  plot.window(xlim=c(0,1152),ylim=c(0,864))
  box(0,858,1152,864,teal)
  txt(36,828,"SUNI    /    GAUSSIAN SIMULATIONS",11,teal,TRUE)
  txt(1116,828,toupper(sec),11,slate,TRUE,1)
  checked(36,790,title,24,ink,TRUE,960)
  txt(1116,790,right,13,teal,TRUE,1)
  checked(36,760,subtitle,12,slate)
  box(36,43,1116,44,line)
  txt(36,23,"RESEARCH TABLES     /     DECEMBER 2026",9,slate,TRUE)
  txt(576,23,"SUNI    /    Linear simulations",10,slate,FALSE,.5)
  txt(1116,23,paste(page,"  /  ",total),10,ink,TRUE,1)
}
draw_page <- function(p,i,n) {
  start_page(p$sec,p$part,i,n,p$title,p$sub)
  x <- p$x
  nc <- ncol(x)
  nr <- nrow(x)
  # Allocate from the longest actual string in each column. Never clip text.
  minw <- pmax(vapply(x,function(v)max(measure(v,10)),0),measure(names(x),10,TRUE))
  fs <- min(11.3,10*(1080-nc*10)/sum(minw))
  if (fs < 7.1) stop("Table too wide at ", i, " (",round(fs,2),") ",p$title)
  w <- minw*fs/10 + 10
  w <- w + (1080-sum(w))*sqrt(w)/sum(sqrt(w))
  xx <- 36 + c(0,cumsum(w))
  lh <- min(30,635/nr)
  yy <- 707 - (seq_len(nr)-.5)*lh
  box(36,708,1116,737,ink)
  band <- seq_len(nr) %% 2L == 0L
  box(36,yy[band]-lh/2,1116,yy[band]+lh/2,pale)
  if (length(p$hi) && any(p$hi)) box(36,yy[p$hi]-lh/2,1116,yy[p$hi]+lh/2,mint)
  box(36,707-nr*lh,1116,708-nr*lh,line)
  for(j in seq_len(nc)) {
    l <- j <= p$left
    ax <- if(l) xx[j]+5 else xx[j+1]-5
    txt(ax,722,names(x)[j],min(10.5,fs),"white",TRUE,!l)
    fg <- ifelse(x[[j]]=="-","#9DAEB9",if(l) ink else if(j==p$left+1) teal else "#203951")
    txt(ax,yy,x[[j]],fs,fg,FALSE,!l)
  }
  checked(36,57,p$note,10,slate)
  fs
}
# Build an outline with study and setting destinations. No rasterization.
outline_pdf <- function(input, dest, sec, topic) {
  pos <- getwd()
  on.exit(setwd(pos))
  setwd(dirname(input))
  nm <- basename(input)
  esc <- function(s) gsub("[^a-zA-Z0-9 .,+/=-]", " ", s)
  stopifnot(length(sec)==length(topic))
  n <- length(sec)
  starts <- which(!duplicated(rleid(sec)))
  cmd <- c("\\pdfoutput=1","\\pdfminorversion=5","\\pdfcompresslevel=9",
           "\\pdfhorigin=0pt\\pdfvorigin=0pt","\\pdfpagewidth=1152bp\\pdfpageheight=864bp",
           "\\pdfinfo{/Title (SUNI - Gaussian simulation tables) /Subject (Five studies and numerical checks)}")
  for (k in seq_along(starts)) {
    first <- starts[k]
    last <- if(k<length(starts)) starts[k+1]-1L else n
    ix <- first:last
    ix <- ix[!duplicated(rleid(topic[ix]))]
    cmd <- c(cmd, sprintf("\\pdfoutline goto name {p%d} count -%d {%s}",first,length(ix),esc(sec[first])),
             sprintf("\\pdfoutline goto name {p%d} {%s}",ix,esc(topic[ix])))
  }
  cmd <- c(cmd,sprintf("\\pdfximage page %d {%s}\\shipout\\hbox{\\pdfdest name {p%d} fit\\pdfrefximage\\pdflastximage}",seq_len(n),nm,seq_len(n)),"\\end")
  writeLines(cmd,"index.tex")
  st <- system2("pdftex",c("-interaction=nonstopmode","-halt-on-error","index.tex"),stdout="index.stdout",stderr="index.stderr")
  if (st != 0L) stop(paste(tail(readLines("index.stdout"),20),collapse="\n"))
  stopifnot(file.copy("index.pdf",dest,overwrite=TRUE))
}
