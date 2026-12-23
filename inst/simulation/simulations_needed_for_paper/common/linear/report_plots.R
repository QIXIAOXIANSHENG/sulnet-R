# Plot companion to the full Gaussian tables. Run from simulations_needed_for_paper.
source("common/linear/report_layout.R")
suppressPackageStartupMessages(library(ggplot2))
trial <- "trial" %in% commandArgs(TRUE)
dst <- if(trial) file.path(Sys.getenv("AUDITDIR"),"plots.pdf") else file.path(pdf_dir,"SUNI_figures.pdf")
pdf(dst,width=13.5,height=9.5,useDingbats=FALSE,family="Helvetica",paper="special")
theme_set(theme_minimal(base_size=13) +
  theme(plot.title.position="plot",plot.caption.position="plot",
    plot.title=element_text(size=21,face="bold",colour=ink,margin=margin(b=8)),
    plot.subtitle=element_text(size=12.5,colour=slate,margin=margin(b=20),lineheight=1.15),
    plot.caption=element_text(size=10.5,colour=slate,hjust=0,margin=margin(t=15)),
    plot.margin=margin(25,29,18,29),
    axis.title=element_text(colour=ink,size=12),axis.text=element_text(colour=ink,size=11),
    legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=11,colour=ink),
    panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
    panel.grid.major.y=element_line(colour="#E0E8EE",linewidth=.4),
    strip.background=element_rect(fill=pale,colour=NA),
    strip.text=element_text(face="bold",colour=ink,size=11.5,margin=margin(6,6,6,6)),
    panel.spacing=grid::unit(1.2,"lines")))
pg <- 0
show_plot <- function(p,section,title,sub,note) {
  pg <<- pg + 1
  print(p + labs(title=title,subtitle=sub,caption=sprintf("SUNI     /     %s      +      %02d          %s",section,pg,note)))
}
pal <- c(teal,"#C55D2D","#4673AB","#7C558E","#6B7751","#A6304B",ink)
percent <- function(x) paste0(round(x*100),"%")
base <- lapply(1:5,function(i)read_study(i,"summary",TRUE))
ids <- c("lasso","adalasso_uni","adalasso_lasso","uniLasso_loo","uniLasso","asymLASSO",
         "suni_uni","suni_lasso","suni_enet","suni_ridge","suni_relaxed")
labs11 <- c("Lasso","Ada-U","Ada-L","Uni-LOO","Uni","Asym","S-Uni","S-Lasso","S-Enet","S-Ridge","S-Relax")
for (ru in c("min","1se")) {
  x <- base[[1]][metric=="rpe" & id%in%paste0(ids,".",ru)]
  x[,method:=factor(sub("[.].*$","",id),ids,labs11)]
  x[,relative:=log2(mean/mean[method=="Lasso"]),by=setting]
  x[,design:=factor(setting,rev(unique(setting)),rev(c("B1  Independent","B2  AR blocks",
    "M1","M2","M3","M4","M5  /  B3","M6","M7","M8","M9","M10  /  B7","B4  Positive","B5  Aligned","B6  Conflict")))]
  p <- ggplot(x,aes(method,design)) + geom_tile(aes(fill=pmax(-1,pmin(1,relative))),colour="white",linewidth=.7) +
    geom_text(aes(label=sprintf("%.3f",mean),colour=abs(relative)>.69),size=3.6) +
    scale_color_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none") +
    scale_fill_gradient2(low=teal,mid="#FAFAF9",high="#A63B28",limits=c(-1,1),breaks=-1:1,
       labels=c("Half or lower","Same as lasso","Twice or higher"),guide=guide_colourbar(barwidth=20,barheight=.65)) +
    scale_x_discrete(position="top",expand=c(0,0)) + scale_y_discrete(expand=c(0,0)) +
    labs(x=NULL,y=NULL) + theme(panel.grid=element_blank(),axis.text.x=element_text(face="bold"))
  show_plot(p,"01",paste("Benchmark prediction at the",if(ru=="min") "CV minimum" else "one-SE choice"),
     "Cells show population RPE. Shading compares each cell to lasso in the same row. Lower RPE is better.",
     "S- denotes a SUNI guide. Ada-U and Ada-L are adaptive lasso. M4 uses the original grid here. See the next grid comparison.")
}
m <- check("m4")[endsWith(id,".min")]
k <- c("suni_uni.min","suni_lasso.min","suni_enet.min","suni_ridge.min","suni_relaxed.min")
m[,Guide:=factor(id,k,c("Univariate","Lasso","Elastic net","Ridge","Relaxed"))]
a <- rbind(m[,.(Guide,Points=100,RPE=old,End=old_end)],m[,.(Guide,Points=150,RPE=new,End=new_end)])
if(!trial) {
  xx <- check("m4_deep")[rule=="min"]
  a <- rbind(a,data.table(Guide=factor("Relaxed",levels=levels(a$Guide)),Points=199,RPE=xx$deep,End=xx$deep_end))
}
a <- melt(a,id.vars=c("Guide","Points"),variable.name="Measure")
a[,Measure:=factor(Measure,c("RPE","End"),c("Mean population RPE","Share at the last penalty"))]
a[,disp:=ifelse(Measure=="Mean population RPE",sprintf("%.3f",value),sprintf("%.1f%%",100*value))]
a[Guide=="Ridge" & Measure=="Mean population RPE",disp:=sprintf("%.4f",value)]
p <- ggplot(a,aes(factor(Points),value,group=1)) + geom_line(colour="#98ACBA",linewidth=.9)+
  geom_point(colour=teal,size=3.2)+geom_text(aes(label=disp),vjust=-1.1,size=3.4,colour=ink) +
  facet_wrap(vars(Measure,Guide),ncol=5,scales="free") +
  scale_y_continuous(expand=expansion(mult=c(.14,.26)),breaks=scales::breaks_pretty(n=3))+
  labs(x="Number of zeta values",y=NULL)+theme(strip.text=element_text(size=10))
show_plot(p,"01","Model 4 is sensitive to the search range",
 "The zeta path is extended at the original log spacing. Panel scales vary to show the change within each guide.",
 "The grid minimum may move when the automatic sign penalties change. The 199-point extension targets the relaxed guide only.")
S <- read_study(2,"settings")
z <- merge(base[[2]][,!"n"],S,by="setting")
use <- paste0(c("suni_uni","suni_lasso","adalasso_uni","uniLasso_loo","lasso"),".min")
z <- z[id%in%use]
z[,method:=factor(id,use,c("SUNI univariate","SUNI lasso","Adaptive univariate","UniLasso LOO","Lasso"))]
z[,design:=factor(scenario,unique(S$scenario),tools::toTitleCase(short(unique(S$scenario))))]
for (v in c("snr","n","p","s")) for (met in c("rpe","reversed")) {
  a <- z[(sweep==v|sweep=="base") & metric==met]
  xl <- c(snr="Signal-to-noise ratio",n="Training observations",p="Predictors",s="Active predictors")[[v]]
  yl <- if(met=="rpe") "Population RPE" else "Reversed signals"
  a[,axis:=factor(get(v),sort(unique(get(v))))]
  p <- ggplot(a,aes(axis,mean,colour=method,group=method))+
      geom_line(linewidth=.8)+geom_point(aes(shape=method),size=2.1)+facet_wrap(vars(design),scales="free_y",ncol=3)+
      scale_color_manual(values=pal)+labs(x=xl,y=yl)
  show_plot(p,"02",paste(yl,"by",tolower(xl)),
      "CV minimum for five reference methods. Each panel varies one factor. Vertical scales are specific to the panel.",
      "Baseline n = 200, p = 500, s = 12 and SNR = 3. The full tables include all guides and selection rules.")
}
tr <- read_study(3,"transitions")
for (it in c("sign","max","max_sp")) {
  a <- tr[interface==it & rule=="min" & n_bad>0]
  a[,design:=factor(setting,unique(setting),c("B4 positive","B6 conflict","B6c correlated","CPS1985","CPS alternate grid"))]
  a[,sc:=factor(scenario,rev(unique(scenario)))]
  b <- melt(a,id.vars=c("design","sc","n_bad"),measure.vars=c("bad_true","bad_omitted","bad_follow"))
  b[,status:=factor(variable,c("bad_true","bad_omitted","bad_follow"),c("True direction","Omitted","Followed wrong label"))]
  p <- ggplot(b,aes(sc,value/n_bad,fill=status)) + geom_col(width=.72)+coord_flip()+
      scale_y_continuous(labels=percent,breaks=seq(0,1,.25),expand=c(0,0)) +
      scale_fill_manual(values=c(teal,"#B7C7D3","#C65032"))+
      facet_wrap(vars(design),ncol=2)+labs(x=NULL,y="Share of incorrectly labeled signals")
  show_plot(p,"03",paste("What happens to incorrect priors?",c(sign="Directions only",max="Maximum anchor",max_sp="Supplied signs only")[[it]]),
      "The three outcomes partition the incorrectly labeled active coefficients. Each bar uses the CV minimum.",
      "Shares pool signals across replicates. Scenarios with no incorrect active labels are excluded. CPS uses the same rows on two grids.")
}
for (met in c("error","correct","reversed")) {
  a <- base[[4]][startsWith(setting,"A_") & grepl("^sign:(cov|target)",id) &
    grepl("[.](min|1se|tau0|tauInf)$",id)]
  a <- if(met=="error") a[metric %in% c("rpe","rpe_test")] else a[metric==met]
  a[,rule:=factor(sub(".*[.]","",id),c("min","1se","tau0","tauInf"),c("CV minimum","One-SE","Zero penalty","Hard constraint"))]
  a[,target:=grepl("target",id)]
  a[,x:=as.numeric(sub("[.].*","",sub("^sign:cov","",sub("sign:target","sign:cov25",id))))/100]
  a[,design:=sub("^4A   /   ","",short(setting))]
  yname <- c(error="Relative prediction error",correct="Correct signals",reversed="Reversed signals")[[met]]
  p <- ggplot(a[target==FALSE],aes(x,mean,group=rule,colour=rule)) + geom_line(linewidth=.8)+
    geom_errorbar(aes(ymin=mean-se,ymax=mean+se),width=.02,linewidth=.45)+geom_point(size=2)+
    geom_point(data=a[target==TRUE],shape=17,size=3.1)+facet_wrap(vars(design),scales="free_y",ncol=2) +
    scale_color_manual(values=pal)+scale_x_continuous(breaks=seq(0,1,.25),labels=percent)+labs(x="Correct sign coverage",y=yname)
  show_plot(p,"04A",paste(yname,"as correct coverage grows"),
      "Circles use nested random subsets. Triangles target all three conflict signals. Bars span one Monte Carlo SE.",
      "Boston uses held-out rows. Other designs use population RPE. Vertical scales vary by panel.")
}
y <- read_study(4,"theorem4")
for (met in c("rpe","fp_in_G","over_correct")) {
  a <- y[rule=="min"]
  a[,design:=sub("^4B   /   ","",short(setting))]
  a[,group:=factor(Grow,unique(Grow),sub("^r","",gsub("_","+",unique(Grow))))]
  a[,type:=factor(direction,c("marg","orac"),c("Marginal","Oracle"))]
  yname <- c(rpe="Population RPE",fp_in_G="False positives inside G",over_correct="Correct signals outside G")[[met]]
  p <- ggplot(a,aes(group,get(met),colour=L,shape=type))+
    geom_point(size=2.5,position=position_dodge(width=.65))+
    scale_color_manual(values=pal)+scale_shape_manual(values=c(16,2))+
    facet_wrap(vars(design),ncol=2,scales="free")+
    labs(x="Favored signals + favored nulls",y=yname)+theme(axis.text.x=element_text(size=9.5))
  show_plot(p,"04B",paste(yname,"under two guide magnitudes"),
     "Each group compares three magnitude ratios at the CV minimum. Points use the more accurate full-data fits at the original penalties.",
     "L1 = 1, L2 = sqrt(log p), L3 = 2 sqrt(log p). Open triangles use true signal directions. Axes vary by panel.")
}
a <- read_study(5,"summary_long")
rules <- words("plain_ada0 plain_uniInf plain_ada1 plain_cvmin plain_cv1se plain_anch05 plain_anch1 prior_anch1 plain_orc_rev plain_orc_tw")
rule_labels <- c("Adaptive min","Hard min","Adaptive 1-SE","CV min","Package 1-SE","Anchored half-SE",
                 "Anchored 1-SE","Oracle directions 1-SE","Oracle reversals","Oracle bad twists")
for (m in c("rpe","rev","correct","fp")) {
  b <- a[method %in% rules & metric==m]
  b[,Selection:=factor(method,rev(rules),rev(rule_labels))]
  b[,Grid:=factor(grid,c("main","long","deep"),c("Main","Long","Deep"))]
  b[,Design:=short(setting)]
  pd <- position_dodge(width=.68)
  yname <- c(rpe="Population RPE",rev="Reversed signals",correct="Correct signals",fp="False positives")[[m]]
  p <- ggplot(b,aes(mean,Selection,colour=Grid))+
      geom_errorbar(aes(xmin=mean-se,xmax=mean+se),width=.12,orientation="y",position=pd,linewidth=.6)+
      geom_point(position=pd,size=2.2)+facet_wrap(vars(Design),scales="free_x",ncol=3) +
      scale_color_manual(values=pal)+scale_x_continuous(limits=function(r) if(r[2]==0) c(0,1) else c(max(0,r[1]),r[2]),
       expand=expansion(mult=c(.06,.06)))+labs(x=yname,y=NULL)+
      theme(panel.grid.major.y=element_line(colour=pale),panel.grid.major.x=element_line(colour=line))
  show_plot(p,"05",paste(yname,"across three search ranges"),
     "Points show means. Horizontal bars extend one Monte Carlo SE on either side. Each panel uses its own horizontal scale.",
     if(m=="fp") "All nine Computers predictors are active, so false positives are impossible. Oracle rules use the simulated truth." else
       "Oracle directions and oracle selections use simulated truth. A smaller reversal count can result from setting more coefficients to zero.")
}
u <- read_study(5,"sign_fate")[method%in%rules & grid=="main" & method!="plain_ada0"]
u[,Selection:=factor(method,rev(rules),rev(rule_labels))]
u[,Design:=short(setting)]
b <- melt(u,id.vars=c("Design","Selection","ada_rev_total"),measure.vars=c("rev_to_true","rev_to_zero","rev_still"))
b[,status:=factor(variable,c("rev_to_true","rev_to_zero","rev_still"),c("Recovered","Omitted","Still reversed"))]
p <- ggplot(b,aes(Selection,value/ada_rev_total,fill=status))+
  geom_col(width=.7,position=position_stack(reverse=TRUE))+coord_flip()+
  scale_fill_manual(values=c(teal,"#B9CAD5","#C65032"))+
  facet_wrap(vars(Design),ncol=3)+scale_y_continuous(labels=percent,breaks=seq(0,1,.25),expand=c(0,0))+
  theme(panel.spacing.x=grid::unit(2.5,"lines"))+
  labs(x=NULL,y="Share of baseline reversals")
show_plot(p,"05","Where do reversed signals go?",
  "Each bar tracks the individual signals reversed by that variant's adaptive minimum on the main grid.",
  "Removing a reversal can mean recovering the true sign or setting the signal to zero. Newly created errors are counted separately.")
b <- u[,.(Design,Selection,Lost=-correct_lost/reps,Gained=correct_gained/reps)]
b <- melt(b,id.vars=c("Design","Selection"))
p <- ggplot(b,aes(Selection,value,fill=variable)) + geom_col(width=.65)+geom_hline(yintercept=0,colour=ink) +
    coord_flip()+facet_wrap(vars(Design),ncol=3,scales="free_x")+
    scale_fill_manual(values=c("#B75134",teal)) +labs(x=NULL,y="Mean number of previously correct signals lost (left) and newly correct signals gained (right)")
show_plot(p,"05","Correct signs lost and gained",
    "Signal-level transitions relative to the matched adaptive minimum. The same replicate can have both losses and gains.",
    "The prior uses its own baseline. Axes differ by design. Bar lengths do not count changes to null predictors.")
# The first prespecified replicate of each design. No selection on the outcome.
rsets <- list(); marker <- list()
for (s in unique(a$setting)) {
  path <- sort(list.files(file.path(dirs[5],"refined",s),pattern="[.]rds$",full.names=TRUE))[1]
  r <- readRDS(path)
  for(v in c("Plain","True directions (oracle)")) {
    t <- if(v=="Plain")r$main else r$main$prior
    g <- t$grid
    within <- g$cvm <= r$main$Rset[["ref_cvm"]] + r$main$Rset[["ref_se"]]
    d <- as.data.table(expand.grid(k=seq_len(nrow(g$cvm)),pos=rev(seq_len(ncol(g$cvm)))))
    d[,rev:=ifelse(as.vector(within),as.vector(g$met$rev),NA_real_)]
    label <- paste(short(s),"/ replicate",r$rep)
    rsets[[length(rsets)+1]] <- d[,.(Design=label,Direction=v,k,pos,rev)]
    m <- t$rules[c("ada0","anch1"),]
    marker[[length(marker)+1]] <- data.table(Design=label,Direction=v,
      k=m[,"k"],pos=21-m[,"a"],Rule=c("Adaptive minimum","Anchored 1-SE"))
  }
}
mm <- rbindlist(rsets)
mm[,bin:=factor(pmin(rev,3),0:3,c("0","1","2","3 or more"))]
p <- ggplot(mm,aes(k,pos)) + geom_raster(aes(fill=bin))+
  geom_point(data=rbindlist(marker),aes(shape=Rule),size=3.1,colour=ink,stroke=1.1,fill="white")+
  scale_shape_manual(values=c(21,24))+
  facet_grid(Design~Direction)+scale_fill_manual(values=c("#85CBB6","#FFE0A6","#ED955D","#B14438"),
    drop=TRUE,na.value="#F0F3F6",na.translate=TRUE,breaks=levels(droplevels(mm$bin)))+
  scale_x_continuous(breaks=c(1,25,50,75,100),expand=expansion(add=2))+
  scale_y_continuous(breaks=c(1,10,20),labels=c("Zero","10","Hard"),expand=expansion(add=.9))+
  labs(x="Zeta index from largest to smallest",y="Sign-penalty position")+
  theme(panel.grid=element_blank(),strip.text.y=element_text(size=9,angle=0))
show_plot(p,"05","Reversals inside the one-SE region",
     "Colors give reversed signal counts. Gray cells fall outside the shared cutoff. Each row shows the first main-grid replicate for that design.",
     "Circles and triangles can coincide. The right column uses the true directions on active signals. Sign penalties vary by zeta.")
a <- check("control")[rule=="tau0"]
a[,Design:=sub("^4B   /   ","",short(setting))]
p <- ggplot(a,aes(old_max,reorder(Design,old_max))) + geom_segment(aes(xend=0,yend=reorder(Design,old_max)),linewidth=.9,colour=line)+
    geom_point(size=4,colour=rust)+geom_point(aes(x=new_max),size=3,colour=teal)+
    geom_text(aes(label=fmt(old_max)),hjust=-.22,size=4,colour=ink)+
    scale_x_continuous(expand=expansion(mult=c(.035,.18)))+
    theme(panel.grid.major.x=element_line(colour=pale),panel.grid.major.y=element_blank())+
    labs(x="Largest absolute RPE gap between marginal and oracle directions",y=NULL)
show_plot(p,"04B","The sign-free comparison after numerical refinement",
     "Orange marks the largest original difference. Green marks the revised difference, zero in all six designs.",
     "The 16,800 paired controls share the same absolute guide magnitudes and zeta. The CV choices are fixed.")
invisible(dev.off())
message(pg," figure pages in ",dst)
