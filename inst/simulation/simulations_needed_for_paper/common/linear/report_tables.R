# Run from simulations_needed_for_paper after summarize_linear.R and review checks.
source("common/linear/report_layout.R")
trial <- "trial" %in% commandArgs(TRUE)
overview <- list()
stats <- pairs <- misc <- list()
study <- paste("Study",seq_len(5),"/",labels)
for(i in 1:5) {
  x <- read_study(i,"summary",TRUE)
  p <- read_study(i,"paired",TRUE)
  t <- read_study(i,"tau_categories",TRUE)
  runs <- read_study(i,"replicates_per_setting",TRUE)
  stopifnot(all(runs$ok == 200), all(runs$task_errors == 0),all(p$n==200),
            max(abs(p$mean_a-p$mean_b-p$diff)) < 1e-8)
  if(!trial) stopifnot(all(t[endsWith(id,".tauInf"),tau_inf_col] == 1),
                       all(t[endsWith(id,".tau0"),tau_zero_col] == 1),
                       all(t$tau_inf_col+t$tau_zero_col <= 1+1e-10))
  ix <- unique(x$setting)
  if(i==2) ix <- read_study(2,"settings")$setting
  stopifnot(setequal(ix,x$setting))
  obs <- x[metric %in% c("cvm","cvsd"), .(min_cv=min(n)), by=setting]
  runs <- merge(runs,obs,by="setting")
  runs[,study:=i]
  overview[[i]] <- runs
  # The different loss definitions are always kept apart in detailed tables.
  av <- wide(x,c("setting","id"))
  av <- av[unique(x[,.(setting,id)]),on=.(setting,id)]
  cv_count <- x[metric=="cvm",.(setting,id,n)]
  av[cv_count,on=.(setting,id),cv_n:=i.n]
  av[is.na(cv_n),cv_n:=0]
  tr <- merge(t,av[,.(setting,id,cv_n)],by=c("setting","id"))
  pa <- wide(p,c("setting","id","ref"),"diff")
  pa <- pa[unique(p[,.(setting,id,ref)]),on=.(setting,id,ref)]
  stats[[i]] <- list(x=x,a=av,pa=pa,t=tr,ix=ix)
}
# Navigation. Include page-specific information once at the front.
guide <- "Guide"
add(guide,"Reading the tables","Gaussian simulations for the SUNI paper",
    "Five studies   /   132 task settings   /   26,400 replicate files   /   200 replicates per setting",
    data.frame(Topic=c("Scope","Navigation","Current analyses","Uncertainty","Paired differences",
      "RPE","Test RPE","Signal accuracy","Model size","Sign outcomes","CV","Penalty endpoints",
      "Numerical changes","Sensitivity analyses","Earlier evidence","Limitations"),
      Interpretation=c(
       "All registered Gaussian designs and all fitted rules are included. Reused settings appear beside the experiments that reference them.",
       "Use the PDF outline for each study and setting. The next page lists page ranges. Search for exact fit IDs, for example suni_uni.min.",
       "Studies 1 to 5 use sulnet 0.5.2. Original data, folds and selected penalties were retained except for the explicit hard-endpoint comparisons.",
       "A value in parentheses is a Monte Carlo SE across replicates. A dash indicates an unavailable or undefined quantity. Zero means zero.",
       "The first fit minus its reference, paired by replicate. Negative changes benefit error and false-positive counts. Positive changes benefit recovery.",
       "Expected squared error for the noise-free mean divided by noise variance. It includes the intercept. Lower is better. No noise floor is added.",
       "Noise-free test-set error in noise-variance units. CPS1985 and Boston use held-out rows. M1 to M10 also have population RPE.",
       "Correct, omitted and reversed count active coefficients. Their sum is s. Sign agreement includes nulls. Exact means exact signed support.",
       "Support counts nonzero slopes. TP and FP count selected active and null variables. SSE is squared slope error. Relative SSE divides by signal norm squared.",
       "Omitting a reversed coefficient removes an error but does not recover its direction. Study 5 separates individual gains and losses.",
       "CV loss is on the response scale. CV SE is the within-fit error estimate. CV n counts finite scores. Fit performance uses all 200 replicates.",
       "Zero and Inf refer to the actual sign penalty. Compatible means saturation already occurs at zero. See the method key for all other categories.",
       "Constrained endpoints were re-estimated where a grid collapsed. Study 4B uses more accurate full-data fits at the original CV choices.",
       "The extended Model 4 path and Study 5 long and deep paths have separate results. A boundary selection can signal a truncated search.",
       "The historical appendix reports 240 settings and 500 replicates per setting from an earlier package. The overlapping runs are not independent.",
       "The archive, prior scenarios and screened designs support exploratory comparisons. Searching many entries can exaggerate a favorable contrast.")),
    "All rates are fractions on a zero-to-one scale. Tables round for reading. The accompanying CSV files retain full precision.",2)
# Placeholder filled after pagination.
pages[[2]] <- pages[[1]]
key <- data.frame(Code=c("min  /  1se","tau0  /  tau0_1se","tauInf","suni_uni  /  lasso  /  enet  /  ridge  /  relaxed",
 "adalasso_uni  /  adalasso_lasso","uniLasso  /  uniLasso_loo","asymLASSO","Compatible  /  zero  /  interior  /  saturated",
 "Z | conflict  /  fraction  /  twists","sign  /  max  /  max_sp","true  /  half  /  flip25, flip50, flipall",
 "noise  /  true_noise  /  flipall_noise","random  /  mix","cov  /  target  /  domain","rA_B  /  L1, L2, L3",
 "marg  /  orac","plain  /  prior","ada0  /  uniInf  /  ada05  /  ada1",
 "anch0  /  anch05  /  anch1","cvmin  /  cv1se","tau0se  /  tau1","orc_tw0  /  orc_tw  /  orc_rev  /  orc_W"),
 Meaning=c(
  "Minimum CV loss or the method's own one-standard-error rule. For SUNI, both search the fitted two-dimensional grid.",
  "The matched sign-free path, at its minimum and its own one-standard-error choice.",
  "CV minimum under hard sign constraints. A separate constrained CV path was run for 3,667 single-column cases.",
  "The suffix after suni_ identifies the full guide. The univariate, lasso, elastic net, ridge and relaxed guides use package defaults.",
  "Adaptive lasso with univariate or lasso pilot. An empty lasso pilot yields the intercept-only fallback.",
  "Univariate lasso without or with leave-one-out construction. The first stage precedes second-stage CV.",
  "Asymmetric lasso comparator. Endpoint equivalence is not assumed.",
  "If saturation is positive, classify the penalty as zero, strictly between zero and saturation, or at least saturation.",
  "Zero given positive saturation. Fraction is the clipped penalty / saturation, set to 1 if compatible. Twists count all guide disagreements.",
  "Directions only, maximum anchor, or maximum anchor with sign penalties only on supplied signs. Violations count supplied signs.",
  "Correct directions for all or half the signals, or reverse a specified fraction. Random subsets are shared across interfaces.",
  "Label nulls alone, also label all signals correctly, or also label every signal incorrectly.",
  "Independent random directions, or a mix of partial coverage, wrong labels and labeled nulls. See Study 3 for the realized counts.",
  "Percentage of signals labeled correctly, three targeted conflict signals, or Boston domain labels.",
  "G contains A active and B null predictors. L is 1, sqrt(log p) or twice sqrt(log p). The L1 fit is shared across G.",
  "Marginal directions or true directions on signals. Oracle information is only available in simulation.",
  "Study 5 uses observed marginal directions or oracle-assisted true directions. Each has its own adaptive baseline.",
  "Zero or infinite endpoint minimum, then the adaptive-path half-SE and one-SE choices under a common plain-endpoint budget.",
  "Anchored choices with zero, half or one SE above the better plain endpoint. Full-data grids are fixed across folds.",
  "Package choices. The one-SE rule uses the two-dimensional minimum and its own SE. It can exceed the anchored cutoff.",
  "Largest eligible sign penalty at the anchor zeta under a zero-SE or one-SE budget.",
  "Oracle objectives prioritize fewest bad twists on the adaptive path or grid, fewest reversals, or recovery of baseline errors."))
add(guide,"Method key","Methods, endpoints and prior information",
    "The row names match the saved selection IDs. Study 5 has a separate set of rules for the negative-threshold grid.",
    key,"CV selection can use the truth only for oracle rules. Oracle guides and informative prior scenarios use simulated truth during guide construction.",2)
screen <- "Overview / prediction"
bench <- new.env()
sys.source("study1_benchmarks/linear/tasks.R",bench)
bench <- as.data.table(bench$study_settings())[,.(Study="1",Setting=setting,n,p,s,SNR=snr)]
sens <- read_study(2,"settings")[,.(Study="2",Setting=setting,n,p,s,SNR=snr)]
more <- data.table(Study=c("3","3","4A","4A","4B","4B","4B","4B","5","5","5"),
    Setting=c("B4, B6 and B6c","CPS1985 under both grids","B5, B6 and B6c","BostonHousing2",
       "B5, B6 and B6c","B6 dimension sweep","B6 dimension sweep","B6 dimension sweep",
       "mixD","Computers","Equity premium"),
    n=c(200,267,200,253,200,200,200,200,500,250,100),
    p=c(500,15,500,12,500,250,1000,2000,60,9,12),
    s=c(12,9,12,8,12,12,12,12,38,9,11),
    SNR=c(3,0.5225197,3,3.423673,3,3,3,3,5,1,5))
add(guide,"Designs","Training sizes and signal counts",
    "The sensitivity study varies one factor at a time. Study 1 also uses the three clean baselines from Study 2. B3 is M5 and B7 is M10.",
    rbind(bench,more,sens),
    "n is training size, p is predictor count and s is support size. SNR is the design target or the empirical signal variance / noise variance for CPS and Boston.",2)
core_ids <- c("lasso","adalasso_uni","adalasso_lasso","uniLasso_loo","uniLasso","asymLASSO",
              "suni_uni","suni_lasso","suni_enet","suni_ridge","suni_relaxed")
for (i in 1:5) for (ru in c("min","1se")) {
  obj <- stats[[i]]
  z <- obj$x[id %in% paste0(core_ids,".",ru) & (metric=="rpe" |
     (metric=="rpe_test" & setting %in% c("cps","A_boston")))]
  z <- dcast(z,setting~id,value.var="mean")
  z <- z[order(match(setting,obj$ix))]
  z[,setting:=short(setting)]
  v <- raw_table(z,c("setting",paste0(core_ids,".",ru)),
      words("Design Lasso Ada-U Ada-L Uni-LOO Uni Asym S-Uni S-Lasso S-Enet S-Ridge S-Relax"))
  add(screen,labels[i],paste(labels[i],"/",if(ru=="min") "CV minimum" else "One-standard-error rule"),
    "Mean RPE for the common panel. CPS1985 and Boston use test RPE. The detailed pages show uncertainty and the other rules.",
    v,"Ada-U and Ada-L use univariate and lasso pilots. S- columns use SUNI with the indicated guide. Study 3's alternate CPS grid has its own controls.")
}
checks <- "Numerical checks"
diagnostic <- function(file,topic,title,sub,cols,heads,note,left=1) {
  z <- check(file)
  if("setting"%in%names(z)) z[,setting:=short(setting)]
  add(checks,topic,title,sub,raw_table(z,words(cols),words(heads)),note,left)
}
if(!trial) {
diagnostic("hard","Constrained CV","Explicit hard constraints on collapsed grids",
 "Each row covers only affected fits. CV changes exceed 1e-10. The zero check compares the two zero-path losses at the original selected index.",
 "study setting id n k_changed cv_changed max_zero_gap old new delta se max_delta support_changed",
 "Study Setting Selection N New-index New-CV Zero-gap Old-RPE New-RPE Change SE Max-abs Size-chg",
 "CPS and Boston use held-out RPE. Max-abs is the largest absolute RPE difference. Size-chg counts changes in model size.",3)
diagnostic("m4","Model 4","Model 4 with a longer penalty path",
 "Five SUNI guides and the same folds. The original 100 zeta values extend to 150 at the original logarithmic spacing. Changes are paired.",
 "id n old new delta se old_end beyond new_end old_support new_support cv_old cv_new",
 "Fit N RPE-100 RPE-150 Change SE End-100 Past-100 End-150 Size-100 Size-150 CV-100 CV-150",
 "A high share at the final penalty still warrants caution. Extending zeta can also change the automatic sign-penalty grid.")
diagnostic("m4_deep","Model 4","Model 4 / relaxed guide on 199 penalties",
 "Main, long and deep use 100, 150 and 199 zeta values. Change is deep minus long. The deepest grid is a follow-up to the original boundary finding.",
 "rule n main long deep delta se main_end long_end beyond deep_end computed n_warn",
 "Rule N RPE-100 RPE-150 RPE-199 Change SE End-100 End-150 Past-150 End-199 Computed Warned",
 "The deepest path reaches 1e-8 times the largest zeta. Warnings flag tiny prior magnitudes raised to the package floor. The tau0 rows have large errors.")
z <- wide(check("m4_metrics"),"id")
for (cset in list(words("rpe rpe_test sse rel_sse intercept_sq support tp fp"),words("correct omitted reversed exact_signed sign_acc conflict_correct"))) {
  add(checks,"Model 4","Model 4 extended path / performance","Extended 150-point grid. Each cell is a mean with its Monte Carlo SE.",
      select_table(z,c("id",cset),c("Fit",cset)),"The main benchmark tables retain the original grid to preserve comparability.")
}
z <- wide(check("m4_deep_metrics"),"id")
for (cset in list(words("rpe rpe_test sse rel_sse intercept_sq support tp fp"),words("correct omitted reversed exact_signed sign_acc conflict_correct"),
                  words("cvm cvsd zeta_first zeta_last tau_zero tau_inf frac n_twist"))) {
  add(checks,"Model 4","Model 4 / relaxed guide on the deepest grid","199-point grid. Each cell is a mean with its Monte Carlo SE.",
      select_table(z,c("id",cset),c("Fit",cset)),"The 199-point comparison was run for the relaxed guide only. This grid was chosen after observing boundary rates.")
}
}
diagnostic("direction_controls","Studies 3 and 4A","Numerical agreement at zero sign penalty",
 "Directions-only guides have matching magnitudes. These are separate numerical fits. Compare each zero rule to the no-label reference on its own grid.",
 "study setting id reference n k_diff support_diff max_cv mean se mean_abs max_abs",
 "Study Setting Fit Reference N Index-diff Size-diff Max-CV RPE-diff SE Mean-abs Max-abs",
 "RPE differences use the first fit minus the reference. Max-CV compares selected losses, which can be at different zeta values. Index-diff counts such changes.",4)
diagnostic("control","Study 4B","Agreement between directions at zero penalty",
 "Each magnitude configuration contributes once per replicate. Comparisons use the originally selected zeta. Size-diff counts unequal support sizes.",
 "setting rule n support_diff n_large n_huge old_max new_max old_marg old_orac new",
 "Design Rule Pairs Size-diff Gap>.001 Gap>.01 Old-max New-max Old-marg Old-orac Shared-RPE",
 "Gaps are absolute differences in RPE. Directions leave the zero-penalty objective unchanged. Both directions now use a common solution.",2)
diagnostic("precision","Study 4B","Full-data accuracy at the selected penalties",
 "The original CV choices are fixed. Each selection contributes once. KKT is the maximum slope optimality residual divided by zeta.",
 "setting rule n old new delta mean_abs max_delta n_large support_changed p99 max_kkt max_coef",
 "Design Rule Fits Old-RPE New-RPE Change Mean-abs Max-abs >.001 Size-chg KKT-p99 KKT-max Max-coef",
 "Changes refer to RPE. Max-coef is the largest absolute coefficient change including the intercept. Statistics pool dependent selections within a row.",2)
diagnostic("polish","Study 4B","Additional checks for the largest residuals",
 "For cells above 1e-4 after the tighter refit, solve the active-coordinate equations and verify feasibility, objective and stationarity.",
 "setting rep id before after iterations change","Design Replicate Selection KKT-before KKT-after Iterations Max-coef-change",
 "Before and after are scaled residuals. The coefficient change is relative to the tighter refit, prior to this final accuracy check.",3)
diagnostic("depth","Study 5","Sensitivity to the smallest penalty",
 "Paired RPE differences compare long to main and deep to long. The last four columns report grid-boundary rates.",
 "setting method main long deep delta_long se_long delta_deep se_deep main_end long_end beyond deep_end",
 "Design Rule Main Long Deep L-M SE-L D-L SE-D End-M End-L Past-L End-D",
 "Main, long and deep reach zeta ratios of 1e-4, 1e-6 and 1e-8. Prior rows use oracle directions. Past-L counts deep selections beyond the long path.",2)
diagnostic("ols","Study 5","How close is the adaptive minimum to least squares?",
 "Ordinary least squares uses every predictor, an intercept and the original folds. Last marks a selected minimum at the smallest zeta.",
 "setting grid last n ols adaptive delta se mean_abs max_abs dist cv_diff cv_max",
 "Design Grid Last N OLS-RPE Ada-RPE Change SE Mean-abs Max-abs Distance CV-diff CV-max",
 "Change is adaptive minus OLS. Distance is root mean squared prediction distance in noise SDs. CV differences use noise-variance units.",3)
pred <- words("rpe rpe_test sse rel_sse intercept_sq support tp fp")
pred_h <- words("RPE Test-RPE SSE Rel-SSE Int-sq Size TP FP")
acc <- words("correct omitted reversed exact_signed sign_acc conflict_correct")
acc_h <- words("Correct Omitted Reversed Exact Sign-agree Conflict-ok")
sel <- words("cv_n cvm cvsd zeta_first zeta_last tau_zero tau_inf frac n_twist")
sel_h <- words("CV-n CV-loss CV-SE First Last Tau-0 Tau-Inf Fraction Twists")
extra3 <- read_study(3,"transitions")
extra4 <- read_study(4,"theorem4")
extra4g <- read_study(4,"guide_ratio")
for(i in 1:5) {
  obj <- stats[[i]]
  sec <- study[i]
  for(s in obj$ix) {
    topic <- s
    name <- short(s)
    if(i==1 && s %in% c("M5","M10")) name <- paste(name," / ",if(s=="M5") "B3" else "B7")
    if(i==1 && startsWith(s,"clean_")) name <- paste0("B",match(s,obj$ix)-9,"   /   ",name)
    a <- obj$a[setting==s]
    t <- obj$t[setting==s]
    p <- obj$pa[setting==s]
    u <- function(title,sub,xx,note,left=1L,hi=NULL,nmax=37L)
      add(sec,topic,paste(name,title,sep="    /    "),sub,xx,note,left,nmax,hi)
    part <- function(title,cols,heads,note,x=a) {
      cols <- c("id",cols)
      heads <- c("Selection",heads)
      v <- select_table(x,cols,heads)
      v <- v[,vapply(v,function(h)any(!is.na(h) & h!="-"),TRUE),drop=FALSE]
      if(ncol(v)>1) u(title,paste0(s,"    /    Means with Monte Carlo SE in parentheses    /    200 replicates"),
         v,note,hi=v$Selection %in% c("suni_uni.min","suni_uni.1se"))
    }
    part("Prediction and estimation",pred,pred_h,
         "RPE uses the population distribution. Test RPE uses held-out rows. Size excludes the intercept. Green rows identify the univariate-guide SUNI reference.")
    part("Signal recovery",acc,acc_h,
         "Correct, omitted and reversed are counts on the active set. Exact is the signed-support recovery rate. Sign agreement includes nulls.")
    part("CV and penalty selection",sel,sel_h,
         "First and last refer to the largest and smallest path penalties. Fractions equal one when compatible. CV n excludes missing scores.")
    if(nrow(t)) u("Sign-penalty categories",
       "Rows give fractions of selections across replicates. The first four categories partition the full sample.",
       raw_table(t,words("id compatible zero interior saturated zero_given_conflict mean_frac mean_n_twist tau_zero_col tau_inf_col zeta_first zeta_last"),
       words("Selection Compatible Zero Interior Saturated Z|conflict Fraction Twists Tau-0 Tau-Inf First Last")),
       "Zero and saturated exclude sign-compatible cases. Tau-0 and Tau-Inf use actual penalty values. Twists include disagreements with fallback signs.")
    if(i==3 || (i==4 && startsWith(s,"A_"))) {
      f <- a[grepl(":",id)]
      part("Supplied directions",words("viol ok_true bad_follow bad_true bad_omitted nopr_true fp_pr fp_follow"),
           words("Violations Good-ok Bad-follow Bad-ok Bad-drop No-prior-ok Labeled-FP Follow-FP"),
           "Violations count only supplied signs. Good-ok and bad-ok count true signs among correctly and incorrectly labeled signals. Follow-FP counts labeled nulls following the label.",f)
    }
    if(i==3) u("Prior labels and outcomes",
       "Mean counts by prior scenario. The first three outcomes after Bad partition the mislabeled active set.",
       raw_table(extra3[setting==s],words("id n_bad bad_true bad_omitted bad_follow n_ok ok_true n_nopr nopr_true n_npr fp_pr fp_follow viol fp"),
       words("Selection Bad Correct Dropped Follow Good Good-ok No-label No-label-ok Null-label Null-FP Null-follow Viol FP")),
       "No-label counts active predictors with no supplied direction. Null-label counts labeled nulls. A missing prior differs from a wrong label.")
    if(i==4 && startsWith(s,"T_")) {
      part("Favored and overlooked predictors",
         words("fp_in_G fp_out_G fav_correct fav_omitted fav_reversed over_correct over_omitted over_reversed"),
         words("FP-in FP-out In-correct In-omit In-rev Out-correct Out-omit Out-rev"),
         "In and out refer to membership in G. Oracle directions use the active signs. Each L1 fit is scored against every G for the same replicate.",
         a[startsWith(id,"r")])
      d <- unique(extra4[setting==s,.(Grow,L,G_signals,G_nulls,Lval,bound)])
      u("Theorem 4 design values","The design expression is s + b + (s - a + a / L^2) log p for a favored signals and b favored nulls.",
        raw_table(d,names(d),words("G Level Signals Nulls L Expression")),
        "The L1 control has no favored set and uses s + s log p. This expression excludes constants and the overall noise and sample-size factors.",2)
      u("Guide calibration","Standardized magnitude ratio inside G versus outside G. Within-group spread is the range divided by the median.",
        raw_table(extra4g[setting==s],words("fit reps L mean_ratio max_abs_ratio_minus_L max_spread_in max_spread_out"),
           words("Fit N Target Mean-ratio Max-error Max-spread-in Max-spread-out")),
        "The G-independent L1 control has no inside group. Its ratio is undefined.")
    }
    pairpage <- function(cols,heads,title) {
      v <- select_table(p,c("id","ref",cols),c("Selection","Reference",heads))
      keep <- rowSums(!is.na(v[,-(1:2),drop=FALSE]))>0
      v <- v[keep,vapply(v,function(h)any(!is.na(h)),TRUE),drop=FALSE]
      if(nrow(v)) u(title,"Paired changes with Monte Carlo SE in parentheses. Each contrast uses the same 200 replicates.",
        v,"Selection minus reference. A negative change benefits errors, omissions, reversals and FP. Positive changes benefit correct signs and exact recovery.",2)
    }
    pairpage(words("rpe rpe_test sse rel_sse support fp"),words("RPE Test-RPE SSE Rel-SSE Size FP"),"Paired errors and size")
    pairpage(words("correct omitted reversed exact_signed conflict_correct"),words("Correct Omitted Reversed Exact Conflict-ok"),"Paired sign recovery")
    if(i%in%3:4) pairpage(words("bad_true bad_follow bad_omitted fp_in_G fp_out_G fav_correct over_correct"),
        words("Bad-ok Bad-follow Bad-drop FP-in FP-out In-ok Out-ok"),"Paired prior outcomes")
  }
}
sec <- "Study 5 / selection rules"
z <- read_study(5,"summary_long")
F <- read_study(5,"sign_fate")
P <- read_study(5,"paired_vs_adalasso_path")
R <- read_study(5,"rashomon_set")
stopifnot(nrow(F)==270, all(F$correct_lost==F$lost_to_zero + F$lost_to_reversal),
          all(F$ada_rev_total==F$rev_to_true+F$rev_to_zero+F$rev_still),
          all(F$new_wrong_total==F$new_reversals+F$new_fp))
for(s in unique(z$setting)) for (g in c("main","long","deep")) {
  subx <- z[setting==s & grid==g & reps>0]
  d <- wide(subx,"method")
  ord <- c("adalasso_uni","uniLasso","uniLasso_loo",as.vector(outer(c("plain_","prior_"),
      words("ada0 uniInf ada05 ada1 cvmin cv1se anch0 anch05 anch1 tau0se tau1 orc_rev orc_tw0 orc_tw orc_W"),paste0)))
  d <- d[order(match(method,ord))]
  stopifnot(nrow(d)==33)
  topic <- paste(short(s),g,sep=" / ")
  sub <- paste0(s,"   /   ",g," grid   /   200 replicates. All prior rows use oracle signal directions.")
  put <- function(title,cols,heads,note,x=d) {
    v <- raw_table(x,c("method",words(cols)),c("Rule",words(heads)))
    add(sec,topic,paste(topic,title,sep="    /    "),sub,v,note,1,37,startsWith(v$Rule,"plain_anch1"))
  }
  put("Performance","rpe rpe_minus_ada0 df correct zero rev fp sign_acc conf_ok",
      "RPE RPE-change Size Correct Omitted Reversed FP Sign-agree Conflict-ok",
      "Mean (Monte Carlo SE). RPE change uses the plain adaptive minimum on this grid. The three separately fitted baselines are held fixed across grids.")
  put("Reversals and false positives","good_tw bad_tw Wsig_true Wsig_zero Wnull_zero W_wrong new_wrong",
      "Good-twist Bad-twist Rev-to-true Rev-to-zero FP-to-zero Still-wrong New-errors",
      "Mean (Monte Carlo SE). W is the set of baseline errors at the variant's own adaptive minimum. A twist disagrees with the sample marginal direction.")
  put("Transitions per replicate","correct_lost lost_to_zero lost_to_reversal correct_gained new_reversals new_fp",
      "Correct-lost Lost-to-zero Lost-to-reverse Correct-gained New-reversals New-FP",
      "Mean (Monte Carlo SE). Losses and gains are counted separately for individual signals within each replicate.")
  put("Selected cells","cvm zeta k a frac tau_zero tau_inf",
      "CV-loss Zeta Zeta-index Tau-index Fraction Tau-0 Tau-Inf",
      "Mean (Monte Carlo SE). Index 1 is the largest zeta or strongest sign penalty. Fraction is the clipped penalty divided by saturation, or 1 when compatible.")
  put("Search boundaries and loss budgets","first last above_half above_one",
      "First-zeta Last-zeta Above-half-SE Above-one-SE",
      "Rates (Monte Carlo SE). The thresholds use the better plain endpoint. Package cv1se uses its own reference. Oracle rules use the simulated truth.")
  f <- F[setting==s & grid==g]
  put("Pooled transitions","ada_rev_total rev_to_true rev_to_zero rev_still ada_fp_total fp_to_zero new_wrong_total new_reversals new_fp correct_lost correct_gained lost_to_zero lost_to_reversal",
      "Rev Fixed Dropped Remain FP FP-drop New New-rev New-FP Lost Gained Lost-zero Lost-rev",
      "Totals over all 200 replicates. Fixed counts a reversal recovered with the true sign. Dropped counts a reversal set to zero. Lost and gained track individual signals.",f)
  q <- wide(P[setting==s & grid==g],c("method","versus"))
  add(sec,topic,paste(topic,"Paired outcomes",sep="    /    "),sub,
      raw_table(q,words("method versus rpe rev bad_tw conf_ok zero fp correct"),words("Rule Reference RPE Reversed Bad-tw Conflict-ok Omitted FP Correct")),
      "Paired difference (Monte Carlo SE). Rule minus reference. The prior comparisons combine guide and selection changes when the reference is plain.",2)
}
R[,setting:=short(setting)]
for(spec in list(
 list("Region size and loss","reps ref_is_ada set_size set_share_grid ref_cvm ref_se se_rpe_units worst_rpe excess_uni",
      "N Ref-ada Cells Share Ref-loss Ref-SE SE-scaled Worst-RPE Inf-excess"),
 list("Recovering reversed signals","reps_ada_rev p_member_fixes_all_rev share_members_fix_all_rev p_member_true_sign max_recovered share_true",
      "N-reversed Any-zero-rev Share-fixed Any-true Max-recovered Share-true"),
 list("Direction changes in the region","share_fewer_rev share_fewer_badtw share_better share_badtw0 min_badtw",
      "Fewer-rev Fewer-bad Better Zero-bad Min-bad"))) {
  add(sec,"Region and endpoints",spec[[1]],
      "The region uses the better plain endpoint plus one SE. The baseline error set is specific to the grid and direction variant.",
      raw_table(R,c("setting","grid","variant",words(spec[[2]])),c("Design","Grid","Direction",words(spec[[3]]))),
      switch(spec[[1]],"Region size and loss"="SE-scaled and Inf-excess are in noise-variance units. Inf-excess compares the two endpoint CV minima. Prior rows are oracle-assisted.",
      "Recovering reversed signals"="Any-zero-rev, Share-fixed and Any-true condition on a reversal at baseline. Fixed includes omission. True counts actual recovery. Max and Share-true use all replicates.",
      "Better means fewer bad twists, no reduction in good twists, and no new errors. Fewer and zero columns average within-region fractions."),3)
}
for (file in c("endpoint_check","grid_end")) {
  m <- read_study(5,file)
  v <- transpose(m[,-1])
  names(v) <- short(m$setting)
  v <- data.frame(Measure=names(m)[-1],v,check.names=FALSE)
  add(sec,"Region and endpoints",if(file=="grid_end")"Path extensions and boundary rates" else "Standalone methods versus path endpoints",
      "Averages over the 200 replicates for each design. Field names match the machine-readable diagnostic files.",v,
      if(file=="grid_end")"End refers to the smallest zeta. Extension means any added zeta below the original minimum. The prior variant uses oracle directions." else
      "Distance is the RMS prediction distance in noise SDs. Oracle values minimize population RPE over the path. Recorded warnings concern the main grid only.")
}
sec <- "Run records and archive checks"
if(!trial) {
  au <- check("summary_audit")
  add(sec,"Summary audit","Recalculation against replicate records",
     "Independent checks of means, Monte Carlo SEs, sample sizes, endpoint values, support and sign identities. Shared references appear in each study.",
     raw_table(au,names(au),words("Study Setting Signals Replicates Fits Metrics Contrasts Paired-metrics Missing-CV Errors")),
     "Each missing pilot score contributes two selection rows, minimum and one-SE. Performance still uses the intercept-only prediction. Study 5 counts the common panel here.",2)
  w <- check("warnings")
  w[,type:=sub(" prior weight.*"," tiny guide weights raised",warning)]
  add(sec,"Numerical warnings","Warnings recorded during the numerical follow-up",
     "Counts are numbers of replicate files with a warning. Multiple warnings can occur within the same replicate.",
     w[,.(Study=study,Setting=setting,Reason=type,Records=n)],
     "The 199-point Model 4 path is reported separately. Original long-grid warnings in Study 5 were suppressed at the time of the run.",3)
}
runs <- rbindlist(overview)
add(sec,"Completion","Replicates and original run times",
    "Counts include the three shared Study 2 references displayed in Study 1. They add no independent replicates.",
    raw_table(runs,words("study setting reps ok task_errors mean_seconds max_seconds min_cv"),
                   words("Study Setting Replicates Complete Errors Mean-sec Max-sec Min-CV-n")),
    "Min-CV-n is the smallest available CV sample size across selections. An intercept-only fallback can lack a CV score. Timing excludes follow-up work.",2)
for (i in 1:5) {
  w <- read_study(i,"failures",TRUE)
  stopifnot(!any(w$type=="error"))
  w[,reason:=fcase(grepl("kept no predictor",message),"Empty pilot",
    grepl("weight.s. smaller",message),"Weight floor",
    grepl("converg",message),"Convergence",
    grepl("intercept",message),"Intercept only",default=substr(message,1,52))]
  if(nrow(w)) add(sec,paste("Study",i,"warnings"),paste("Study",i,"/ recorded warnings"),
      "Repetitions count replicates within each exact warning message. The same fit may contribute to several rows.",
      w[,.(Setting=setting,Part=part,Fit=fit,Warning=reason,N=reps)],
      "Weight floor means a tiny guide magnitude was raised. Empty pilots use a fallback. The original long Rashomon path suppressed warnings.",4)
  if(i==4) next
  r <- read_study(i,"reuse_check")
  r[,setting:=short(setting)]
  v <- select_table(r,words("setting id method reps rpe_test_archived rpe_test_new rpe_archived rpe_new max_abs_diff max_abs_rpe_diff max_abs_sse_diff support_differs fp_differs identical"),
       words("Design Fit Rule N Old-test New-test Old-RPE New-RPE Max-gap Max-RPE Max-SSE Size-diff FP-diff Match"))
  add(sec,paste("Study",i,"archive"),paste("Study",i,"/ comparison with archived runs"),
     "Matched replicate comparisons under the original study-specific agreement checks. Package defaults can differ across runs.",v,
     "Max-gap uses the measures in each study's reuse check. In Study 1 the earlier lasso and elastic-net guides used the previous anchor default.",2)
}
# Historical matched simulations. Ignore repeated copies of the same baseline across sweeps.
sec <- "Historical appendix / 500 replicates"
archive <- "../linear_matched_sensitivity/results/main"
old <- function(f) fread(file.path(archive,paste0(f,".csv")))
arch <- old("matched_summary")
k <- c("id","method","criterion")
stopifnot(uniqueN(arch$id)==240,all(arch[,uniqueN(mean),by=k]$V1==1L))
arch <- unique(arch,by=k)
oa <- wide(arch,c("id","method"),metric="criterion")
pb <- old("paired_summary")
setnames(pb,c("mean_difference","paired_se"),c("mean","se"))
op <- wide(pb,c("id","second"),metric="criterion")
pilot <- wide(old("first_lasso_summary"),"id",metric="diagnostic")
old_sub <- "Historical matched simulations   /   sulnet 0.4.0   /   500 replicates per setting. These values are separate from the current analyses."
for(sc in unique(arch$scenario)) {
  ids <- unique(arch[scenario==sc,id])
  x <- oa[id %in% ids]
  x[,id:=sub(paste0("^",sc,"_"),"",id)]
  y <- op[id %in% ids]
  y[,id:=sub(paste0("^",sc,"_"),"",id)]
  for (spec in list(list("Errors and size","rpe rr cov_error sse rel_sse intercept_sq support seconds",
                 "RPE Raw-risk Cov-error SSE Rel-SSE Int-sq Size Sec"),
       list("Support and direction","tp fp tpr fpr fdp sign active_sign neg conflict_recovery",
                 "TP FP TPR FPR FDP Sign Active-sign Negative Conflict"))) {
    add(sec,sc,paste(short(sc),spec[[1]],sep="    /    "),old_sub,
        raw_table(x,c("id","method",words(spec[[2]])),c("n, p and SNR","Method",words(spec[[3]]))),
        "Mean (Monte Carlo SE). Negative and conflict give recovery fractions for those signals where defined. A repeated sweep baseline is shown once.",2)
  }
  for(spec in list(words("rpe rr sse rel_sse fp"),words("tpr fdp active_sign neg conflict_recovery"))) {
    add(sec,sc,paste(short(sc),"/ paired differences in",if(spec[1]=="rpe")"errors" else "recovery"),old_sub,
       raw_table(y,c("id","second",spec),c("n, p and SNR","Reference",spec)),
       "Historical SUNI minus the indicated reference, paired within replicate. A dash indicates a subgroup with no eligible signals.",2)
  }
  v <- pilot[id %in% ids]
  v[,id:=sub(paste0("^",sc,"_"),"",id)]
  add(sec,sc,paste(short(sc),"/ first-stage lasso"),old_sub,
      raw_table(v,words("id support tp fp tpr fdp neg conflict_selected conflict_sign"),
      words("Setting Size TP FP TPR FDP Negative Conflict-selected Conflict-sign")),
      "Historical lasso pilot, prior to adaptive weighting. All cells are means with Monte Carlo SE where defined.")
  h <- unique(old("tau_summary")[id %in% ids],by="id")
  h[,id:=sub(paste0("^",sc,"_"),"",id)]
  for(spec in list(
    list("Penalties","zeta tau tau_over_zeta log10_tau_over_zeta negative_to_positive_penalty tau_rank tau_strength",
         "Zeta Tau Ratio Log-ratio Penalty-ratio Tau-rank Strength"),
    list("Boundary rates and one-SE choices","tau_at_weakest tau_at_strongest zeta_1se tau_1se tau_1se_over_zeta tau_1se_rank tau_1se_strength",
         "Weakest Strongest Zeta-1SE Tau-1SE Ratio-1SE Rank-1SE Strength-1SE"),
    list("CV diagnostics","cvm cvsd weak_tau_excess strong_tau_excess weak_tau_within_1se strong_tau_within_1se computed_fraction",
         "CV-loss CV-SE Weak-excess Hard-excess Weak-in Hard-in Computed"),
    list("Guide signs","prior_wrong_active prior_wrong_conflict theta_negative_support theta_negative_active theta_negative_conflict",
         "Wrong-active Wrong-conflict Twist-all Twist-active Twist-conflict"))) {
    vals <- words(spec[[2]])
    w <- as.data.frame(lapply(vals,function(nm)ms(h[[paste0(nm,"_mean")]],h[[paste0(nm,"_se")]])))
    names(w) <- words(spec[[3]])
    add(sec,sc,paste(short(sc),"/",spec[[1]]),old_sub,data.frame(Setting=h$id,w,check.names=FALSE),
        "Values use the historical penalty grid and finite-value denominators. See tau_summary.csv for metric-specific counts. Ratio denotes tau / zeta.")
  }
}
# Index and outline
secs <- vapply(pages,function(p)p$sec,"")
topics <- vapply(pages,function(p)p$topic,"")
topics[2] <- "Contents"
titles <- vapply(pages,function(p)p$title,"")
idx <- data.table(page=seq_along(secs),section=secs,topic=topics,title=titles)
nav <- idx[,.(Start=min(page),End=max(page),Pages=.N,Topics=uniqueN(topic)),by=section]
setnames(nav,"section","Section")
pages[[2]] <- list(sec=guide,topic="Contents",title="Contents",part="",sub="Use the PDF bookmarks to jump directly to a study, data setting or numerical check.",
   x=as.data.frame(lapply(nav,fmt)),left=1L,note="The detailed tables repeat the relevant controls within each design. The last appendix is historical and is excluded from the overview.")
idx$title[2] <- "Contents"
wd <- tempfile("suni-tables-")
dir.create(wd)
message("Building ",length(pages)," pages in ",wd)
input <- file.path(wd,"tables.pdf")
pdf(input,width=16,height=12,paper="special",family="Helvetica",useDingbats=FALSE,pointsize=10)
sizes <- vapply(seq_along(pages),function(i) draw_page(pages[[i]],i,length(pages)),0)
invisible(dev.off())
message("Minimum text size ",round(min(sizes),2)," pt")
dest <- if(trial) file.path(Sys.getenv("AUDITDIR"),"trial.pdf") else file.path(pdf_dir,"SUNI_tables.pdf")
outline_pdf(input,dest,secs,topics)
if(!trial) fwrite(idx,"output/table_index.csv")
message(dest)
