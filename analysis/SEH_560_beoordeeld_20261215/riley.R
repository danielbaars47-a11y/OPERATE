# OPERATE SEH.S1 | 2026-12-16 | development sample size only, no fitting
# From OPERATE: Rscript --vanilla analysis/SEH_560_beoordeeld_20261215/riley.R
# Alternative: Rscript --vanilla riley.R --aggregate in a copy of the results folder.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
agg="--aggregate"%in%commandArgs(TRUE)
if(dir.exists("tmp/riley_20261216/library")) .libPaths(c("tmp/riley_20261216/library",.libPaths()))
library(pmsampsize)
stopifnot(as.character(packageVersion("pmsampsize"))=="1.1.3")
base="outputs/SEH_560_beoordeeld_20261215/"
out=if(agg)"./" else paste0(base,"sample_size/")
dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700")
savecsv=function(x,name)write.csv(x,paste0(out,name,".csv"),row.names=FALSE,na="")
sizes=c(5,7,9,11,13)
strength=c(.10,.15,.20,.25,.30,.40)
# Previously proposed ordering. Availability stress test only, each term costs one slope.
names_in_order=c("RUQ tenderness","Total bilirubin","RUQ pain","ALT","Age","ALP","GGT",
 "Epigastric pain","AST","CRP","Glucose","LUQ tenderness","Years since surgery")
if(!agg){
 src=c(paste0(base,"prive/SEH_560_beoordeeld.rds"),paste0(base,"univariable/associations.csv"))
 hash=unname(tools::md5sum(src))
 stopifnot(hash[1]=="6447dad6a9249695d9ddd6a19aaba792")
 d=readRDS(src[1])$indexoverzicht
 u=read.csv(src[2])
 var=u$field[match(names_in_order,u$marker)]
 stopifnot(identical(var,c("seh_lo_drukpijn_ja_rechter_bovenbuik_analysis","index_lab_bilirubin_total_analysis",
 "pijn_rechtsboven","index_lab_alat_analysis","age_years_at_index","index_lab_af_analysis","index_lab_ggt_analysis",
 "pijn_epigastrisch","index_lab_asat_analysis","index_lab_crp_analysis","index_lab_glucose_analysis",
 "seh_lo_drukpijn_ja_linker_bovenbuik_analysis","years_since_bariatric_surgery")))
 y=d$gallstone_related_disease
 stopifnot(!anyDuplicated(d$participant_id),!anyNA(d$participant_id),all(y%in%0:1),length(y)==560,sum(y)==81)
 count=function(label,ix,p=NA_real_)data.frame(group=label,n=sum(ix),events=sum(y[ix]),panel_p=p)
 groups=rbind(count("Full cohort",rep(TRUE,560)),count("Bilirubin observed",!is.na(d[[var[2]]])),
 count("Three common markers",complete.cases(d[var[1:3]])),
 count("Murphy and tenderness",complete.cases(d[c("murphy",var[1])])),
 do.call(rbind,lapply(sizes,function(k)count(paste0("Complete ",k),complete.cases(d[var[seq_len(k)]]),k))))
 savecsv(data.frame(priority=seq_along(var),predictor=names_in_order,field=var),"panel_order")
 savecsv(data.frame(file=src,md5=hash),"sources")
}else groups=read.csv("cohorts.csv")
stopifnot(all(groups$n[1:4]==c(560,476,434,196)),all(groups$events[1:4]==c(81,75,68,49)),
 nrow(groups)==9,identical(as.integer(groups$panel_p[-(1:4)]),as.integer(sizes)),
 all(diff(groups$n[5:9])<=0),all(diff(groups$events[5:9])<=0),all(groups$n[5:9]<=434),
 all(groups$n>groups$events),all(groups$events>0))
if(!agg)savecsv(groups,"cohorts")
# Riley et al. Stat Med 2019, doi 10.1002/sim.7992, BMJ 2020, doi 10.1136/bmj.m441.
# Use unrounded Cox-Snell R2 rather than the rounding on the nagrsquared input route.
max_cs=function(p) -expm1(2*(p*log(p)+(1-p)*log1p(-p)))
rates=function(p,r){
 cs=r*max_cs(p)
 s=c(.90,r/(r+.05))
 (s-1)*log1p(-cs/s)
}
precision=function(p)ceiling((1.96/.05)^2*p*(1-p))
required=function(p,k,r){
 cs=r*max_cs(p)
 pm=pmsampsize::pmsampsize(type="b",parameters=k,prevalence=p,csrsquared=cs,shrinkage=.90)
 a=c(ceiling(k/rates(p,r)),precision(p))
 stopifnot(all(pm$results_table[1:3,1]==a),pm$sample_size==max(a),abs(pm$nag_r2-r)<1e-10)
 c(a,pm$sample_size)
}
# Invert both complexity criteria. Prevalence precision is independent of R2.
# Search through 0.90. No threshold exists if criterion 3 already fails.
threshold=function(n,p,k){
 if(n<precision(p))return(NA_real_)
 ok=function(r) n*min(rates(p,r))-k
 if(ok(.90)<0)return(NA_real_)
 root=uniroot(ok,interval=c(.000001,.90),tol=1e-12)$root
 stopifnot(required(p,k,root+1e-7)[4]<=n,required(p,k,root-1e-7)[4]>n)
 root
}
one=function(i,k){
 g=groups[i,]; n=g$n; p=g$events/n
 needed=threshold(n,p,k)
 do.call(rbind,lapply(strength,function(r){
  a=required(p,k,r)
  maxp=if(n<a[3])0L else floor(n*min(rates(p,r)))
  stopifnot((k<=maxp)==(a[4]<=n))
  if(maxp>0)stopifnot(required(p,maxp,r)[4]<=n)
  stopifnot(required(p,maxp+1,r)[4]>n)
  data.frame(group=g$group,n,events=g$events,prevalence=p,parameters=k,Nagelkerke_R2=r,
    Cox_Snell_R2=r*max_cs(p),n_shrink=a[1],n_optimism=a[2],n_precision=a[3],required_n=a[4],
    expected_events=a[4]*p,extra_eligible=max(0,a[4]-n),meets_all=a[4]<=n,
    max_parameters=if(n<a[3])NA_integer_ else maxp,minimum_Nagelkerke_R2=needed)
 }))
}
ans=do.call(rbind,lapply(seq_len(nrow(groups)),function(i){
 ks=if(i<=4)sizes else groups$panel_p[i]
 do.call(rbind,lapply(ks,function(k)one(i,k)))
}))
rownames(ans)=NULL
stopifnot(nrow(ans)==150,!anyDuplicated(ans[c("group","parameters","Nagelkerke_R2")]))
savecsv(ans,"riley_all")
savecsv(subset(ans,Nagelkerke_R2==.15),"riley_primary")
print(subset(ans,Nagelkerke_R2==.15,select=c(group,n,events,parameters,n_shrink,n_optimism,n_precision,required_n,max_parameters,minimum_Nagelkerke_R2)),digits=4,row.names=FALSE)
print(xtabs(required_n~parameters+Nagelkerke_R2,data=subset(ans,group=="Full cohort")))
print(xtabs(max_parameters~group+Nagelkerke_R2,data=subset(ans,grepl("Complete",group))))
cat("150 scenarios verified. No outcome model fitted.\n")
capture.output(sessionInfo(),file=paste0(out,"session.txt"))
