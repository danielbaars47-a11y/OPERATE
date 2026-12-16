# OPERATE SEH.S2 | 2026-12-16 | Step 2 planning only
# Rscript --vanilla analysis/SEH_560_beoordeeld_20261215/panels.R
# Rscript --vanilla panels.R --aggregate in a copy with s2_counts.csv
# No fitting, significance testing, selection by performance, imputation or exclusion.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
agg="--aggregate"%in%commandArgs(TRUE)
if(dir.exists("tmp/riley_20261216/library")) .libPaths(c("tmp/riley_20261216/library",.libPaths()))
library(pmsampsize)
stopifnot(as.character(packageVersion("pmsampsize"))=="1.1.3")
base="outputs/SEH_560_beoordeeld_20261215/"
out=if(agg)"./" else paste0(base,"sample_size/")
save2=function(x,name)write.csv(x,paste0(out,"s2_",name,".csv"),row.names=FALSE,na="")
bind=function(x)do.call(rbind,unname(x))
# U1 marker numbers. Each fixed panel costs one slope per term. No post hoc search.
P=list("4A"=c(6,1,2,4),"4B"=c(6,1,2,3),"4C"=c(1,2,3,4),"4D"=c(6,1,3,15),
 "4E"=c(6,1,2,9),"4F"=c(6,21,2,4),"5A"=c(6,1,2,4,3),"5B"=c(6,1,3,15,7),
 "5C"=c(6,1,2,4,8),"5D"=c(6,1,2,9,3),"7A"=c(6,1,2,4,3,8,5),
 "7B"=c(6,1,2,4,3,7,10),"7C"=c(6,1,3,15,7,16,17))
stopifnot(all(lengths(P)==as.integer(substr(names(P),1,1))),!any(sapply(P,anyDuplicated)>0))
if(!agg){
 src=paste0(base,c("prive/SEH_560_beoordeeld.rds","univariable/associations.csv","Top20_SEH_invoer.csv"))
 stopifnot(unname(tools::md5sum(src[1]))=="6447dad6a9249695d9ddd6a19aaba792")
 obj=readRDS(src[1]); d=obj$indexoverzicht; y=d$gallstone_related_disease
 stopifnot(identical(d$participant_id,obj$cohort$participant_id),identical(d$participant_id,obj$lab_status$id),
 !anyNA(d$participant_id),!anyDuplicated(d$participant_id),identical(y,obj$cohort$gallstone_related_disease),
 nrow(d)==560,sum(y==1)==81,sum(y==0)==479)
 u=read.csv(src[2]); u=u[!duplicated(u$id),]
 fields=c(unique(read.csv(src[3])$veld),"murphy")
 idx=sort(unique(unlist(P))); labs=c(2,4,5,8,9,10)
 stopifnot(identical(u$id,1:21),identical(fields,u$field),all(fields%in%names(d)),
 identical(u$marker[idx],c("RUQ tenderness","Total bilirubin","RUQ pain","ALT","GGT","Age","Epigastric pain","ALP",
 "AST","CRP","Pain duration","Years since surgery","Vomiting","Clinical Murphy sign")))
 X=lapply(seq_along(fields),function(i){
  if(!(i%in%idx))return(NULL)
  a=d[[fields[i]]]; v=as.numeric(a)
  stopifnot(identical(is.na(a),is.na(v)),all(is.finite(na.omit(v))),sum(!is.na(v))==u$n[i],
    sum(y[!is.na(v)])==u$events[i],startsWith(fields[i],"index_lab_")== (i%in%labs))
  if(i%in%labs)stopifnot(all(na.omit(v)>0),all(obj$lab_status$klasse[!is.na(v)]=="Eén datumkoppeling, tijd onzeker"))
  if(!i%in%c(6,16,labs))stopifnot(setequal(na.omit(v),0:1))
  v
 })
 has=function(ix)Reduce("&",lapply(X[ix],function(x)!is.na(x)),init=rep(TRUE,560))
 counts=bind(lapply(names(P),function(id){
   a=P[[id]]; cl=has(setdiff(a,labs)); lb=has(intersect(a,labs)); ok=cl&lb
   stopifnot(identical(ok,has(a)))
   data.frame(id,k=length(a),terms=paste(u$marker[a],collapse=" + "),n=sum(ok),events=sum(y[ok]),controls=sum(1-y[ok]),
   clinical_gap_only=sum(!cl&lb),lab_gap_only=sum(cl&!lb),both_gaps=sum(!cl&!lb),
   clinical_complete=sum(cl),lab_complete_if_required=if(any(a%in%labs))sum(lb) else NA_integer_)
 }))
 save2(counts,"counts")
 save2(u[idx,c("id","marker","contrast","field","n","events","controls")],"terms")
 pairs=bind(lapply(combn(idx,2,simplify=FALSE),function(a){
   ok=has(a); x=X[[a[1]]][ok]; z=X[[a[2]]][ok]
   stopifnot(sd(x)>0,sd(z)>0,length(x)==length(z))
   data.frame(first=u$marker[a[1]],second=u$marker[a[2]],n=sum(ok),rho=cor(x,z,method="spearman"))
 }))
 stopifnot(nrow(pairs)==choose(length(idx),2),all(is.finite(pairs$rho)))
 save2(pairs,"pairs")
 save2(data.frame(file=basename(src),md5=unname(tools::md5sum(src))),"sources")
}else counts=read.csv("s2_counts.csv")
stopifnot(identical(counts$id,names(P)),all(counts$k==lengths(P)),with(counts,all(
 n==events+controls & events>0 & events<=81 & controls>0 & controls<=479 &
 n+clinical_gap_only+lab_gap_only+both_gaps==560 & clinical_complete==n+lab_gap_only &
 (is.na(lab_complete_if_required)|lab_complete_if_required==n+clinical_gap_only))),
 identical(counts$n[match(c("5A","7A"),counts$id)],c(432L,431L)),
 identical(counts$events[match(c("5A","7A"),counts$id)],c(67L,66L)))
# Riley Stat Med 2019. Explicit full precision, cross-check all three package criteria.
p0=81/560
mx=function(p)-expm1(2*(p*log(p)+(1-p)*log1p(-p)))
rates=function(p,r){s=c(.9,r/(r+.05));(s-1)*log1p(-r*mx(p)/s)}
prec=function(p)ceiling((1.96/.05)^2*p*(1-p))
need=function(p,k,r){
 a=c(ceiling(k/rates(p,r)),prec(p))
 m=pmsampsize(type="b",parameters=k,prevalence=p,csrsquared=r*mx(p),shrinkage=.9)
 stopifnot(all(m$results_table[1:3,1]==a),max(a)==m$sample_size)
 c(a,max(a))
}
one=function(i,fixed){
 g=counts[i,]; p=if(fixed)p0 else g$events/g$n; k=g$k
 minr=NA_real_
 if(g$n>=prec(p)){
  minr=uniroot(function(r)min(rates(p,r))*g$n-k,c(.000001,.9),tol=1e-12)$root
  stopifnot(need(p,k,minr+1e-7)[4]<=g$n,need(p,k,minr-1e-7)[4]>g$n)
 }
 bind(lapply(c(.10,.15,.20,.25),function(r){
   a=need(p,k,r)
   stopifnot((a[4]<=g$n)==(!is.na(minr)&&minr<=r))
   data.frame(id=g$id,k,n=g$n,events=g$events,prevalence_basis=if(fixed)"target" else "observed",p,
    Nagelkerke_R2=r,CS_R2=r*mx(p),shrink=a[1],optimism=a[2],precision=a[3],required_n=a[4],
    balance=g$n-a[4],feasible=g$n>=a[4],min_R2=minr)
 }))
}
s=bind(lapply(c(FALSE,TRUE),function(f)bind(lapply(seq_len(nrow(counts)),one,fixed=f))))
stopifnot(nrow(s)==8*nrow(counts),!anyDuplicated(s[c("id","prevalence_basis","Nagelkerke_R2")]))
save2(s,"scenarios")
# Equal-variance binormal sensitivity, deterministic integration over score distributions.
# X|Y=0 ~ N(0,1), X|Y=1 ~ N(delta,1). True logit = logit(p)+delta X - delta^2/2.
# Riley et al. 2021 doi 10.1002/sim.8806. No transfer or correction of external AUCs asserted.
map=function(auc,p){
 delta=sqrt(2)*qnorm(auc)
 ell=function(b)integrate(function(z)dnorm(z)*plogis(b+delta*z,log.p=TRUE),-Inf,Inf,rel.tol=1e-10)$value
 l1=p*ell(qlogis(p)+delta^2/2)+(1-p)*ell(-qlogis(p)+delta^2/2)
 l0=p*log(p)+(1-p)*log1p(-p)
 cs=-expm1(2*(l0-l1))
 data.frame(AUC=auc,p,CS_R2=cs,Nagelkerke_R2=cs/mx(p))
}
grid=bind(lapply(c(.65,.68,.70,.72,.73,.74,.75,.80),map,p=p0))
stopifnot(all(diff(grid$Nagelkerke_R2)>0),abs(map(.50,p0)$CS_R2)<1e-9)
save2(grid,"auc_sensitivity")
print(counts[, -3],row.names=FALSE)
print(subset(s,Nagelkerke_R2==.15,select=c(id,n,events,prevalence_basis,required_n,balance,min_R2)),digits=5,row.names=FALSE)
print(grid,digits=5,row.names=FALSE)
cat("SEH.S2 checks passed. No models fitted.\n")
capture.output(sessionInfo(),file=paste0(out,"s2_session.txt"))
