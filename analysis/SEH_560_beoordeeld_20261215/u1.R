# OPERATE SEH.U1 | from OPERATE: Rscript --vanilla analysis/SEH_560_beoordeeld_20261215/u1.R
# Exploratory fixed, one-variable prediction only. No selection, imputation or imaging.
# Association tests and apparent intervals conditional on the observed shortlist.
options(stringsAsFactors=FALSE,warn=1)
Sys.umask("0077")
base="outputs/SEH_560_beoordeeld_20261215/"
out=paste0(base,"univariable/")
src=paste0(base,"prive/SEH_560_beoordeeld.rds")
previous=paste0(base,"Top20_SEH_invoer.csv")
stopifnot(unname(tools::md5sum(src))=="6447dad6a9249695d9ddd6a19aaba792")
obj=readRDS(src);d=obj$indexoverzicht;y=d$gallstone_related_disease
stopifnot(nrow(d)==560,!anyDuplicated(d$participant_id),identical(d$participant_id,obj$celstatus$id),
 identical(d$participant_id,obj$lab_status$id),identical(y,obj$cohort$gallstone_related_disease),
 sum(y==1)==81,sum(y==0)==479,identical(d$participant_id,obj$cohort$participant_id))
prior=read.csv(previous); fields=c(unique(prior$veld),"murphy")
stopifnot(length(fields)==21,all(fields%in%names(d)),identical(prior$rang,c(1:12,12:20)))
marker=c("RUQ tenderness","Total bilirubin","RUQ pain","ALT","GGT","Age","Epigastric pain","ALP","AST","CRP","Leukocytes","Pain course","LUQ tenderness","Lipase","Pain duration","Years since surgery","Vomiting","Glucose","Lipid-lowering medication","Abnormal urination","Clinical Murphy sign")
unit=c("","µmol/L","","U/L","U/L","years","","U/L","U/L","mg/L","10^9/L","","","U/L","","years","","mmol/L","","","")
continuous=which(nzchar(unit)); logs=c(2,4,5,8,9,10,14); binary=setdiff(1:21,c(continuous,12))
scale=rep("Yes vs no",21);scale[logs]="Per doubling"
scale[c(6,11,15,16,18,21)]=c("Per 10 years","Per 1 × 10^9/L","≤24 vs >24 h","Per year","Per mmol/L","Positive vs negative")
X=lapply(1:21,function(i){
 z=d[[fields[i]]]
 if(i==12){
  f=factor(z,levels=c("Continu","Aanvalsgewijs","Continue pijn met aanvalsgewijze verergering"))
  stopifnot(identical(is.na(z),is.na(f)));return(f)
 }
 v=as.numeric(z);stopifnot(identical(is.na(z),is.na(v)),all(is.finite(na.omit(v))))
 if(i%in%binary)stopifnot(setequal(na.omit(v),0:1))
 if(i%in%logs)stopifnot(all(na.omit(v)>0))
 v
})
transform1=function(z,i)if(i%in%logs)log2(z) else if(i==6)z/10 else z
B=1000L;seed=20261215L
# Fixed thresholds for hypothetical prioritisation of biliary investigation.
cutoffs=c(.05,.10,.15,.20,.25,.30)
core=which(complete.cases(d[fields[1:3]])); mur=which(complete.cases(d[fields[c(1,21)]]))
stopifnot(length(core)==434,sum(y[core])==68,length(mur)==196,sum(y[mur])==49)
available=lapply(X,function(x)which(!is.na(x)))
stopifnot(all(lengths(available)==c(prior$N[!duplicated(prior$rang)],199)),all(sapply(available,function(k)sum(y[k]))==c(prior$cases[!duplicated(prior$rang)],50)))
dir.create(out,showWarnings=FALSE,recursive=TRUE,mode="0700")
saveTab=function(t,name)write.csv(t,paste0(out,name,".csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
rows=function(x)do.call(rbind,x)
# Clinical data completeness plus mutually exclusive missing reasons, no identifiers.
missing=rows(lapply(1:21,function(i){
 bad=is.na(X[[i]]);reason=obj$celstatus[[fields[i]]]
 if(startsWith(fields[i],"index_lab_")){
  k=obj$lab_status$klasse
  reason[k!="Eén datumkoppeling, tijd onzeker"]=k[k!="Eén datumkoppeling, tijd onzeker"]
 }
 reason[!bad]="Observed"
 stopifnot(!anyNA(reason),!any(reason[bad]=="geldig"))
 t=as.data.frame(table(reason,outcome=y))
 data.frame(id=i,marker=marker[i],t)
}))
# Independent single-predictor ML associations. Age in decades, labs log2 as specified.
assocs=curves=checks=effects=list()
dist=function(z){
 k=quantile(z,c(.5,.25,.75));sprintf("%.2f [%.2f, %.2f]",k[1],k[2],k[3])
}
freq=function(z) sprintf("%d/%d (%.1f%%)",sum(z),length(z),100*mean(z))
for(i in 1:21){
 a=available[[i]];u=y[a];z=X[[i]][a];f=transform1(z,i)
 m=glm(u~f,family=binomial())
 stopifnot(m$converged,!m$boundary,m$rank==if(i==12)3 else 2,all(is.finite(coef(m))))
 b=unname(coef(m)[-1]);V=vcov(m)[-1,-1,drop=FALSE];se=sqrt(diag(V))
 p=pchisq(drop(crossprod(b,solve(V,b))),length(b),lower.tail=FALSE)
 contrast=if(i==12)c("Attacks vs continuous","Flares vs continuous") else scale[i]
 descr=function(val){
  q=z[u==val]
  if(i==12)return(sapply(levels(z)[-1],function(j)freq(q==j)))
  if(i%in%binary)freq(q) else dist(q)
 }
 assocs[[i]]=data.frame(id=i,marker=marker[i],contrast,n=length(u),events=sum(u),controls=sum(1-u),
 missing=560-length(u),missing_cases=81-sum(u),missing_controls=479-sum(1-u),
 cases_distribution=descr(1),controls_distribution=descr(0),OR=exp(b),lower=exp(b-qnorm(.975)*se),upper=exp(b+qnorm(.975)*se),p,df=length(b),
 intercept=unname(coef(m)[1]),coefficient=b,unit=unit[i],field=fields[i])
 if(i%in%binary||i==12){
  effects[[i]]=rows(lapply(sort(unique(as.character(z))),function(lev){
   j=as.character(z)==lev; k=sum(u[j]);n=sum(j);ci=binom.test(k,n)$conf.int
   data.frame(id=i,marker=marker[i],level=lev,n,events=k,risk=k/n,lower=ci[1],upper=ci[2])
  }))
 }
 # Exploratory restricted cubic spline (3 knots, 2 df) on model scale, raw linear alternative.
 if(i%in%continuous){
  knots=quantile(f,c(.1,.5,.9),names=FALSE)
  stopifnot(all(diff(knots)>0))
  spl=glm(u~splines::ns(f,knots=knots[2],Boundary.knots=knots[c(1,3)]),family=binomial())
  raw=glm(u~z,family=binomial());stopifnot(spl$converged,spl$rank==3,raw$converged)
  checks[[i]]=data.frame(id=i,marker=marker[i],k1=knots[1],k2=knots[2],k3=knots[3],
    p_nonlin=pchisq(max(0,m$deviance-spl$deviance),1,lower.tail=FALSE),aic_main=AIC(m),aic_spline=AIC(spl),
    aic_raw=AIC(raw),maxcook_main=max(cooks.distance(m)),maxcook_raw=max(cooks.distance(raw)),raw_OR_per_one=exp(unname(coef(raw)[2])))
  gx=seq(quantile(z,.025),quantile(z,.975),length.out=121);nd=data.frame(f=transform1(gx,i))
  pr=predict(m,nd,se.fit=TRUE)
  curves[[i]]=data.frame(id=i,marker=marker[i],unit=unit[i],x=gx,fit=plogis(pr$fit),
   lower=plogis(pr$fit-1.96*pr$se.fit),upper=plogis(pr$fit+1.96*pr$se.fit),
   spline=predict(spl,nd,type="response"),n=length(u),events=sum(u))
 }
}
assocs=rows(assocs)
assocs$q=p.adjust(assocs$p[!duplicated(assocs$id)],"BH")[assocs$id]
checks=rows(checks); checks$q_nonlin=p.adjust(checks$p_nonlin,"BH")
stopifnot(nrow(assocs)==22,nrow(checks)==11)
orig=which(!prior$rang%in%logs)
stopifnot(max(abs(log(assocs$OR[orig]/prior$OR[orig])))<1e-4)
# Score assessment. AUC uses midranks. OOB calibration weights sum to one per person.
auc=function(y,s){
 m=sum(y);n=length(y)-m
 (sum(rank(s)[y==1])-m*(m+1)/2)/(n*m)
}
metric=function(u,lp) c(auc=auc(u,lp),brier=mean((u-plogis(lp))^2))
div=function(a,b)if(b==0) NA_real_ else a/b
# Refit by ML, exact within-level MLE for categorical data. Record separation.
refit=function(mat,u,j,binary_model){
 if(ncol(mat)==3L){
  level=1+mat[j,2]+2*mat[j,3]
  if(any(table(factor(level,levels=1:3),factor(u[j],levels=0:1))==0))return(NULL)
 }
 if(binary_model){
  a=mat[j,2]==1
  prob=c(mean(u[j][!a]),mean(u[j][a]))
  if(any(!is.finite(prob)|prob<=0|prob>=1))return(NULL)
  return(qlogis(prob[1+mat[,2]]))
 }
 fit=tryCatch(withCallingHandlers(glm.fit(mat[j,,drop=FALSE],u[j],family=binomial()),
      warning=function(w)stop(conditionMessage(w))),error=function(e)NULL)
 if(is.null(fit)||!fit$converged||fit$boundary||fit$rank<ncol(mat))return(NULL)
 drop(mat%*%fit$coefficients)
}
ci=function(x)unname(quantile(x,c(.025,.975),na.rm=TRUE))
audit=new.env(parent=emptyenv())
run=function(i,a,group,draws){
 u=y[a];n=length(a);z=X[[i]][a];f=transform1(z,i)
 mat=model.matrix(~f);lp=refit(mat,u,seq_len(n),i%in%binary)
 main=glm(u~f,family=binomial())
 stopifnot(!is.null(lp),main$converged,!main$boundary,main$rank==ncol(mat),max(abs(lp-main$linear.predictors))<1e-4)
 audit[[paste(group,i)]]=list(coef=coef(main),vcov=vcov(main),rank=main$rank,converged=main$converged,n=n,events=sum(u),iterations=main$iter,cook=max(cooks.distance(main)),leverage=max(hatvalues(main)),dev=summary(residuals(main)),deviance=main$deviance,df_residual=main$df.residual,delta=max(abs(dfbetas(main))))
 orig=metric(u,lp); base=mean(u)*(1-mean(u))
 R=matrix(NA_real_,B,7,dimnames=list(NULL,c("auc_train","brier_train","auc_test","brier_test","reverse","baseline_train","baseline_test")))
 pred=matrix(NA_real_,n,B);before=pred
 for(b in seq_len(B)){
  j=draws[,b];lpb=refit(mat,u,j,i%in%binary)
  if(is.null(lpb))next
  k=tabulate(j,nbins=n)==0
  pp=mean(u[j])
  R[b,]=c(metric(u[j],lpb[j]),metric(u,lpb),if(i==12)NA_real_ else as.numeric(cov(lpb,lp)<0),pp*(1-pp),mean((u-pp)^2))
  pred[k,b]=lpb[k]; before[k,b]=pp
 }
 ok=is.finite(R[,1]); stopifnot(sum(ok)>=900)
 corr=orig-colMeans(R[ok,1:2,drop=FALSE]-R[ok,3:4,drop=FALSE])
 basecorr=base-mean(R[ok,6]-R[ok,7])
 # Stack held-out predictions for calibration and decision summaries only. No naive SE.
 take=which(is.finite(pred),arr.ind=TRUE); m=tabulate(take[,1],nbins=n);stopifnot(min(m)>0)
 s=pred[take];v=u[take[,1]];w=1/m[take[,1]];p=plogis(s)
 stopifnot(abs(sum(w)-n)<1e-6,abs(sum(w*v)-sum(u))<1e-6)
 cal0=glm(v~1+offset(s),weights=w,family=quasibinomial());cal=glm(v~s,weights=w,family=quasibinomial())
 stopifnot(cal0$converged,cal$converged,cal$rank==2)
 key=data.frame(group,id=i,marker=marker[i],n,events=sum(u))
 ai=ci(R[,1]);bi=ci(R[,2])
 summary=data.frame(key,auc_app=orig[1],auc_low=ai[1],auc_high=ai[2],auc_corrected=corr[1],
   brier_app=orig[2],brier_low=bi[1],brier_high=bi[2],brier_corrected=corr[2],brier_null_corrected=basecorr,
   brier_oob=weighted.mean((v-p)^2,w),null_oob=weighted.mean((v-before[take])^2,w),
   citl_oob=coef(cal0)[1],slope_oob=coef(cal)[2],valid=sum(ok),failed=B-sum(ok),min_oob=min(m),
   reversals=if(i==12)NA else sum(R[ok,5]),row.names=NULL)
 # Counts are apparent integers. OOB rates average across held-out predictions per patient.
 operating=function(v,p,w,c,method){
  high=p>=c
  tp=sum(w*v*high);fp=sum(w*(1-v)*high);tn=sum(w*(1-v)*(!high));fn=sum(w*v*(!high))
  stopifnot(abs(tp+fn-sum(u))<1e-5,abs(fp+tn-sum(1-u))<1e-5)
  data.frame(key,method,threshold=c,tp,fp,tn,fn,sensitivity=div(tp,tp+fn),specificity=div(tn,tn+fp),
    ppv=div(tp,tp+fp),npv=div(tn,tn+fn),net_benefit=(tp-fp*c/(1-c))/n,all=mean(u)-(1-mean(u))*c/(1-c),none=0)
 }
 op=rows(lapply(cutoffs,function(c)rbind(operating(u,plogis(lp),rep(1,n),c,"Apparent"),
   operating(v,p,w,c,"OOB weighted"))))
 # Ties enter the curve together.
 o=order(lp,decreasing=TRUE);last=!duplicated(lp[o],fromLast=TRUE)
 roc=data.frame(key,fpr=c(0,cumsum(1-u[o])[last]/sum(1-u)),tpr=c(0,cumsum(u[o])[last]/sum(u)),auc=unname(orig[1]))
 stopifnot(abs(sum(diff(roc$fpr)*(head(roc$tpr,-1)+tail(roc$tpr,-1))/2)-orig[1])<1e-8)
 list(summary=summary,op=op,roc=roc,boot=R)
}
# Pairwise CIs for apparent refits; corrected differences use common valid draws.
diffs=function(A,B1){
 a=A$summary;b=B1$summary
 stopifnot(a$n==b$n,a$group==b$group)
 D=A$boot-B1$boot;ok=is.finite(D[,1])
 rows(lapply(1:2,function(j){
  m=c("auc_app","brier_app")[j];dd=a[[m]]-b[[m]]
  interval=ci(D[,j])
  data.frame(group=a$group,n=a$n,events=a$events,first=a$marker,second=b$marker,
    metric=c("AUC","Brier")[j],valid=sum(ok),difference=dd,lower=interval[1],upper=interval[2],
    corrected=dd-mean(D[ok,j]-D[ok,j+2]))
 }))
}
set.seed(seed)
results=list();paired=list()
for(g in c("Primary","Murphy subset","Available")){
 ids=switch(g,Primary=c(1,2,3),"Murphy subset"=c(1,21),Available=1:21)
 if(g!="Available"){
  a=if(g=="Primary")core else mur
  draws=matrix(sample.int(length(a),B*length(a),replace=TRUE),ncol=B)
 }
 rr=list()
 for(i in ids){
  if(g=="Available"){
   a=available[[i]];draws=matrix(sample.int(length(a),B*length(a),replace=TRUE),ncol=B)
  }
  cat(g,marker[i],length(a),"\n");flush.console()
  rr[[length(rr)+1]]=run(i,a,g,draws)
 }
 if(g!="Available")paired[[g]]=rows(combn(seq_along(rr),2,function(k)diffs(rr[[k[1]]],rr[[k[2]]]),simplify=FALSE))
 results=c(results,rr)
}
perf=rows(lapply(results,"[[","summary"))
stopifnot(nrow(perf)==26,all(is.finite(perf$slope_oob)),all(is.finite(perf$citl_oob)))
dir.create(paste0(out,"prive"),mode="0700",showWarnings=FALSE)
saveRDS(as.list(audit),paste0(out,"prive/fit_diagnostics.rds"))
saveTab(assocs,"associations");saveTab(rows(effects),"group_risks");saveTab(missing,"missingness")
saveTab(rows(curves),"curves");saveTab(checks,"functional_form")
saveTab(perf,"performance");saveTab(rows(paired),"paired")
saveTab(rows(lapply(results,"[[","op")),"thresholds")
saveTab(rows(lapply(results[1:5],"[[","roc")),"roc")
saveTab(rows(lapply(results,function(r)data.frame(group=r$summary$group,id=r$summary$id,draw=1:B,r$boot))),"bootstrap")
paths=c(src,previous,"analysis/SEH_560_beoordeeld_20261215/u1.R")
saveTab(data.frame(path=paths,md5=unname(tools::md5sum(paths))),"inputs")
capture.output(sessionInfo(),file=paste0(out,"session.txt"))
print(perf[,c(1:5,9,13,17:21)],digits=4,row.names=FALSE)
print(rows(paired),digits=4,row.names=FALSE)
cat("SEH.U1 completed. Seed",seed,"B",B,"\n")
