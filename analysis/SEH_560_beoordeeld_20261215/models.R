# OPERATE SEH.S4 | 2026-12-16 | Run from OPERATE using Rscript --vanilla
# analysis/SEH_560_beoordeeld_20261215/models.R
# Conditional validation of three fixed main-effect specifications. Base R.
# No imputation, model selection, rescaling from data, tuning or cut-off optimization.
options(stringsAsFactors=FALSE,warn=2)
Sys.umask("0077")
base="outputs/SEH_560_beoordeeld_20261215/"
out=paste0(base,"models/")
priv=paste0(out,"prive/")
script="analysis/SEH_560_beoordeeld_20261215/models.R"
src=c(paste0(base,"prive/SEH_560_beoordeeld.rds"),script)
stopifnot(unname(tools::md5sum(src[1]))=="6447dad6a9249695d9ddd6a19aaba792")
Z=readRDS(src[1]); d=Z$indexoverzicht; Y=d$gallstone_related_disease
id=d$participant_id
stopifnot(all(vapply(list(Z$cohort$participant_id,Z$celstatus$id,Z$lab_status$id),identical,logical(1),y=id)),
  !anyNA(id),!anyDuplicated(id),identical(Y,Z$cohort$gallstone_related_disease),
  length(Y)==560,sum(Y==1)==81,sum(Y==0)==479)
fields=c(age10="age_years_at_index",tender="seh_lo_drukpijn_ja_rechter_bovenbuik_analysis",
 pain="pijn_rechtsboven",log2_bili="index_lab_bilirubin_total_analysis",log2_alt="index_lab_alat_analysis")
X=vapply(fields,function(f){
 v=as.numeric(d[[f]])
 stopifnot(identical(is.na(v),is.na(d[[f]])),all(is.finite(na.omit(v))))
 v
},numeric(560))
stopifnot(all(colSums(!is.na(X))==c(560,539,520,476,474)),
 all(colSums(!is.na(X)&Y==1)==c(81,78,77,75,74)),all(na.omit(X[,1])>0))
for(j in 2:3)stopifnot(setequal(na.omit(X[,j]),0:1))
for(j in 4:5)stopifnot(all(na.omit(X[,j])>0),
 all(Z$lab_status$klasse[!is.na(X[,j])]=="Eén datumkoppeling, tijd onzeker"))
X[,1]=X[,1]/10; X[,4:5]=log2(X[,4:5])
P=list("4A"=c("age10","tender","log2_bili","log2_alt"),
       "4C"=c("tender","pain","log2_bili","log2_alt"),
       "5A"=names(fields))
rows=lapply(P,function(a)which(complete.cases(X[,a,drop=FALSE])))
stopifnot(identical(rows[["4C"]],rows[["5A"]]),all(rows[["4C"]]%in%rows[["4A"]]),
 all(lengths(rows)==c(463,432,432)),all(sapply(rows,function(i)sum(Y[i]))==c(71,67,67)))
dir.create(priv,recursive=TRUE,showWarnings=FALSE,mode="0700")
saveTab=function(v,nm){
 stopifnot(!any(grepl("participant|patient_id|record_id|^id$",names(v),ignore.case=TRUE)))
 write.csv(v,paste0(out,nm,".csv"),row.names=FALSE,na="")
}
bind=function(l)do.call(rbind,unname(l))
B=1000L; seed=20261216L
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed)
th=c(.05,.10,.15,.20,.25,.30)
netnames=paste0("NB",round(100*th))
# A positive result here hypothetically prompts further biliary investigation.
auc=function(y,s){
 m=sum(y); n=length(y)-m
 (sum(rank(s,ties.method="average")[y==1])-m*(m+1)/2)/(n*m)
}
fitml=function(x,y,off=rep(0,length(y))){
 if(length(unique(y))<2L)stop("one outcome level")
 g=glm.fit(x=x,y=y,family=binomial(),offset=off,control=glm.control(maxit=60,epsilon=1e-10))
 if(!isTRUE(g$converged)||g$boundary||g$rank!=ncol(x)||any(!is.finite(g$coefficients)))stop("unstable fit")
 if(any(g$fitted.values<=1e-12|g$fitted.values>=1-1e-12))stop("boundary probabilities")
 g
}
metrics=function(y,lp,train,base_rate){
 p=plogis(lp)
 if(train){
   # Regressing the training outcome on its unpenalized fitted logit gives 0/1.
   if(abs(mean(p-y))>1e-6||abs(mean((p-y)*lp))>1e-6)stop("ML score equations")
   a=0;s=1
 }else{
   a=unname(fitml(matrix(1,nrow=length(y)),y,lp)$coefficients[1])
   s=unname(fitml(cbind(1,lp),y)$coefficients[2])
 }
 net=vapply(th,function(t)100*mean((p>=t)*(y-(1-y)*t/(1-t))),numeric(1))
 c(AUC=auc(y,lp),Brier=mean((y-p)^2),Null_Brier=mean((y-base_rate)^2),CITL=a,Slope=s,setNames(net,netnames))
}
qs=function(x)unname(quantile(x,c(.025,.975),type=7))
# Conditional shifted percentile intervals. Pairs use the same draw before subtracting.
summ=function(x,train,test){
 optimism=train-test
 est=x-colMeans(optimism)
 ret=data.frame(metric=names(x),apparent=unname(x),mean_train=colMeans(train),mean_test=colMeans(test),
    optimism=colMeans(optimism),corrected=est,mcse=apply(optimism,2,sd)/sqrt(nrow(train)),lower=NA_real_,upper=NA_real_)
 for(j in which(names(x)%in%c("AUC","Brier"))){
    ret[j,c("lower","upper")]=qs(train[,j])-mean(optimism[,j])
 }
 rownames(ret)=NULL
 ret
}
run=function(sample_name,ii,mods){
 y=Y[ii];n=length(ii);p=mean(y)
 # Draw patients without stratification. The same index matrix is used by all common-sample models.
 indices=replicate(B,sample.int(n,n,replace=TRUE))
 train=list();test=list();ap=list();res=list();coeflist=list();diaglist=list()
 raw=list();fits=list();fail=list();altcheck=list()
 for(m in mods){
   cat(sample_name,m,"n",n,"events",sum(y),"\n")
   x=cbind(intercept=1,X[ii,P[[m]],drop=FALSE])
   f=fitml(x,y)
   lp=drop(x%*%f$coefficients)
   a=metrics(y,lp,TRUE,p)
   stopifnot(max(abs(a-metrics(y,lp,FALSE,p)))<1e-5,
     abs(mean(outer(lp[y==1],lp[y==0],">"))+.5*mean(outer(lp[y==1],lp[y==0],"=="))-a["AUC"])<1e-10)
   full=glm(y~.,data=data.frame(y,x[,-1,drop=FALSE]),family=binomial(),control=glm.control(maxit=60,epsilon=1e-10))
   environment(full$terms)=baseenv()
   attr(full$model,"terms")=full$terms
   full$call$data=quote(training_data)
   stopifnot(max(abs(coef(full)-coef(f)))<1e-7,full$converged)
   ck=cooks.distance(full);lev=hatvalues(full);dfb=dfbetas(full)
   stopifnot(all(is.finite(c(lev,ck,dfb))))
   risks=plogis(lp)
   # Diagnostic only. Do not select or refit based on these apparent residuals.
   strata=cut(x[,"log2_alt"],quantile(x[,"log2_alt"],seq(0,1,.25)),include.lowest=TRUE,labels=FALSE)
   altcheck[[m]]=bind(lapply(1:4,function(i){
     q=strata==i
     data.frame(sample=sample_name,model=m,bin=i,n=sum(q),cases=sum(y[q]),
       ALT_min=min(2^x[q,"log2_alt"]),ALT_max=max(2^x[q,"log2_alt"]),
       observed=mean(y[q]),predicted=mean(risks[q]),mean_residual=mean(y[q]-risks[q]))
   }))
   k=ncol(x)
   diaglist[[m]]=data.frame(sample=sample_name,model=m,n,events=sum(y),controls=n-sum(y),rank=f$rank,
     iterations=f$iter,min_p=min(risks),max_p=max(risks),max_cook=max(ck),
     max_hat=max(lev),max_abs_dfbeta=max(abs(dfb)),above_4_over_n=sum(ck>4/n),
     scaled_condition=kappa(scale(x[,-1,drop=FALSE]),exact=TRUE))
   b=matrix(NA_real_,B,k,dimnames=list(NULL,colnames(x)))
   tr=te=matrix(NA_real_,B,length(a),dimnames=list(NULL,names(a)))
   err=rep("",B); it=rep(NA_integer_,B)
   for(i in seq_len(B)){
     jj=indices[,i]
     ans=tryCatch({
       g=fitml(x[jj,,drop=FALSE],y[jj])
       z=drop(x%*%g$coefficients)
       list(beta=g$coefficients,iter=g$iter,
         train=metrics(y[jj],z[jj],TRUE,mean(y[jj])),
         test=metrics(y,z,FALSE,mean(y[jj])))
     },error=function(e)conditionMessage(e))
     if(is.character(ans)){err[i]=ans;next}
     tr[i,]=ans$train;te[i,]=ans$test;b[i,]=ans$beta;it[i]=ans$iter
   }
   ok=complete.cases(tr,te,b)
   cat("valid",sum(ok),"of",B,"\n")
   if(any(!ok))print(table(err[!ok]))
   stopifnot(sum(ok)>=.99*B,all(is.finite(tr[ok,])),all(is.finite(te[ok,])))
   train[[m]]=tr;test[[m]]=te;ap[[m]]=a
   res[[m]]=data.frame(sample=sample_name,model=m,n,events=sum(y),valid=sum(ok),
      summ(a,tr[ok,,drop=FALSE],te[ok,,drop=FALSE]))
   ci=t(apply(b[ok,,drop=FALSE],2,qs))
   coeflist[[m]]=data.frame(sample=sample_name,model=m,term=names(coef(f)),beta=coef(f),
       lo=ci[,1],hi=ci[,2],adjusted_OR=c(NA,exp(coef(f)[-1])),
       OR_lo=c(NA,exp(ci[-1,1])),OR_hi=c(NA,exp(ci[-1,2])),
       reverse_fraction=colMeans(sign(b[ok,,drop=FALSE])!=matrix(sign(coef(f)),sum(ok),k,byrow=TRUE)))
   export=matrix(NA_real_,B,1+length(fields),dimnames=list(NULL,c("intercept",names(fields))))
   export[,colnames(b)]=b
   stopifnot(identical(export[,colnames(b),drop=FALSE],b))
   raw[[m]]=data.frame(sample=sample_name,model=m,draw=seq_len(B),valid=ok,iterations=it,
     setNames(as.data.frame(tr),paste0("train_",names(a))),setNames(as.data.frame(te),paste0("test_",names(a))),
     setNames(as.data.frame(export),paste0("coef_",colnames(export))))
   fail[[m]]=err
   fits[[m]]=list(fit=full,lp=lp,cook=ck,leverage=lev,dfbetas=dfb,refit=b)
 }
 # Keep anything containing patient data or draw indices private.
 saveRDS(list(patient_id=id[ii],y=y,models=fits,indices=indices,errors=fail,fields=fields,
     transformations="age/10, log2(total bilirubin in micromol/L), log2(ALT in U/L), binary RUQ findings"),
     paste0(priv,sample_name,".rds"),compress="gzip")
 pairs=list()
 if(length(mods)>1){
   for(ab in list(c("4C","4A"),c("5A","4A"),c("5A","4C"))){
     i=ab[1];j=ab[2];ok=complete.cases(train[[i]],train[[j]],test[[i]],test[[j]])
     delta=summ(ap[[i]]-ap[[j]],(train[[i]]-train[[j]])[ok,,drop=FALSE],(test[[i]]-test[[j]])[ok,,drop=FALSE])
     pairs[[paste(i,j)]]=data.frame(first=i,second=j,n,events=sum(y),valid=sum(ok),delta)
   }
 }
 list(res=bind(res),alt=bind(altcheck),coefs=bind(coeflist),diag=bind(diaglist),pairs=bind(pairs),raw=bind(raw))
}
cat("SEH.S4, fixed ordinary logistic regression, seed",seed,"B",B,"\n")
A=run("common",rows[["5A"]],names(P))
Bfull=run("available",rows[["4A"]],"4A")
join=function(nm)rbind(A[[nm]],Bfull[[nm]])
perf=join("res"); draws=join("raw")
net=perf[perf$metric%in%netnames,]
net$threshold=th[match(net$metric,netnames)]
net$all_per100=100*(net$events/net$n-net$threshold)/(1-net$threshold)
net$none_per100=0
net$gain_vs_best_default=net$corrected-pmax(net$all_per100,0)
stopifnot(nrow(draws)==4000,nrow(net)==24,nrow(A$pairs)==33,nrow(perf)==44,
 all(is.finite(perf$corrected)),all(abs(perf$corrected-perf$apparent+perf$optimism)<1e-9))
saveTab(join("alt"),"alt_check");saveTab(perf,"performance");saveTab(A$pairs,"paired");saveTab(join("coefs"),"coefficients")
saveTab(join("diag"),"diagnostics");saveTab(net,"net_benefit");saveTab(draws,"bootstrap")
saveTab(data.frame(file=basename(src),md5=unname(tools::md5sum(src))),"inputs")
print(perf[!perf$metric%in%netnames,c("sample","model","metric","apparent","corrected","lower","upper")],digits=5,row.names=FALSE)
print(subset(A$pairs,metric%in%c("AUC","Brier"),select=c(first,second,metric,corrected,lower,upper)),digits=5,row.names=FALSE)
print(join("diag"),digits=4,row.names=FALSE)
cat("SEH.S4 complete\n")
capture.output(sessionInfo(),file=paste0(out,"session.txt"))
