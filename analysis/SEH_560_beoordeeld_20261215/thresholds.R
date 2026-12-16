# OPERATE SEH.S5 | 2026-12-16. Run Rscript --vanilla from the project root.
# Reuse S4 fits without any refitting or selection. Do not infer exclusion of other diagnoses.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
root="outputs/SEH_560_beoordeeld_20261215/models/"
script="analysis/SEH_560_beoordeeld_20261215/thresholds.R"
paths=paste0(root,c("prive/common.rds","prive/available.rds","net_benefit.csv","bootstrap.csv"))
stopifnot(identical(unname(tools::md5sum(paths[1:2])),c("e03f3db4189547057ce215e38228181d","483faf51577bb0e61816c768f5a4039c")))
z=readRDS(paths[1]); w=readRDS(paths[2])
net=read.csv(paths[3]); draws=read.csv(paths[4])
B=1000L; grid=c(.025,.05,.075,.10,.15,.20,.25,.30)
s4grid=c(.05,.10,.15,.20,.25,.30)
stopifnot(length(z$y)==432,sum(z$y)==67,length(w$y)==463,sum(w$y)==71)
overlap=match(z$patient_id,w$patient_id)
stopifnot(!anyNA(overlap),!anyDuplicated(overlap),all(w$y[overlap]==z$y))
saveTab=function(v,nm){
 stopifnot(!any(grepl("participant|patient_id|record_id|^id$",names(v),ignore.case=TRUE)))
 write.csv(v,paste0(root,"s5_",nm,".csv"),row.names=FALSE,na="")
}
bind=function(l)do.call(rbind,unname(l))
# Positive indicates risk >= threshold. Parts counts cases and controls explicitly.
parts=function(tp,fp,events,ctrl,t){
 fn=events-tp; tn=ctrl-fp
 div=function(a,b){value=a/b; value[!is.finite(value)]=NA_real_; value}
 cbind(TP=tp,FP=fp,TN=tn,FN=fn,flagged=tp+fp,
    sensitivity=div(tp,events),specificity=div(tn,ctrl),
    PPV=div(tp,tp+fp),NPV=div(tn,tn+fn),NB100=100*(tp-fp*t/(1-t))/(events+ctrl))
}
metrics=c("sensitivity","specificity","PPV","NPV","NB100")
# Location-shifted percentile intervals for Harrell corrected measures. No test or multiplicity claims.
# Suppress intervals at a boundary or when over 1% of replicates are undefined.
summ=function(x,tr,te,delta=FALSE){
 bind(lapply(metrics,function(k){
   a=tr[,k]; b=te[,k]; ok=is.finite(a)&is.finite(b); v=sum(ok); point=x[1,k]
   opt=est=lo=hi=NA_real_
   if(v>=.99*B&&is.finite(point)){
     opt=mean(a[ok]-b[ok]);est=point-opt
     if(delta||k=="NB100"||(point>0&&point<1&&est>0&&est<1)){
       q=unname(quantile(a[ok],c(.025,.975),type=7))-opt
       if(k!="NB100")q=pmax(if(delta)-1 else 0,pmin(q,1))
       lo=q[1];hi=q[2]
     }
   }
   outside=is.finite(est)&&k!="NB100"&&(est>1||est<(if(delta)-1 else 0))
   if(outside)est=lo=hi=NA_real_
   data.frame(metric=k,valid=v,apparent=point,optimism=opt,corrected=est,lower=lo,upper=hi,outside=outside)
 }))
}
run=function(dat,tag,m){
 y=dat$y; n=length(y); e=sum(y); c0=n-e; idx=dat$indices
 stopifnot(all(y%in%0:1),length(dat$patient_id)==n,!anyNA(dat$patient_id),!anyDuplicated(dat$patient_id),
           identical(dim(idx),c(n,B)),all(idx>=1&idx<=n),all(dat$errors[[m]]==""))
 obj=dat$models[[m]]; fit=obj$fit; b=obj$refit
 terms=if(m=="4A")c("age10","tender","log2_bili","log2_alt") else c("tender","pain","log2_bili","log2_alt")
 stopifnot(identical(colnames(b),c("intercept",terms)),nrow(b)==B,all(is.finite(b)),
   all(fit$model$y==y),identical(names(fit$model),c("y",terms)))
 X=cbind(1,as.matrix(fit$model[terms]))
 stopifnot(max(abs(drop(X%*%coef(fit))-obj$lp))<1e-8)
 prev=draws[draws$sample==tag&draws$model==m,]
 stopifnot(nrow(prev)==B,all(prev$valid),all(prev$draw==seq_len(B)),
   max(abs(b-as.matrix(prev[paste0("coef_",colnames(b))])))<1e-8)
 # n by B multiplicities. Zero multiplicity means the fitted model omitted the patient.
 W=vapply(seq_len(B),function(i)tabulate(idx[,i],nbins=n),integer(n))
 O=W==0; reps=rowSums(O)
 stopifnot(all(colSums(W)==n),min(reps)>0)
 R=plogis(X%*%t(b))
 score=rowSums(R*O)/reps
 app=plogis(obj$lp)
 stopifnot(all(is.finite(score)&score>=0&score<=1))
 train_e=colSums(W*y)
 stopifnot(all(train_e>0&train_e<n))
 single=function(flag,t)parts(sum(flag&y==1),sum(flag&y==0),e,c0,t)
 result=list();unc=list();boot=list();apparent=list();tr=list();te=list()
 for(i in seq_along(grid)){
   t=grid[i]; F=R>=t
   tr[[i]]=parts(colSums(W*F*y),colSums(W*F*(1-y)),train_e,n-train_e,t)
   te[[i]]=parts(colSums(F*y),colSums(F*(1-y)),e,c0,t)
   stopifnot(all(te[[i]][,"sensitivity"]==te[[i]][,"TP"]/e),
      all(te[[i]][,"specificity"]==te[[i]][,"TN"]/c0),
      all(tr[[i]][,"sensitivity"]==tr[[i]][,"TP"]/train_e),
      all(tr[[i]][,"specificity"]==tr[[i]][,"TN"]/(n-train_e)))
   apparent[[i]]=single(app>=t,t)
   held=single(score>=t,t)
   meta=data.frame(sample=tag,model=m,threshold=t,n=n,cases=e,controls=c0)
   result[[i]]=rbind(data.frame(meta,method="OOB_mean",held),data.frame(meta,method="apparent",apparent[[i]]))
   unc[[i]]=data.frame(meta,summ(apparent[[i]],tr[[i]],te[[i]]))
   if(t%in%s4grid){
     k=paste0("NB",round(t*100))
     old=net[net$sample==tag&net$model==m&net$metric==k,]
     stopifnot(nrow(old)==1,abs(old$corrected-unc[[i]]$corrected[unc[[i]]$metric=="NB100"])<1e-8,
       max(abs(tr[[i]][,"NB100"]-prev[[paste0("train_",k)]]))<1e-8,
       max(abs(te[[i]][,"NB100"]-prev[[paste0("test_",k)]]))<1e-8)
   }
   boot[[i]]=data.frame(sample=tag,model=m,threshold=t,draw=seq_len(B),
     setNames(as.data.frame(tr[[i]]),paste0("train_",colnames(tr[[i]]))),
     setNames(as.data.frame(te[[i]]),paste0("test_",colnames(te[[i]]))))
 }
 result=bind(result)
 for(h in unique(result$method)){
   s=result[result$method==h,]
   stopifnot(all(s$TP+s$FN==e),all(s$FP+s$TN==c0),all(diff(s$FN)>=0),all(diff(s$FP)<=0))
 }
 list(counts=result,unc=bind(unc),boot=bind(boot),score=score,app=apparent,tr=tr,te=te,
    info=data.frame(sample=tag,model=m,n,cases=e,unscored=560-n,unscored_cases=81-e,
       OOB_min=min(reps),OOB_median=median(reps),OOB_max=max(reps)))
}
a=run(z,"common","4A");cmod=run(z,"common","4C");wide=run(w,"available","4A")
join=function(nm)rbind(a[[nm]],cmod[[nm]],wide[[nm]])
pair=bind(lapply(seq_along(grid),function(i){
 data.frame(threshold=grid[i],comparison="4C minus 4A",
   summ(cmod$app[[i]]-a$app[[i]],cmod$tr[[i]]-a$tr[[i]],cmod$te[[i]]-a$te[[i]],TRUE))
}))
discord=bind(lapply(grid,function(t){
 f=a$score>=t; g=cmod$score>=t
 bind(lapply(c(1,0),function(v){
  h=z$y==v
  data.frame(threshold=t,outcome=v,both_flag=sum(h&f&g),only_4A=sum(h&f&!g),only_4C=sum(h&!f&g),neither=sum(h&!f&!g))
 }))
}))
counts=join("counts"); u=join("unc"); b=join("boot")
stopifnot(nrow(counts)==48,nrow(u)==120,nrow(b)==24000,nrow(pair)==40,
  all(rowSums(discord[3:6])==ifelse(discord$outcome==1,67,365)))
saveTab(counts,"counts");saveTab(u,"corrected");saveTab(b,"replicates");saveTab(pair,"paired")
saveTab(discord,"discordance");saveTab(join("info"),"coverage")
saveTab(data.frame(input=basename(c(paths,script)),md5=unname(tools::md5sum(c(paths,script)))),"inputs")
print(join("info"),row.names=FALSE)
print(subset(counts,method=="OOB_mean",select=-method),digits=4,row.names=FALSE)
print(subset(u,valid<B|is.na(lower)),digits=4,row.names=FALSE)
cat("SEH.S5 complete. Reused S4 bootstrap fits. No new fits.\n")
capture.output(sessionInfo(),file=paste0(root,"s5_session.txt"))
