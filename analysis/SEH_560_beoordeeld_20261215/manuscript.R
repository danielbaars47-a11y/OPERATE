# OPERATE S9 | manuscript summaries only. No change to model 4A.
Sys.umask("0077");options(warn=2,stringsAsFactors=FALSE)
base="outputs/SEH_560_beoordeeld_20261215/"
src=paste0(base,"models/"); out=paste0(src,"manuscript/")
dir.create(out,showWarnings=FALSE,mode="0700")
files=c(paste0(base,"prive/SEH_560_beoordeeld.rds"),paste0(src,"prive/s6_audit.csv"),"results/first_visit_2026-10-27_v3/outcomes_SEH.csv",paste0(src,"prive/available.rds"))
stopifnot(identical(unname(tools::md5sum(files)),c("6447dad6a9249695d9ddd6a19aaba792","870a4c52b86618c6737db12de279f3c5","325919b8f319f486583fe471276a5959","483faf51577bb0e61816c768f5a4039c")))
d=readRDS(files[1])$indexoverzicht
id=as.character(d$participant_id);y=d$gallstone_related_disease
join=function(x){
 j=match(id,x$participant_id)
 stopifnot(!anyDuplicated(x$participant_id),!anyNA(j));x[j,]
}
log6=join(read.csv(files[2],colClasses=c(participant_id="character")))
allED=read.csv(files[3],colClasses="character",na.strings=NULL)
o=join(allED);fit=readRDS(files[4])
stopifnot(nrow(allED)==789,sum(allED$analysis_eligible=="1")==567,all(o$analysis_eligible=="1"),
 !anyDuplicated(id),length(id)==560,all(y==log6$y),sum(y)==81,all(o$gallstone_related_disease==y))
ok=!is.na(log6$score)
stopifnot(sum(ok)==463,sum(y[ok])==71,all(log6$miss==(ok&y==1&log6$score<.05)))
ix=match(fit$patient_id,id)
stopifnot(setequal(ix,which(ok)),max(abs(log6$app[ix]-plogis(fit$models[["4A"]]$lp)))<1e-10)
saveT=function(df,k)write.csv(df,paste0(out,"table_",k,".csv"),row.names=FALSE,na="")
ex=subset(allED,analysis_eligible!="1")
saveT(as.data.frame(table(reason=ex$audit_outcome_status,prior=ex$prior_cholecystectomy_excluded,identity=ex$identity_review_required,eligibility=ex$clinical_eligibility_pending_code_verification)) |> subset(Freq>0),"exclusions")
age=d$age_years_at_index; sex=as.numeric(d$geslacht_analysis); op=as.numeric(d$b_operatie_type_analysis)
stopifnot(all(sex%in%0:1),all(op%in%c(1:9,NA)),!anyNA(as.Date(o$index_date)))
ry=op%in%c(1,4,7,8) # codes 1,4,7,8 in Castor. Sex 0 female, 1 male.
stopifnot(all(ry==log6$ry))
X=data.frame(Age=age,Female=1-sex,RYGB=as.numeric(ry),Sleeve=as.numeric(op%in%c(2,5)),OAGB=as.numeric(op%in%c(3,6)),
 Other=as.numeric(!op%in%1:8),Years=as.numeric(d$years_since_bariatric_surgery),
 Pain=d$pijn_rechtsboven,Epigastric=d$pijn_epigastrisch,Duration=d$duur_le24,
 Tender=as.numeric(d$seh_lo_drukpijn_ja_rechter_bovenbuik_analysis),Bili=d$index_lab_bilirubin_total_analysis,ALT=d$index_lab_alat_analysis,
 ALP=d$index_lab_af_analysis,CRP=d$index_lab_crp_analysis)
stopifnot(all(complete.cases(X[c("Age","Tender","Bili","ALT")])==ok))
groups=list(All=rep(TRUE,560),Cases=y==1,Controls=y==0,Scored=ok,Unscored=!ok,ScoredCases=ok&y==1,ScoredControls=ok&y==0)
bi=c("Female","RYGB","Sleeve","OAGB","Other","Pain","Epigastric","Duration","Tender")
bind=function(x)do.call(rbind,unname(x))
baseline=bind(lapply(names(X),function(k)bind(lapply(names(groups),function(g){
 i=groups[[g]]; v=na.omit(X[[k]][i]); n=length(v)
 if(k%in%bi)stopifnot(all(v%in%0:1))
 q=if(!k%in%bi)unname(quantile(v,c(.25,.5,.75))) else rep(NA_real_,3)
 data.frame(var=k,group=g,total=sum(i),valid=n,missing=sum(i)-n,yes=if(k%in%bi)sum(v) else NA,q1=q[1],median=q[2],q3=q[3])
}))))
saveT(baseline,"baseline")
saveT(bind(lapply(names(groups),function(g){
 i=groups[[g]];start=as.Date(o$index_date[i]);end=as.Date(o$followup_end_date[i]);delta=as.numeric(end-start)
 a=o$audit_outcome_definition_met_cholecystolithiasis[i]=="1"
 b=o$audit_outcome_definition_met_cholecystitis[i]=="1"
 stopifnot(all((a|b)==(y[i]==1)),all(delta>=0|is.na(delta)))
 data.frame(group=g,n=sum(i),first=min(start),last=max(start),end=max(end,na.rm=TRUE),unknown=sum(is.na(delta)),
   q1=quantile(delta,.25,na.rm=T),median=median(delta,na.rm=T),q3=quantile(delta,.75,na.rm=T),
   stone=sum(a&!b),infl=sum(b&!a),both=sum(a&b),
   unclear=sum(o$unclear_or_no_definitive_diagnosis_included_as_candidate_zero[i]=="1"&y[i]==0))
})),"followup")
# Separate descriptive strata. No cross-classification or inference on group differences.
strata=list(Female=sex==0,Male=sex==1,Under50=age<50,Age50plus=age>=50,RYGB=ry,Other=!ry&!is.na(op))
saveT(bind(lapply(names(strata),function(k){
 i=strata[[k]];take=i&ok
 data.frame(stratum=k,N=sum(i),events=sum(y[i]),scored=sum(take),scored_cases=sum(y[take]),below_in_cases=sum(log6$miss[take]))
})),"coverage")
# Validate OOB scores against saved bootstrap fits. No patient scores in exports.
obj=fit$models[["4A"]]; H=cbind(1,as.matrix(obj$fit$model[,-1]))
omit=apply(fit$indices,2,function(idx)tabulate(idx,nbins=463)==0)
p=rowSums(plogis(H%*%t(obj$refit))*omit)/rowSums(omit)
stopifnot(max(abs(p-log6$score[ix]))<1e-10)
Y=y[ix]; thr=sort(unique(p),decreasing=TRUE)
TP=vapply(thr,function(t)sum(Y[p>=t]),numeric(1))
FP=vapply(thr,function(t)sum(1-Y[p>=t]),numeric(1))
roc=data.frame(x=c(0,FP/392),y=c(0,TP/71))
auc=sum(diff(roc$x)*(head(roc$y,-1)+tail(roc$y,-1))/2)
stopifnot(abs(auc-(sum(rank(p)[Y==1])-71*72/2)/(71*392))<1e-10)
lp=qlogis(p)
# Descriptive calibration smoother only, evaluated on central 98% of OOB predictions.
smooth=glm(Y~splines::ns(lp,df=3),family=binomial())
stopifnot(smooth$converged,!smooth$boundary,smooth$rank==4L)
x=seq(quantile(p,.01),quantile(p,.99),length.out=151)
v=predict(smooth,newdata=data.frame(lp=qlogis(x)),type="link",se.fit=TRUE)
cal=data.frame(x=x,fit=plogis(v$fit),lo=plogis(v$fit-qnorm(.975)*v$se.fit),hi=plogis(v$fit+qnorm(.975)*v$se.fit))
stopifnot(all(is.finite(as.matrix(cal))),all(cal$lo<=cal$fit&cal$fit<=cal$hi))
saveT(cal,"calibration")
saveT(roc,"roc")
bins=hist(p,breaks=seq(0,1,.05),plot=FALSE,right=FALSE)
stopifnot(sum(bins$counts)==463)
saveT(data.frame(mid=bins$mids,n=bins$counts),"distribution")
saveT(as.data.frame(table(operation=op,useNA="always")),"opcodes")
saveT(data.frame(n=length(p),auc=auc,brier=mean((Y-p)^2),min_omit=min(rowSums(omit)),max_omit=max(rowSums(omit)),mean_p=mean(p),q01=min(x),q99=max(x)),"diagnostic")
saveT(data.frame(input=basename(files),md5=unname(tools::md5sum(files))),"sources")
