# SEH.S8 | frozen release, technical parity and validation planning, no new clinical fit
options(warn=2,stringsAsFactors=FALSE,digits=16)
Sys.umask("0077")
a="analysis/SEH_560_beoordeeld_20261215/"
out="outputs/SEH_560_beoordeeld_20261215/models/"
input=c(paste0(out,c("prive/available.rds","coefficients.csv","performance.csv","s7_selected.csv")),
        paste0(a,"score_operate.R"),"outputs/SEH_560_beoordeeld_20261215/prive/SEH_560_beoordeeld.rds")
stopifnot(identical(unname(tools::md5sum(input)),c("483faf51577bb0e61816c768f5a4039c","3388112721306b81c05a1bbaacb3321a",
"dd9e2550e1d5810f3be3b2f42042cf60","1cd54aa18cef0fe9d4e8bcceca60fbd1","c782dd9e9f30890f9e609b1d40c56740","6447dad6a9249695d9ddd6a19aaba792")))
source(input[5]);source(paste0(a,"operate_4A.R"))
s=readRDS(input[1]); obj=s$models[["4A"]]; fit=obj$fit
d=readRDS(input[6])$indexoverzicht
u=match(s$patient_id,d$participant_id)
X=data.frame(age_years=d$age_years_at_index,ruq_tenderness=as.numeric(d$seh_lo_drukpijn_ja_rechter_bovenbuik_analysis),
             bilirubin_umol_L=d$index_lab_bilirubin_total_analysis,alt_U_L=d$index_lab_alat_analysis)
res=operate_4A(X)
stopifnot(nrow(X)==560,length(u)==463,!anyNA(u),!anyDuplicated(u),!anyDuplicated(d$participant_id),
 setequal(which(res$status=="scored"),u),all(s$y==d$gallstone_related_disease[u]),sum(s$y)==71,
 all(is.na(res$probability[-u])),sum(d$gallstone_related_disease)==81)
v=X[u,]; lp=as.numeric(obj$lp); p=plogis(lp)
tab=subset(read.csv(input[2]),model=="4A"&sample=="available")
stopifnot(identical(tab$term,c("intercept","age10","tender","log2_bili","log2_alt")),
 max(abs(coef(fit)-tab$beta))<1e-12,max(abs(res$logit[u]-lp))<1e-12,
 max(abs(res$probability[u]-p))<1e-12,all(res$at_least_5pct[u]==(p>=.05)),
 max(abs(operate_probability(v,"4A","available",input[2])-p))<1e-12)
# Only for the in-memory local Node parity test. No record keys or outcomes.
if(identical(commandArgs(TRUE),"--pipe-test")){
 cat(jsonlite::toJSON(cbind(v,lp,p),digits=NA));quit(save="no")
}
bad=v[rep(1,10),]
bad$age_years[1:2]=c(17,Inf);bad$ruq_tenderness[3:4]=c(-1,2)
bad$bilirubin_umol_L[5:7]=c(0,-1,NaN);bad$alt_U_L[8:10]=c(-2,Inf,0)
stopifnot(all(operate_4A(bad)$status=="invalid"))
ext=data.frame(age_years=c(101,50,45),ruq_tenderness=0,bilirubin_umol_L=c(5,1001,5),alt_U_L=c(60,12,10001))
stopifnot(all(operate_4A(ext)$check_range),all(operate_4A(ext)$status=="scored"))
for(k in names(v)){
 vv=v;vv[[k]][]=NA_real_
 stopifnot(all(operate_4A(vv)$status=="missing"),all(is.na(operate_4A(vv)$at_least_5pct)))
}
synthetic=data.frame(age_years=c(50,50,40,60,45,45),ruq_tenderness=c(0,1,0,1,0,NA),
 bilirubin_umol_L=c(16,16,6,24,7,10),alt_U_L=c(32,32,14,55,18,22))
saveCSV=function(d,k)write.csv(d,paste0(out,"s8_",k,".csv"),row.names=FALSE,na="")
saveCSV(cbind(synthetic,operate_4A(synthetic)),"examples")
saveCSV(tab,"coefficients")
saveCSV(subset(read.csv(input[3]),sample=="available"&model=="4A"&metric%in%c("AUC","Brier","Slope","CITL")),"benchmarks")
# Planning assumptions: independent new patients, empirical covariate distribution, stochastic outcomes.
# Expectation of functions of (LP,Y) summed exactly over the two possible outcomes per point.
z=qnorm(.975); goal=function(variance,half)ceiling(z^2*variance/half^2)
wilson=function(k,theta)z*sqrt(theta*(1-theta)/k+z^2/(4*k^2))/(1+z^2/k)
scenario=function(label,rate,slope,coverage,retention){
 root=function(b)uniroot(function(a)mean(plogis(a+b*lp))-rate,c(-30,30),tol=1e-12)$root
 alpha=root(slope); q=plogis(alpha+slope*lp); r=mean(q); flag=as.numeric(p>=.05)
 # slope with estimated intercept. CITL offset with sandwich variance.
 Z=cbind(1,lp); info=crossprod(Z,Z*(q*(1-q)))/length(q)
 Vsl=solve(info)[2,2]
 citl=root(1);mu=plogis(citl+lp)
 Vcitl=mean(q*(1-q)+(q-mu)^2)/mean(mu*(1-mu))^2
 oe=r/mean(p); Voe=mean(q*(1-q)+(q-oe*p)^2)/mean(p)^2
 # AUC influence variance using half credit for ties.
 w1=q/sum(q);w0=(1-q)/sum(1-q)
 H=outer(lp,lp,function(x,y)(x>y)+.5*(x==y))
 f=drop(H%*%w0);g=drop(t(H)%*%w1); auc=sum(w1*f)
 stopifnot(abs(auc-sum(w0*g))<1e-10)
 Vauc=sum(w1*(f-auc)^2)/r+sum(w0*(g-auc)^2)/(1-r)
 # At 5%, standardized NB = E[benefit]/r. Increment vs all in net cases per 100.
 w=.05/.95
 snb=mean(flag*(q-w*(1-q)))/r
 Vsnb=mean(q*(flag-snb)^2+(1-q)*(w*flag)^2)/r^2
 delta=100*mean((flag-1)*(q-w*(1-q)))
 Vdelta=100^2*mean((flag-1)^2*(q+w^2*(1-q)))-delta^2
 sens=sum(w1*flag)
 k=which(wilson(1:10000,sens)<=.05)[1]
 targets=c(n_slope=goal(Vsl,.15),n_CITL=goal(Vcitl,.15),n_OE=goal(Voe,.15),n_AUC=goal(Vauc,.05),
 n_stdNB=goal(Vsnb,.05),n_gain=goal(Vdelta,1),n_sens=ceiling(k/r))
 m=max(targets)
 data.frame(scenario=label,rate=r,alpha,slope,citl,oe,auc,snb,delta,sens,sensitivity_events=k,
   as.list(targets),limiting=names(which.max(targets)),scored=m,expected_events=m*r,coverage,retention,
   recruits=ceiling(m/(coverage*retention)),illustrative_DE_1.2=ceiling(1.2*m/(coverage*retention)))
}
base=scenario("Reference",mean(p),1,463/560,.95)
stress=scenario("Transport",.12,.8,.75,.95)
saveCSV(rbind(base,stress),"planning")
files=c(input,paste0(a,c("operate_4A.R","lock_4A.R")))
saveCSV(data.frame(path=files,md5=unname(tools::md5sum(files))),"manifest")
writeLines(c(sprintf("R parity | 463 valid, 97 unscored | max p deviation %.3g | 0 classification differences",max(abs(res$probability[u]-p))),
"Frozen inputs only. No refit or resampling.",capture.output(sessionInfo())),paste0(out,"s8_session.txt"))
