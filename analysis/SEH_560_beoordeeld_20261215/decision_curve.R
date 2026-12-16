# OPERATE SEH.S7 | DCA | Rscript --vanilla from OPERATE. No refitting.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
out="outputs/SEH_560_beoordeeld_20261215/models/"
script="analysis/SEH_560_beoordeeld_20261215/decision_curve.R"
inp=paste0(out,c("prive/available.rds","net_benefit.csv","s5_counts.csv","s5_corrected.csv","s6_bands.csv","s5_replicates.csv"))
stopifnot(identical(unname(tools::md5sum(inp)),c("483faf51577bb0e61816c768f5a4039c","8e949d41a535aa32afda24a67a89d7f7",
 "47e37abf2bc015ce62792c603e790461","19f030b969163eb146b702d3de37186a","f5c55fe068e3400370f462f3438626f7","c4a530c96308f3efba29d1bc88555d3c")))
s=readRDS(inp[1]); obj=s$models[["4A"]]; b=obj$refit
y=s$y; n=length(y); e=sum(y); ids=s$patient_id; B=1000L
terms=c("age10","tender","log2_bili","log2_alt")
X=cbind(intercept=1,as.matrix(obj$fit$model[terms]))
stopifnot(n==463,e==71,all(y%in%0:1),length(ids)==n,!anyNA(ids),!anyDuplicated(ids),
 all(obj$fit$model$y==y),all(s$errors[["4A"]]==""),identical(colnames(X),colnames(b)),
 nrow(b)==B,all(is.finite(b)),max(abs(drop(X%*%coef(obj$fit))-obj$lp))<1e-8,
 identical(dim(s$indices),c(n,B)),all(s$indices%in%seq_len(n)))
get4=function(i)subset(read.csv(inp[i]),sample=="available"&model=="4A")
s4=get4(2); counts=get4(3); s5=subset(get4(4),metric=="NB100")
u=subset(read.csv(inp[5]),group=="unscored"); rep5=get4(6)
stopifnot(nrow(u)==1,u$N==97,u$gallstones==10,nrow(rep5)==8*B)
W=vapply(seq_len(B),function(i)tabulate(s$indices[,i],nbins=n),integer(n))
trE=colSums(W*y); omit=W==0; nr=rowSums(omit)
stopifnot(all(colSums(W)==n),min(nr)>0,all(trE>0&trE<n))
prob=plogis(X%*%t(b)); app=plogis(obj$lp)
oob=rowSums(prob*omit)/nr
grid=(4:120)/400 # 1% to 30%, 0.25 percentage point spacing
ci=function(x,opt)unname(quantile(x,c(.025,.975),type=7))-opt
per100=function(tp,fp,w,N=n)100*(tp-w*fp)/N
# Model benefit corrected for optimism. Default policies require no training.
one=function(t){
 w=t/(1-t)
 all0=per100(e,n-e,w); allTrain=per100(trE,n-trE,w)
 pred=prob>=t
 train=per100(colSums(W*pred*y),colSums(W*pred*(1-y)),w)
 test=per100(colSums(pred*y),colSums(pred*(1-y)),w)
 optimism=mean(train-test)
 apparent=per100(sum(app>=t&y==1),sum(app>=t&y==0),w)
 corrected=apparent-optimism
 # Approximate shifted bootstrap intervals. Pair numerator and default in each draw.
 vs0=ci(train,optimism); vsAll=ci(train-allTrain,optimism)
 gain=corrected-all0
 # Monte Carlo departure if the no-fit default were also optimism-corrected.
 paired=apparent-all0-mean((train-allTrain)-(test-all0))
 stopifnot(abs(paired-gain-mean(allTrain-all0))<1e-10)
 flag=oob>=t; tp=sum(flag&y==1); fp=sum(flag&y==0); fn=e-tp; tn=n-e-fp
 oobNB=per100(tp,fp,w)
 stopifnot(abs(oobNB-all0-per100(-fn,-tn,w))<1e-9)
 M=n+u$N; E=e+u$gallstones
 fallback=per100(tp+u$gallstones,fp+u$N-u$gallstones,w,M)
 all560=per100(E,M-E,w,M)
 stopifnot(abs(fallback-all560-n/M*(oobNB-all0))<1e-9)
 if(t%in%s5$threshold){
   prev=rep5[rep5$threshold==t,]
   stopifnot(identical(prev$draw,seq_len(B)),max(abs(prev$train_NB100-train))<1e-9,
     max(abs(prev$test_NB100-test))<1e-9,all(prev$train_TP+prev$train_FN==trE))
 }
 data.frame(threshold=t,N=n,events=e,weight=w,NB_4A=corrected,NB_all=all0,NB_none=0,
   gain_all=gain,gain_all_lo=vsAll[1],gain_all_hi=vsAll[2],
   gain_none=corrected,gain_none_lo=vs0[1],gain_none_hi=vs0[2],
   equiv_avoided=gain/w,equiv_lo=vsAll[1]/w,equiv_hi=vsAll[2]/w,
   apparent,optimism,mcse=sd(train-test)/sqrt(B),default_MC_difference=paired-gain,
   OOB_4A=oobNB,OOB_gain_all=oobNB-all0,OOB_flagged=sum(flag),TP=tp,FP=fp,TN=tn,FN=fn,
   policy_N=M,policy_events=E,policy_flagged=sum(flag)+u$N,policy_NB=fallback,policy_all=all560,policy_gain_all=fallback-all560)
}
d=do.call(rbind,lapply(grid,one))
compare=function(a,b)stopifnot(length(a)==length(b),max(abs(a-b))<1e-9)
stopifnot(nrow(d)==117,all(is.finite(as.matrix(d))),all(d$TP+d$FN==71),all(d$FP+d$TN==392),
 nrow(s4)==6,nrow(s5)==8,nrow(counts)==16)
f=d[match(s4$threshold,grid),]
compare(f$NB_4A,s4$corrected);compare(f$NB_all,s4$all_per100)
h=d[match(s5$threshold,grid),]
compare(h$NB_4A,s5$corrected); compare(h$gain_none_lo,s5$lower);compare(h$gain_none_hi,s5$upper)
oo=subset(counts,method=="OOB_mean")
g=d[match(oo$threshold,grid),]
for(k in c("TP","FP","TN","FN"))compare(g[[k]],oo[[k]])
compare(g$OOB_4A,oo$NB100)
stopifnot(all(h$threshold==sort(unique(counts$threshold))))
store=function(df,file)write.csv(df,paste0(out,"s7_",file,".csv"),row.names=FALSE)
store(d,"curve");store(h,"selected")
store(data.frame(path=c(inp,script),md5=unname(tools::md5sum(c(inp,script)))),"manifest")
writeLines(c("SEH.S7 | frozen S4 refits, S5 and S6 checks | no new sampling",capture.output(sessionInfo())),paste0(out,"s7_session.txt"))
