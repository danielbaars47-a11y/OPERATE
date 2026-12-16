# OPERATE SEH.S3 • Missing-data audit and feasibility bounds, 16 December 2026
# Rscript --vanilla analysis/SEH_560_beoordeeld_20261215/missing_panels.R
# For the screens only run Rscript --vanilla missing_panels.R --aggregate with s3_bounds.csv.
# No imputation, model fitting, outcome-driven selection, hypothesis testing or source edits.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
if(dir.exists("tmp/riley_20261216/library")) .libPaths(c("tmp/riley_20261216/library",.libPaths()))
library(pmsampsize)
stopifnot(as.character(packageVersion("pmsampsize"))=="1.1.3")
base="outputs/SEH_560_beoordeeld_20261215/"
agg="--aggregate"%in%commandArgs(TRUE)
out=if(agg)"./" else paste0(base,"sample_size/")
save3=function(v,nm)write.csv(v,paste0(out,"s3_",nm,".csv"),row.names=FALSE,na="")
bind=function(x)do.call(rbind,unname(x))
P=list("4A"=c("Age","Tender","Bili","ALT"),"4C"=c("Tender","Pain","Bili","ALT"),
       "5A"=c("Age","Tender","Pain","Bili","ALT"))
if(!agg){
 src=paste0(base,c("prive/SEH_560_beoordeeld.rds","sample_size/s2_terms.csv","sample_size/s2_counts.csv","univariable/missingness.csv"))
 stopifnot(unname(tools::md5sum(src[1]))=="6447dad6a9249695d9ddd6a19aaba792")
 z=readRDS(src[1]); d=z$indexoverzicht; y=d$gallstone_related_disease
 id=d$participant_id; L=z$lab_status; T=z$lab_timing_open; C=z$celstatus
 stopifnot(all(vapply(list(z$cohort$participant_id,L$id,T$participant_id,C$id),identical,logical(1),y=id)),
  !anyNA(id),!anyDuplicated(id),identical(y,z$cohort$gallstone_related_disease),
  length(y)==560,sum(y==1)==81,sum(y==0)==479)
 u=read.csv(src[2]); prev=read.csv(src[3]); ref=read.csv(src[4])
 ix=c(Age=6,Tender=1,Pain=3,Bili=2,ALT=4)
 f=setNames(u$field[match(ix,u$id)],names(ix))
 stopifnot(identical(unname(f),c("age_years_at_index","seh_lo_drukpijn_ja_rechter_bovenbuik_analysis",
 "pijn_rechtsboven","index_lab_bilirubin_total_analysis","index_lab_alat_analysis")))
 D=setNames(d[f],names(f))
 R=setNames(C[f],names(f))
 one=L$klasse=="Eén datumkoppeling, tijd onzeker"
 repeatday=L$klasse=="Herhaling, eerste onbekend"
 none=L$klasse=="Geen betrouwbare koppeling"
 stopifnot(all(as.character(L$beeldvorming_indexdag)%in%c("TRUE","FALSE")),!anyNA(L$overnacht_nagaan),sum(one)==511,sum(repeatday)==16,sum(none)==33,all(one|repeatday|none),
 all(!is.na(D$Age)),all(is.finite(as.numeric(D$Age))))
 for(j in names(f)){
   v=D[[j]]; miss=is.na(v)
   if(j%in%c("Bili","ALT")){
    stopifnot(all(one[!miss]),all(as.numeric(v[!miss])>0))
    R[[j]][!one]=L$klasse[!one]
   }
   if(j%in%c("Pain","Tender"))stopifnot(setequal(na.omit(v),0:1))
   R[[j]][!miss]="Observed"
   stopifnot(!anyNA(R[[j]]),all((R[[j]]=="Observed")==!miss))
   old=ref[ref$id==ix[j],]
   stopifnot(all(R[[j]]%in%old$reason),sum(old$Freq)==560)
   for(i in seq_len(nrow(old)))stopifnot(sum(y==old$outcome[i]&R[[j]]==old$reason[i])==old$Freq[i])
 }
 O=!is.na(D)
 U=O
 for(j in c("Pain","Tender"))U[,j]=O[,j]|R[[j]]=="checkbox_group_unanswered"
 V=U
 for(j in c("Bili","ALT"))V[,j]=O[,j]|(one&R[[j]]=="leeg")
 labs=O[,"ALT"]&O[,"Bili"]
 stopifnot(sum(labs)==474)
 tab=function(labels){
   stopifnot(length(labels)==560,!anyNA(labels))
   t=bind(lapply(sort(unique(labels)),function(l){
     q=labels==l
     data.frame(category=l,n=sum(q),cases=sum(y[q]),controls=sum(1-y[q]))
   }))
   stopifnot(sum(t$n)==560,sum(t$cases)==81,sum(t$controls)==479)
   t[order(-t$n),]
 }
 field=function(obj)bind(lapply(names(obj),function(j)data.frame(term=j,tab(obj[[j]]))))
 save3(field(R),"reasons")
 m=bind(lapply(names(f),function(j){
   q=!O[,j]
   data.frame(term=j,missing=sum(q),pct=100*mean(q),missing_cases=sum(q&y==1),
    pct_cases=100*mean(q[y==1]),missing_controls=sum(q&y==0),pct_controls=100*mean(q[y==0]))
 }))
 save3(m,"missing")
 labgroup=paste(R$Bili,R$ALT,sep=" / ")
 save3(tab(labgroup),"bili_alt")
 save3(tab(T$timeflag),"linkage")
 save3(tab(paste(L$klasse,ifelse(nzchar(L$overnacht_nagaan),"next day check","no next day flag"),sep=" / ")),"timing")
 blank=one&(R$Bili=="leeg"|R$ALT=="leeg")
 aux=c("index_lab_asat_analysis","index_lab_af_analysis","index_lab_ggt_analysis")
 stopifnot(all(aux%in%names(d)))
 a=rowSums(!is.na(d[aux]))
 save3(tab(ifelse(!blank,"no linked target blank",paste("linked blank, observed AST/ALP/GGT count",a))),"blank_context")
 # Descriptive comparisons only. No inference about the missingness mechanism.
 count=function(q) data.frame(n=sum(q),cases=sum(y[q]),controls=sum(1-y[q]))
 details=function(q){
   age=as.numeric(D$Age[q]); obsT=q&O[,"Tender"];obsP=q&O[,"Pain"]
   data.frame(count(q),case_pct=100*mean(y[q]),age_median=median(age),age_q1=unname(quantile(age,.25)),
     age_q3=unname(quantile(age,.75)),tender_yes=sum(D$Tender[obsT]==1),tender_n=sum(obsT),
     pain_yes=sum(D$Pain[obsP]==1),pain_n=sum(obsP))
 }
 pats=list();bounds=list();profiles=list();gaps=list()
 for(p in names(P)){
   col=P[[p]]; clinical=setdiff(col,c("Bili","ALT"))
   allok=function(mat,sel=col)rowSums(!mat[,sel,drop=FALSE])==0
   cc=allok(O); clin=allok(O,clinical)
   stopifnot(identical(cc,clin&labs),sum(cc)==prev$n[prev$id==p],sum(y[cc])==prev$events[prev$id==p])
   gaps[[p]]=data.frame(panel=p,tab(ifelse(cc,"complete",ifelse(labs,"clinical only",ifelse(clin,"labs only","both")))))
   labels=apply(!O[,col,drop=FALSE],1,function(b)if(any(b))paste(col[b],collapse=" + ") else "complete")
   pats[[p]]=data.frame(panel=p,tab(labels))
   profiles[[p]]=rbind(data.frame(panel=p,group="complete",details(cc)),data.frame(panel=p,group="incomplete",details(!cc)))
   # B and C are conditional optimistic screens only. D and E are separate hypothetical reference scenarios.
   states=list(A_observed=cc,B_verified_checkbox=allok(U),C_verified_checkbox_and_assay_blanks=allok(V),
     D_all_clinical_if_measured_labs=labs,E_full_reference=rep(TRUE,560))
   stopifnot(all(!cc|states[[2]]),all(!states[[2]]|states[[3]]),all(!states[[3]]|one))
   bounds[[p]]=bind(lapply(names(states),function(s){
     q=states[[s]]
     data.frame(panel=p,k=length(col),scenario=s,count(q),added=sum(q&!cc),added_cases=sum(y[q&!cc]),
       same_day_imaging=sum(as.character(L$beeldvorming_indexdag[q])=="TRUE"))
   }))
 }
 save3(bind(pats),"patterns");save3(bind(gaps),"gaps");save3(bind(profiles),"profiles")
 bounds=bind(bounds)
 save3(bounds,"bounds")
 save3(data.frame(file=basename(src),md5=unname(tools::md5sum(src))),"sources")
}else bounds=read.csv("s3_bounds.csv")
stopifnot(nrow(bounds)==15,all(bounds$panel==rep(names(P),each=5)),all(bounds$k==rep(lengths(P),each=5)),
 !anyDuplicated(bounds[c("panel","scenario")]),all(bounds$n==bounds$cases+bounds$controls),
 all(bounds$cases<=81&bounds$controls<=479),all(bounds$n-bounds$added==rep(c(463,432,432),each=5)),
 all(bounds$cases-bounds$added_cases==rep(c(71,67,67),each=5)),
 all(bounds[6:10,3:9]==bounds[11:15,3:9]))
# Necessary complete-information benchmarks for sensitivity scenarios. No MI effective sample size inferred.
mx=function(p)-expm1(2*(p*log(p)+(1-p)*log1p(-p)))
rates=function(p,r){s=c(.9,r/(r+.05));(s-1)*log1p(-r*mx(p)/s)}
prec=function(p)ceiling((1.96/.05)^2*p*(1-p))
need=function(p,k,r){
 a=c(ceiling(k/rates(p,r)),prec(p))
 m=pmsampsize(type="b",parameters=k,prevalence=p,csrsquared=r*mx(p),shrinkage=.9)
 stopifnot(all(m$results_table[1:3,1]==a),max(a)==m$sample_size)
 c(a,max(a))
}
one_screen=function(i,fixed){
 g=bounds[i,]; p=if(fixed)81/560 else g$cases/g$n; k=g$k
 stopifnot(g$n>=prec(p))
 minr=uniroot(function(r)min(rates(p,r))*g$n-k,c(.000001,.9),tol=1e-12)$root
 stopifnot(need(p,k,minr+1e-7)[4]<=g$n,need(p,k,minr-1e-7)[4]>g$n)
 bind(lapply(c(.10,.15,.20),function(r){
   a=need(p,k,r)
   stopifnot((a[4]<=g$n)==(minr<=r))
   data.frame(panel=g$panel,scenario=g$scenario,k,n=g$n,cases=g$cases,basis=if(fixed)"target" else "subset",p,
    Nagelkerke_R2=r,shrink=a[1],optimism=a[2],precision=a[3],required_n=a[4],balance=g$n-a[4],min_R2=minr)
 }))
}
s=bind(lapply(c(FALSE,TRUE),function(f)bind(lapply(seq_len(nrow(bounds)),one_screen,fixed=f))))
stopifnot(nrow(s)==90,!anyDuplicated(s[c("panel","scenario","basis","Nagelkerke_R2")]))
save3(s,"screens")
print(bounds,row.names=FALSE)
print(subset(s,Nagelkerke_R2==.15&basis=="subset",select=c(panel,scenario,n,cases,required_n,balance,min_R2)),digits=5,row.names=FALSE)
cat("SEH.S3 checks passed. No imputation or outcome model fitted.\n")
capture.output(sessionInfo(),file=paste0(out,"s3_session.txt"))
