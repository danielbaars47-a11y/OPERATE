# OPERATE SEH.S6 | 16 December 2026 | Rscript --vanilla from OPERATE
# Confidential retrospective audit of the step 5 classification. No new fits.
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
base="outputs/SEH_560_beoordeeld_20261215/"
out=paste0(base,"models/")
script="analysis/SEH_560_beoordeeld_20261215/case_review.R"
paths=c(paste0(base,"prive/SEH_560_beoordeeld.rds"),paste0(out,c("prive/available.rds","s5_counts.csv")),
 "outputs/SEH_560_20261215/prive/uitkomstaudit.csv","results/first_visit_2026-10-27_v3/outcomes_SEH.csv",
 "OPERATE data/Buikpijn_na_bariatrische_chirurg_export_20260622.csv")
stopifnot(identical(unname(tools::md5sum(paths)),c("6447dad6a9249695d9ddd6a19aaba792","483faf51577bb0e61816c768f5a4039c",
 "47e37abf2bc015ce62792c603e790461","e2263a0890aacae478c3175dcf51c9a8","325919b8f319f486583fe471276a5959","e5940e8f209ee67624af1ec227e3444c")))
d=readRDS(paths[1])$indexoverzicht
id=as.character(d$participant_id); y=d$gallstone_related_disease
N=length(id)
stopifnot(N==560,!anyDuplicated(id),all(nzchar(id)),!anyNA(id),sum(y==1)==81,sum(y==0)==479)
s=readRDS(paths[2]); a=s$models[["4A"]]; ix=match(s$patient_id,id); n=length(ix)
age=d$age_years_at_index; tender=d$seh_lo_drukpijn_ja_rechter_bovenbuik_analysis
bili=d$index_lab_bilirubin_total_analysis; alt=d$index_lab_alat_analysis
X=cbind(intercept=1,age10=as.numeric(age)/10,tender=as.numeric(tender),log2_bili=log2(as.numeric(bili)),log2_alt=log2(as.numeric(alt)))
B=1000L; b=a$refit
stopifnot(n==463,!anyDuplicated(ix),!anyNA(ix),setequal(which(complete.cases(X)),ix),all(y[ix]==s$y),
 sum(y[ix])==71,all(a$fit$model$y==s$y),identical(colnames(b),colnames(X)),all(is.finite(b)),nrow(b)==B,
 max(abs(X[ix,-1]-as.matrix(a$fit$model[,-1])))<1e-9,all(s$errors[["4A"]]==""),
 identical(dim(s$indices),c(n,B)),all(s$indices%in%seq_len(n)),max(abs(drop(X[ix,]%*%coef(a$fit))-a$lp))<1e-8)
omit=vapply(seq_len(B),function(j)tabulate(s$indices[,j],nbins=n)==0L,logical(n))
p=plogis(X[ix,]%*%t(b))
score=app=reps=frac=rep(NA_real_,N)
reps[ix]=rowSums(omit); stopifnot(min(reps[ix])>0)
score[ix]=rowSums(p*omit)/reps[ix]; app[ix]=plogis(a$lp)
frac[ix]=rowSums((p<.05)&omit)/reps[ix]
old=subset(read.csv(paths[3]),sample=="available"&model=="4A")
stopifnot(nrow(old)==16,setequal(old$method,c("apparent","OOB_mean")))
for(j in seq_len(nrow(old))){
 v=old[j,]; pos=(if(v$method=="apparent")app else score)[ix]>=v$threshold
 stopifnot(sum(pos&s$y==1)==v$TP,sum(pos&s$y==0)==v$FP,sum(!pos&s$y==1)==v$FN,sum(!pos&s$y==0)==v$TN)
}
ok=!is.na(score); miss=ok&y==1&score<.05; detected=ok&y==1&score>=.05
apmiss=ok&y==1&app<.05
stopifnot(sum(miss)==4,sum(apmiss)==3,sum(detected)==67,sum(!ok&y==1)==10)
mi=which(miss)[order(score[miss])]
alias=rep("",N); alias[mi]=paste0("M",1:4)
# Link Castor without reading free text, by unique study key.
dx=c("FU_einde_definitieve_diagnose_1_DEF_1","FU_einde_diagnose_definitief_ordinaal_2","FU_einde_definitieve_diagnose_3_ordinaal")
dd=c("definitieve_diagnose_datum","definitieve_diagnose_datum_2","Definiteve_diagnose_datum_3")
suf=c("","_1","_2")
opdx=c("Diagnose_heroperatie_definitief_ordinaal","Diagnose_heroperatie_2_definitief_ordinaal","Diagnose_heroperatie_3_definitief_ordinaal")
fields=c(opdx,"Participant Id","episodes","SEH_1stecontact","VG_cholecystectomie","Geslacht","SEH_datum","FU_einde_datum","B_operatie_type",dx,dd,
 as.vector(outer(c("Her_op","Her_op_datum","Her_op_soort","Diag_lap_IH","Diag_lap_vensters_open"),suf,paste0)))
readText=function(path,fields=NULL){
 args=list(file=path,sep=if(is.null(fields))"," else ";",colClasses="character",quote='"',na.strings=NULL,check.names=FALSE,fill=FALSE)
 if(!is.null(fields)){
  hdr=sub("^\ufeff","",names(do.call(read.csv,c(args,list(nrows=0)))))
  stopifnot(all(fields%in%hdr))
  args$colClasses=ifelse(hdr%in%fields,"character","NULL")
 }
 z=do.call(read.csv,args);names(z)=sub("^\ufeff","",names(z));z
}
link=function(z,key="participant_id"){
 k=z[[key]]; j=match(id,k)
 stopifnot(!anyDuplicated(k),!anyNA(j),identical(k[j],id)); z[j,,drop=FALSE]
}
au0=readText(paths[4]); au=link(au0); o=link(readText(paths[5])); r=link(readText(paths[6],fields),"Participant Id")
lab=paste0("audit_outcome_dx",1:3,"_def_label"); labels=as.matrix(o[lab])
stopifnot(nrow(au0)==567,sum(au0$inclusie=="TRUE")==N,all(au$inclusie=="TRUE"),all(y==au$Y_560),
 all(labels==as.matrix(au[lab])),all(y==o$gallstone_related_disease),all(o$analysis_eligible=="1"),
 all(r$episodes=="1"&r$SEH_1stecontact=="1"&r$VG_cholecystectomie=="1"))
dt=function(x)as.Date(x,"%d-%m-%Y")
index=dt(r$SEH_datum); end=dt(r$FU_einde_datum)
stopifnot(all(index==as.Date(o$index_date)),identical(end,as.Date(o$followup_end_date)),all(is.na(end)|index<=end))
lagdx=sapply(dd,function(k)as.integer(dt(r[[k]])-index))
colnames(lagdx)=paste0("dx",1:3,"_day")
ry=r$B_operatie_type%in%c(1,4,7,8)
ih=rowSums(labels=="interne_herniatie")>0
stopifnot(all(ih==(rowSums(as.matrix(r[dx])=="4")>0|(r[[dx[1]]]==""&o$audit_outcome_dx1_old_label=="interne_herniatie"))))
# Confirmation requires an active finding in a dated intervention during the registered episode.
ops=lapply(suf,function(tail){
 z=function(k)r[[paste0(k,tail)]]
 when=dt(z("Her_op_datum")); performed=z("Her_op")=="1"
 timing=ifelse(is.na(when),"unknown",ifelse(when<index,"before",ifelse(is.na(end),"unknown",ifelse(when>end,"after","within"))))
 inep=performed&timing=="within"
 active=z("Diag_lap_IH")%in%2:4
 data.frame(slot=match(tail,suf),participant_id=id,performed,timing,day=as.integer(when-index),type=z("Her_op_soort"),
   ih_code=z("Diag_lap_IH"),open_code=z("Diag_lap_vensters_open"),any_op=inep,assessed=inep&z("Diag_lap_IH")%in%1:4,
   op_diagnosis=r[[opdx[match(tail,suf)]]],op_ih=inep&r[[opdx[match(tail,suf)]]]=="4",same_op=inep&active&r[[opdx[match(tail,suf)]]]=="4",active=inep&active,open=inep&z("Diag_lap_vensters_open")%in%2:4,
   pre=performed&active&timing=="before",post=performed&active&timing=="after",
   undated=performed&active&timing=="unknown",unlinked=!performed&active,
   chole=inep&z("Her_op_soort")=="2",lithotomy=inep&z("Her_op_soort")=="3")
})
anyOp=function(k) Reduce("|",lapply(ops,"[[",k))
active=anyOp("active"); windows=anyOp("open")&!active; verified=ih&active
opday=function(k)apply(sapply(ops,function(v)ifelse(v[[k]],v$day,NA_integer_)),1,function(x)if(all(is.na(x)))NA_integer_ else min(x,na.rm=TRUE))
# Report explicit diagnosis, active surgery, and all discordance cells separately.
summ=function(k,name){
 n=sum(k); total=sum(k&verified)
 ci=if(n)binom.test(total,n)$conf.int else c(NA_real_,NA_real_)
 data.frame(group=name,N=n,gallstones=sum(k&y==1),final_IH=sum(k&ih),active_IH=sum(k&active),
 verified=total,rate=total/n,lower=ci[1],upper=ci[2],share_scored_IH=if(all(!k|ok))total/sum(verified&ok) else NA_real_,
 final_only=sum(k&ih&!active),active_only=sum(k&!ih&active),neither=sum(k&!ih&!active),
 open_no_active=sum(k&windows),final_open_no_active=sum(k&windows&ih),any_surgery=sum(k&anyOp("any_op")),active_field_answered=sum(k&anyOp("assessed")),
 operative_dx_IH=sum(k&anyOp("op_ih")),final_and_opdx=sum(k&ih&anyOp("op_ih")),verified_and_opdx_same_surgery=sum(k&ih&anyOp("same_op")),
 prior_active=sum(k&anyOp("pre")),later_active=sum(k&anyOp("post")),unknown_date_active=sum(k&anyOp("undated")),
 no_op_flag_active=sum(k&anyOp("unlinked")),no_closure_date=sum(k&is.na(end)),
 final_with_gallstones=sum(k&ih&y==1),verified_with_gallstones=sum(k&verified&y==1),
 active_with_gallstones=sum(k&active&y==1),retained_case_with_final_IH=sum(k&ih&y==1&au$besluit=="behouden"))
}
bands=function(x,breaks)ifelse(is.na(x),"unscored",as.character(cut(x,breaks,right=FALSE,include.lowest=TRUE)))
grp=function(x,breaks,mask=rep(TRUE,N)){
 g=bands(x,breaks)
 keys=c(levels(cut(x,breaks,right=FALSE,include.lowest=TRUE)),"unscored")
 do.call(rbind,lapply(keys,function(u)summ(mask&g==u,u)))
}
breaks=c(0,.05,.1,.2,1); detail=c(0,sort(unique(old$threshold)),1)
dist=rbind(grp(score,breaks),summ(ok&score>=.05,"flagged"),summ(ok,"scored"),summ(rep(TRUE,N),"all"))
stopifnot(all(dist$N==c(138,152,72,101,97,325,463,560)),all(dist$N==with(dist,verified+final_only+active_only+neither)),
 all(colSums(dist[1:5,c("N","gallstones","verified","final_IH")])==unlist(dist[8,c("N","gallstones","verified","final_IH")])))
# Private linked audit, no names or free text.
proof=o[grep("^audit_outcome_(evidence_|definition_met_)",names(o),value=TRUE)]
clinical=data.frame(age,sex_code=r$Geslacht,procedure=r$B_operatie_type,years_post=d$years_since_bariatric_surgery,
 tender,bili,alt,ruq=d$pijn_rechtsboven,epigastric=d$pijn_epigastrisch,hours_le24=d$duur_le24,
 luq=d$pijn_linksboven,left_flank=d$pijn_linkerflank,intake=d$pijn_intake,course=d$pijnbeloop,nausea=d$misselijkheid_actueel,
 vomiting=d$braken,murphy=d$murphy,alp=d$index_lab_af_analysis,ggt=d$index_lab_ggt_analysis,
 crp=d$index_lab_crp_analysis,lipase=d$index_lab_lipase_analysis)
log=data.frame(participant_id=id,alias,y,score,app,reps,frac,miss,apmiss,band=bands(score,breaks),ry,ih,active,verified,windows,
 ih_day=opday("active"),chole_day=opday("chole"),lithotomy_day=opday("lithotomy"),end_day=as.integer(end-index),labels,lagdx)
profiles=data.frame(log,clinical,proof)[mi,]
contrast=function(k,what){
 data.frame(group=what,N=sum(k),cases_below_both=sum(k&miss&apmiss),
   age_median=median(as.numeric(age[k])),tender=sum(tender[k]==1),bili_median=median(as.numeric(bili[k])),alt_median=median(as.numeric(alt[k])),
   reported_RUQ=sum(d$pijn_rechtsboven[k]==1,na.rm=TRUE),RUQ_known=sum(!is.na(d$pijn_rechtsboven[k])))
}
saveTab=function(v,nm,private=FALSE){
 if(!private)stopifnot(!any(grepl("participant|patient_id|record_id|^id$|alias",names(v))))
 write.csv(v,paste0(out,if(private)"prive/" else "","s6_",nm,".csv"),row.names=FALSE,na="")
}
# Public copy omits the private report's case-specific expectations.
# All input hashes, link checks, calculations and exports remain in place.
saveTab(log,"audit",TRUE);saveTab(profiles,"profiles",TRUE);saveTab(do.call(rbind,ops),"operations",TRUE)
saveTab(dist,"bands");saveTab(grp(score,detail),"fine_bands");saveTab(grp(score,breaks,ry),"rygb")
saveTab(grp(app,breaks),"apparent")
saveTab(rbind(contrast(miss,"below"),contrast(detected,"flagged")),"comparison")
saveTab(data.frame(file=c(paths,script),md5=unname(tools::md5sum(c(paths,script)))),"manifest")
writeLines(c("SEH.S6 | frozen S4 and S5 | no new sampling or fitting",capture.output(sessionInfo())),paste0(out,"s6_session.txt"))
