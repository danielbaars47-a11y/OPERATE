# OPERATE | handmatig uitvoeren vanuit de projectmap
options(warn=2,stringsAsFactors=FALSE)
Sys.umask("0077")
out="outputs/SEH_560_beoordeeld_20261215/"
d=readRDS(paste0(out,"prive/SEH_560_beoordeeld.rds"))$indexoverzicht
old=read.csv(paste0(out,"Overzicht.csv"),na.strings="")
y=d$gallstone_related_disease
stopifnot(length(y)==560,sum(y==1)==81,sum(y==0)==479,!anyDuplicated(d$participant_id))
# Verkennende prioritering na inzage in alle resultaten. Niet voor automatische selectie.
v=c("seh_lo_drukpijn_ja_rechter_bovenbuik_analysis","index_lab_bilirubin_total_analysis",
"pijn_rechtsboven","index_lab_alat_analysis","index_lab_ggt_analysis","age_years_at_index",
"pijn_epigastrisch","index_lab_af_analysis","index_lab_asat_analysis","index_lab_crp_analysis",
"index_lab_leukos_analysis","pijnbeloop","seh_lo_drukpijn_ja_linker_bovenbuik_analysis",
"index_lab_lipase_analysis","duur_le24","years_since_bariatric_surgery","braken",
"index_lab_glucose_analysis","m_cholesterol_analysis","seh_a_mictie_analysis")
naam=c("Drukpijn rechtsboven","Totaal bilirubine","Pijn rechtsboven","ALAT","Gamma-GT","Leeftijd","Epigastrische pijn","Alkalische fosfatase","ASAT","CRP","Leukocyten","Pijnbeloop","Drukpijn linksboven","Lipase","Pijnduur ≤24 uur","Tijd sinds operatie","Braken","Glucose","Cholesterolverlagers","Afwijkende mictie")
schaal=c(1,5,1,10,10,10,1,10,10,10,1,NA,1,10,1,1,1,1,1,1)
analyse=function(i){
 z=d[[v[i]]]
 ok=!is.na(z)
 u=y[ok]
 f=if(i==12)factor(z[ok],levels=c("Continu","Aanvalsgewijs","Continue pijn met aanvalsgewijze verergering")) else as.numeric(z[ok])/schaal[i]
 stopifnot(!anyNA(f))
 m=glm(u~f,family=binomial())
 stopifnot(m$converged, m$rank==if(i==12)3 else 2)
 b=coef(m)[-1]; se=sqrt(diag(vcov(m))[-1])
 W=drop(t(b)%*%solve(vcov(m)[-1,-1,drop=FALSE],b))
 p=pchisq(W,length(b),lower.tail=FALSE)
 prev=old[old$veld==v[i]&!is.na(old$OR),]
 r=exp(b);l=exp(b-qnorm(.975)*se);h=exp(b+qnorm(.975)*se)
 stopifnot(nrow(prev)==length(b),all(prev$geldig==sum(ok)),all(prev$n1==sum(u)),max(abs(log(c(r,l,h)/c(prev$OR,prev$laag,prev$hoog))))<1e-4)
 data.frame(rang=i,kenmerk=naam[i],vergelijking=prev$vergelijking,N=sum(ok),cases=sum(u),controles=sum(u==0),ontbrekend=sum(!ok),beschikbaar_pct=100*mean(ok),verdeling_cases=prev$cases,verdeling_controles=prev$controles,OR=r,laag=l,hoog=h,p_globaal=c(p,rep(NA_real_,length(b)-1)),df=length(b),moment=prev$moment,veld=v[i],row.names=NULL)
}
a=do.call(rbind,lapply(1:20,analyse))
stopifnot(length(unique(a$veld))==20,nrow(a)==21)
write.csv2(a,paste0(out,"Top20_SEH.csv"),row.names=FALSE,na="",fileEncoding="UTF-8")
write.csv(a,paste0(out,"Top20_SEH_invoer.csv"),row.names=FALSE,na="")
print(a[,c(1,2,4,5,11:14)],digits=4,row.names=FALSE)
print(table(d[[v[1]]],d[[v[3]]]))
print(cor.test(d[[v[4]]],d[[v[9]]],method="spearman",exact=FALSE)$estimate)
print(sum(complete.cases(d[v[c(4,9)]])))
print(table(y[d[[v[20]]]=="1"&!is.na(d[[v[20]]])],d$donkere_urine[d[[v[20]]]=="1"&!is.na(d[[v[20]]])],useNA="always"))
print(table(complete.cases(d[v]),y))
print(table(complete.cases(d[v[1:8]]),y))

# Aanvullende gevoeligheidsanalyse per verdubbeling, met dezelfde patiënten.
lab=which(startsWith(v,"index_lab"))
check=do.call(rbind,lapply(lab,function(i){
 z=d[[v[i]]]; stopifnot(all(na.omit(z)>0))
 m=glm(y~log2(z),family=binomial())
 lin=glm(y~z,family=binomial())
 stopifnot(nobs(lin)==nobs(m),m$converged)
 ci=exp(coef(m)[2]+c(0,-1,1)*qnorm(.975)*sqrt(vcov(m)[2,2]))
 data.frame(kenmerk=naam[i],N=nobs(m),OR_verdubbeling=ci[1],laag=ci[2],hoog=ci[3],max_Cook_lineair=max(cooks.distance(lin)),max_Cook_log2=max(cooks.distance(m)))
}))
print(check,digits=3,row.names=FALSE)
write.csv2(check,paste0(out,"Top20_lab_sensitiviteit.csv"),row.names=FALSE)
