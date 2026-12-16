# Run from OPERATE after manuscript.R. Publication exports from aggregates only.
Sys.umask("0077");library(ggplot2);library(wesanderson)
src="outputs/SEH_560_beoordeeld_20261215/models/"
dest=paste0(src,"manuscript/")
readT=function(n)read.csv(paste0(dest,"table_",n,".csv"))
roc=readT("roc");cal=readT("calibration");bins=readT("distribution");diag=readT("diagnostic")
stopifnot(sum(bins$n)==463,nrow(roc)<=464,nrow(cal)==151,abs(diag$auc-.81679362)<1e-6,
 sum(readT("exclusions")$Freq)==222)
z=as.character(wesanderson::wes_palette("Zissou1"))
dark=function(x,f){a=col2rgb(x)*f;rgb(a[1],a[2],a[3],maxColorValue=255)}
ink=dark(z[1],.70);red=dark(z[5],.79)
sty=theme_classic(base_size=7,base_family="sans",base_line_size=.25)+
 theme(axis.text=element_text(size=6.5,color="black"),axis.title=element_text(size=7),
 plot.title=element_text(size=7,face="bold",margin=margin(b=5)),plot.margin=margin(5,9,5,6),
 axis.ticks.length=grid::unit(1,"mm"))
export=function(g,name,h){
 f=paste0(dest,name)
 for(s in c("pdf","png","tiff")){
  path=paste0(f,".",s)
  if(s=="pdf") pdf(path,width=175/25.4,height=h/25.4,useDingbats=FALSE)
  if(s=="png")ragg::agg_png(path,width=175,height=h,units="mm",res=300)
  if(s=="tiff")ragg::agg_tiff(path,width=175,height=h,units="mm",res=600,compression="lzw")
  print(g);dev.off()
 }
}
# Flow with mutually exclusive recorded primary reasons. Text fixed to checked frozen counts.
boxes=data.frame(x=c(rep(24,6),rep(75,5)),y=c(94,77,57,36,19,4,86,67,46,27,11),
 w=c(rep(45,6),rep(47,5)),h=c(9,9,9,10,10,7,9,11,24,11,13),
 fill=c(rep("#EFF6F7",5),ink,rep("white",5)),
 text=c("2,536 Castor records","1,593 marked as first episodes","789 initial emergency presentations",
 "567 eligible before clinical review\n88 cases and 479 controls","560 patients after clinical review\n81 cases and 479 controls",
 "463 in model 4A     71 cases and 392 controls","943 records without a first-episode flag",
 "776 outpatient presentations\n28 with unassigned setting",
 "222 excluded before clinical review\n194 prior cholecystectomy\n9 missing outcome assessments\n8 chronology or source conflicts\n7 uncertain biliary diagnoses or evidence\n3 unresolved surgical histories\n1 unresolved identity",
 "7 cases excluded after review\n1 after CT review and 6 for competing causes\nor attribution to a different episode",
 "97 without a score (10 cases)\n76 missing labs only, 11 examination only\n10 missing both"))
seg=data.frame(x=c(rep(24,5),rep(24,5)),y=c(89.5,72.5,52.5,31,14,86,67,46,27,11),
 xe=c(rep(24,5),rep(51.5,5)),ye=c(81.5,61.5,41,24,7.5,86,67,46,27,11))
p1=ggplot()+geom_segment(data=seg,aes(x=x,y=y,xend=xe,yend=ye),linewidth=.24,colour="#34454B",
 arrow=grid::arrow(length=grid::unit(1.35,"mm"),type="closed"))+
 geom_rect(data=boxes,aes(xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2,fill=I(fill)),linewidth=.23,colour=ink)+
 geom_text(data=boxes,aes(x,y,label=text,colour=I(ifelse(fill==ink,"white","black"))),size=6.9/.pt,lineheight=1.08)+
 coord_cartesian(xlim=c(0,100),ylim=c(0,100),expand=FALSE)+theme_void()+theme(plot.margin=margin(3,3,3,3))
export(p1,"Figure_1_flow",152)
base=ggplot()+geom_abline(slope=1,intercept=0,linetype="42",linewidth=.24,colour="#444444")+
 scale_x_continuous(breaks=0:5/5,limits=c(0,1),expand=expansion(mult=.012))+
 scale_y_continuous(breaks=0:5/5,limits=c(0,1),expand=expansion(mult=.012))+sty
a1=base+geom_path(data=roc,aes(x,y),colour=ink,linewidth=.35)+
 annotate("text",x=.66,y=.20,label=sprintf("Out-of-bag AUC %.3f",diag$auc),size=6.8/.pt)+
 labs(x="1 - specificity",y="Sensitivity",title="a   Discrimination")
a2=base+geom_ribbon(data=cal,aes(x=x,ymin=lo,ymax=hi),fill=z[2],alpha=.4)+
 geom_line(data=cal,aes(x,fit),colour=ink,linewidth=.35)+
 labs(x="Predicted probability",y="Observed probability",title="b   Calibration")
p3=ggplot(bins,aes(mid,n))+geom_col(width=.047,fill=ink)+
 scale_x_continuous(breaks=0:10/10,limits=c(0,1),expand=expansion(mult=.005))+
 scale_y_continuous(breaks=c(0,50,100,150),limits=c(0,165),expand=c(0,0))+
 labs(x="Predicted probability",y="Patients",title="c   Distribution of out-of-bag probabilities in 463 patients")+sty
stopifnot(sum(ggplot_build(p3)$data[[1]]$y)==463)
p2=cowplot::plot_grid(cowplot::plot_grid(a1,a2,nrow=1),p3,ncol=1,rel_heights=c(2.4,1))
export(p2,"Figure_2_performance",119)
# Preserve verified S7 graph including its annotations and vector format.
stem=paste0(src,"OPERATE_SEH_decision_curve")
for(k in c(".pdf",".png"))stopifnot(file.copy(paste0(stem,k),paste0(dest,"Figure_3_utility",k),overwrite=TRUE))
d=read.csv(paste0(src,"s7_curve.csv"))
stopifnot(nrow(d)==117,all(d$N==463),all(d$events==71))
d$x=d$threshold*100
z=as.character(wes_palette("Zissou1"))
dark=function(x,f){a=col2rgb(x)*f;rgb(a[1],a[2],a[3],maxColorValue=255)}
pal=c("Model 4A"=dark(z[1],.70),"Investigate all"=dark(z[5],.79),"Investigate none"="#333333")
ll=c("Model 4A"="solid","Investigate all"="42","Investigate none"="13")
sty=theme_classic(base_size=7,base_family="sans",base_line_size=.25)+
 theme(axis.text=element_text(size=6.5,color="black"),axis.title=element_text(size=7),
  plot.title=element_text(size=7,face="bold",margin=margin(b=4)),legend.position="top",
  legend.margin=margin(0,0,1,0),legend.box.spacing=grid::unit(1,"mm"),
  legend.key.width=grid::unit(10,"mm"),legend.text=element_text(size=7),
  plot.margin=margin(4,9,4,6),axis.ticks.length=grid::unit(1,"mm"))
vline=geom_vline(xintercept=5,linewidth=.19,linetype="32",colour="#777777")
long=data.frame(x=d$x,nb=c(d$NB_none,d$NB_all,d$NB_4A),policy=factor(rep(rev(names(pal)),each=nrow(d)),levels=names(pal)))
A=ggplot(long,aes(x,nb,colour=policy,linetype=policy))+vline+
 geom_line(linewidth=.34)+scale_colour_manual(values=pal,name=NULL)+scale_linetype_manual(values=ll,name=NULL)+
 scale_x_continuous(breaks=c(1,5,10,15,20,25,30),expand=expansion(mult=.008))+
 scale_y_continuous(breaks=seq(-20,15,5),expand=expansion(mult=.05))+
 labs(title="a   Decision curves for symptomatic gallstone disease",x="Threshold for biliary investigation (%)",y="Net benefit per 100 patients")+sty
L=subset(d,x<=10)
B=ggplot(L,aes(x,gain_all))+geom_ribbon(aes(ymin=gain_all_lo,ymax=gain_all_hi),fill=z[2],alpha=.35)+
 geom_hline(yintercept=0,linewidth=.23,linetype="13")+vline+
 geom_line(linewidth=.34,colour=pal[1])+geom_point(data=subset(L,x==5),size=1.35,colour=pal[1])+
 scale_x_continuous(breaks=1:10,expand=expansion(mult=.008))+
 labs(title="b   Model 4A minus investigate all at low thresholds (pointwise 95% intervals)",
      x="Threshold for biliary investigation (%)",y="Net benefit difference per 100")+sty
pic=cowplot::plot_grid(A,B,ncol=1,align="v",axis="lr",rel_heights=c(1.2,1))
draw=function(){
 grid::grid.newpage()
 print(pic,newpage=FALSE,vp=grid::viewport(y=.525,height=.95))
 grid::grid.text("463 scored patients, 71 cases. Optimism correction with 1,000 bootstrap samples. Vertical lines mark 5%.",
  x=.04,y=.024,just="left",gp=grid::gpar(fontsize=6.5,fontfamily="sans"))
}

ragg::agg_tiff(paste0(dest,"Figure_3_utility.tiff"),width=175,height=146,units="mm",res=600,compression="lzw")
draw();dev.off()
writeLines(c("Width 175 mm. Heights 152, 119, 146 mm. PDF vector, PNG 300 dpi, TIFF LZW 600 dpi.",
 paste("Zissou1",ink,red,z[2]),capture.output(sessionInfo())),paste0(dest,"figure_session.txt"))
