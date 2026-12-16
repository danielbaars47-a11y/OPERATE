# Aggregate-only plot. Run from OPERATE. No refitting or smoothing.
Sys.umask("0077")
library(ggplot2)
library(wesanderson)
out="outputs/SEH_560_beoordeeld_20261215/models/"
d=read.csv(paste0(out,"s7_curve.csv"))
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
stem=paste0(out,"OPERATE_SEH_decision_curve")
pdf(paste0(stem,".pdf"),width=175/25.4,height=146/25.4,useDingbats=FALSE);draw();dev.off()
ragg::agg_png(paste0(stem,".png"),width=175,height=146,units="mm",res=300);draw();dev.off()
writeLines(c("175 x 146 mm, 300 dpi PNG, vector PDF, no smoothing. Zissou1 darkened for white backgrounds.",
 paste(names(pal),pal,ll),"Ribbon Zissou1[2] at 35% opacity",capture.output(sessionInfo())),paste0(out,"s7_figure.txt"))
