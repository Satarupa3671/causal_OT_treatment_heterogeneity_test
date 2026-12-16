# Repository copy: paths point to the repository layout; the plotted numbers and drawing code are unchanged.
# Copy of Simulation/codes/confirmation_reporting_20261116/make_skewness_intensity.R (2026-11-21), output redirected; legend names aligned with the text.
#!/usr/bin/env Rscript
# Rebuild the skewness-intensity figure from completed summaries, without reruns.
# Usage: Rscript make_skewness_intensity.R [PROJECT_ROOT]
a <- commandArgs(TRUE); if(length(a)!=2) stop('Usage: Rscript redraw_skewness_intensity.R MAIN_STUDY_RESULTS OUTPUT_DIR')
script <- gsub('~+~',' ',sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]),fixed=TRUE)
root <- normalizePath(a[1],mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
src<-root
out<-normalizePath(a[2],mustWork=TRUE)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
methods<-c('proposed','cdf','qte','cdf_l2'); comps<-methods[-1]
s<-fread(file.path(src,'summary.csv'))[mechanism==3 & copula_treated==.99 & ratio==6 & method %in% methods]
p<-fread(file.path(src,'paired_differences.csv'))[mechanism==3 & copula_treated==.99 & ratio==6 & method %in% comps & reference=='proposed']
stopifnot(nrow(s)==48,nrow(p)==36,uniqueN(s$cell_id)==12,uniqueN(p$cell_id)==12,
 setequal(unique(s$n),c(100,300,600)),setequal(unique(s$depletion),c(0,.25,.5,.75)),
 all(s$completed==2000),all(s$complete_cell),all(s$failed==0),all(s$pending==0),
 all(p$complete_pairs==2000),all(p$complete_cell),
 all(s$rejections>=0 & s$rejections<=2000),max(abs(s$rejection_rate-s$rejections/2000))<1e-12,
 all(s$wilson_lower<=s$rejection_rate & s$rejection_rate<=s$wilson_upper),
 all(p$difference_lower<=p$rejection_difference & p$rejection_difference<=p$difference_upper))
z<-qnorm(.975); n<-s$completed; k<-s$rejections; ph<-k/n
center<-(ph+z^2/(2*n))/(1+z^2/n); radius<-z*sqrt(ph*(1-ph)/n+z^2/(4*n^2))/(1+z^2/n)
stopifnot(max(abs(s$wilson_lower-(center-radius)))<1e-12,max(abs(s$wilson_upper-(center+radius)))<1e-12)
# Source differences are comparator minus proposed; reverse estimate and both ends.
p[,`:=`(estimate= -rejection_difference,lower= -difference_upper,upper= -difference_lower)]
stopifnot(all(p$lower<=p$estimate & p$estimate<=p$upper))
top<-s[,.(cell_id,n,intensity=depletion,method,estimate=rejection_rate,lower=wilson_lower,upper=wilson_upper,replications=completed,measure='Rejection frequency')]
bottom<-p[,.(cell_id,n,intensity=depletion,method,estimate,lower,upper,replications=complete_pairs,measure='Proposed minus comparison')]
x<-rbindlist(list(top,bottom));x[,sample_label:=factor(paste0('n = ',n),levels=paste0('n = ',c(100,300,600)))];x[,measure:=factor(measure,levels=c('Rejection frequency','Proposed minus comparison'))]
colors<-c(proposed='#0072B2',cdf='#D55E00',qte='#009E73',cdf_l2='#CC79A7')
shapes<-c(proposed=16,cdf=17,qte=15,cdf_l2=18)
types<-c(proposed='solid',cdf='dashed',qte='dotdash',cdf_l2='twodash')
labels<-c(proposed='Proposed',cdf='Distribution-function maximum',qte='Quantile maximum',cdf_l2='Integrated squared comparison')
hlines<-data.table(measure=factor(c('Rejection frequency','Proposed minus comparison'),levels=levels(x$measure)),intercept=c(.05,0))
g<-ggplot(x,aes(intensity,estimate,colour=method,shape=method,linetype=method,group=method))+
 geom_hline(data=hlines,aes(yintercept=intercept),inherit.aes=FALSE,colour='#999999',linetype='longdash',linewidth=.3)+
 geom_line(linewidth=.5)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.015,linewidth=.35)+geom_point(size=1.65)+
 facet_grid(measure~sample_label,scales='free_y')+
 scale_x_continuous(breaks=c(0,.25,.5,.75),limits=c(-.025,.775),labels=c('0','0.25','0.50','0.75'))+
 scale_colour_manual(values=colors,breaks=methods,labels=labels)+scale_shape_manual(values=shapes,breaks=methods,labels=labels)+scale_linetype_manual(values=types,breaks=methods,labels=labels)+
 labs(x='Intensity, t',y=NULL)+
 theme_bw(base_size=9,base_family='sans')+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour='#E7E7E7',linewidth=.25),strip.background=element_rect(fill='#F1F3F5',colour='#C5C8CB',linewidth=.3),strip.text=element_text(size=8.5,colour='#222222'),legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=9.5),legend.key.width=grid::unit(1.6,'lines'),plot.caption=element_text(size=7.5,hjust=0),plot.margin=margin(6,7,6,6))+
 guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE),linetype=guide_legend(nrow=2,byrow=TRUE))
# Each estimate uses 2,000 replications; t=0 is the unpooled mechanism 3 null.
# Upper intervals are pointwise 95% Wilson; lower intervals are paired Monte Carlo.
fwrite(x,file.path(out,'confirmation_skewness_intensity.csv'))
writeLines(c('Mechanism 3; latent correlation 0.99; control-to-treated sample ratio 6.', 'Each point uses 2,000 replications. Intensity 0 is the unpooled mechanism 3 null run.', 'Upper panels show pointwise 95% Wilson intervals; lower panels show paired 95% Monte Carlo intervals.', 'Dashed references are 0.05 in upper panels and 0 in lower panels.', 'Differences are proposed minus comparison, reversing both original interval endpoints.'),file.path(out,'confirmation_skewness_intensity_README.txt'))
ggsave(file.path(out,'confirmation_skewness_intensity.pdf'),g,width=7.3,height=4.6,device=grDevices::pdf,useDingbats=FALSE)
ggsave(file.path(out,'confirmation_skewness_intensity.png'),g,width=7.3,height=4.8,dpi=220,bg='white')
cat('All 12 cells, 48 rate intervals and 36 paired intervals validated.\n')
print(dcast(x[measure=='Proposed minus comparison'],n+intensity~method,value.var='estimate'))
print(x[measure=='Proposed minus comparison' & intensity>0,.(min_lower=min(lower),positive_lower=sum(lower>0),total=.N),by=method])
