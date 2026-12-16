# Repository copy: paths point to the repository layout; the plotted numbers and drawing code are unchanged.
# Copy of Simulation/codes/confirmation_reporting_20261116/make_confirmation_figures.R (2026-11-21):
# figures only, written to OUTPUT_DIR; legend and axis names aligned with the manuscript text.
#!/usr/bin/env Rscript
# Rebuild figures and tables from completed confirmation summaries; no refitting or resampling.
# Usage: Rscript make_confirmation_figures.R [PROJECT_ROOT]
args <- commandArgs(TRUE)
if (length(args)!=2) stop('Usage: Rscript redraw_supplement_figures.R MAIN_STUDY_RESULTS OUTPUT_DIR')
script <- gsub('~+~', ' ', sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1]), fixed=TRUE)
root <- normalizePath(args[1],mustWork=TRUE)
suppressPackageStartupMessages({library(ggplot2);library(data.table)})
src <- root
out <- normalizePath(args[2],mustWork=TRUE)
repo <- normalizePath(file.path(dirname(gsub('~+~',' ',sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]),fixed=TRUE)),'..'),mustWork=TRUE)

source(file.path(repo,'simulation/main_study/R/dgp.R'))
d <- fread(file.path(src,'design.csv')); s <- fread(file.path(src,'summary.csv')); pair <- fread(file.path(src,'paired_differences.csv')); constants <- fread(file.path(src,'population_constants.csv'))
methods <- c('proposed','cdf','qte','cdf_l2','did')
stopifnot(nrow(d)==216, uniqueN(d$cell_id)==216, nrow(s)==1296,
          identical(sort(unique(s$method)),sort(c(methods,'omit_control'))),
          nrow(constants)==216, all(constants$status=='ok'),
          nrow(unique(d[,.(n,ratio,copula_treated,mechanism,depletion)]))==216)
s <- s[method %in% methods]
stopifnot(nrow(s)==1080, all(s$available),all(s$planned==2000),all(s$completed==2000),
          all(s$complete_cell),all(s$failed==0),all(s$pending==0),
          all(s$rejections>=0 & s$rejections<=2000),
          max(abs(s$rejection_rate-s$rejections/2000))<1e-12,
          all(s$wilson_lower<=s$rejection_rate & s$rejection_rate<=s$wilson_upper))
wilson <- function(k,n) {z<-qnorm(.975);p<-k/n; a<-(p+z^2/(2*n))/(1+z^2/n); b<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/(1+z^2/n);list(lower=a-b,upper=a+b)}
w<-wilson(s$rejections,s$completed)
stopifnot(max(abs(w$lower-s$wilson_lower))<1e-12,max(abs(w$upper-s$wilson_upper))<1e-12)
labels <- c(proposed='Proposed',cdf='Distribution-function maximum',qte='Quantile maximum',cdf_l2='Integrated squared comparison',did='Mean test')
cols <- c(proposed='#0072B2',cdf='#D55E00',qte='#009E73',cdf_l2='#CC79A7',did='#666666')
shapes <- c(proposed=16,cdf=17,qte=15,cdf_l2=18,did=4)
types <- c(proposed='solid',cdf='dashed',qte='dotdash',cdf_l2='twodash',did='dotted')
theme_set(theme_bw(base_size=10,base_family='sans')+theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour='#E7E7E7',linewidth=.25),strip.background=element_rect(fill='#F1F3F5',colour='#C5C8CB',linewidth=.3),strip.text=element_text(size=9,colour='#222222'),legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=10),legend.key.width=grid::unit(1.6,'lines'),plot.margin=margin(7,8,7,7),plot.caption=element_text(size=8,hjust=0)))
scales <- function(ms) list(scale_colour_manual(values=cols,breaks=ms,labels=labels[ms]),scale_shape_manual(values=shapes,breaks=ms,labels=labels[ms]),scale_linetype_manual(values=types,breaks=ms,labels=labels[ms]))
saveplot <- function(p,name,w,h,x) {fwrite(x,file.path(out,paste0(name,'.csv')));ggsave(file.path(out,paste0(name,'.pdf')),p,width=w,height=h,device=grDevices::pdf,useDingbats=FALSE);ggsave(file.path(out,paste0(name,'.png')),p,width=w,height=h,dpi=220,bg='white')}
mechanism_names <- c('2'='Dispersion (degree 2)','3'='Skewness (degree 3)','4'='Fourth moment (degree 4)')
decorate <- function(x) {x<-copy(x);if('mechanism' %in% names(x)) x[, mechanism_label:=factor(mechanism_names[as.character(mechanism)],levels=unname(mechanism_names))];if('copula_treated' %in% names(x)) x[,rho_label:=factor(sprintf('Correlation = %.2f',copula_treated),levels=sprintf('Correlation = %.2f',c(.5,.9,.99)))];if('depletion' %in% names(x)) x[,intensity_label:=factor(sprintf('Intensity = %.2f',depletion),levels=sprintf('Intensity = %.2f',c(.25,.5,.75)))];x}
common <- function() list(scale_x_log10(breaks=c(100,300,600),labels=c(100,300,600),expand=expansion(mult=.1)),labs(x='Treated sample size, n (log scale)'),guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE),linetype=guide_legend(nrow=2,byrow=TRUE)))
rateplot <- function(x,facet,ms,caption,ylim=c(0,1)) ggplot(x,aes(n,rejection_rate,colour=method,shape=method,linetype=method,group=method))+geom_hline(yintercept=.05,colour='#AAAAAA',linewidth=.3,linetype='longdash')+geom_line(linewidth=.5)+geom_errorbar(aes(ymin=wilson_lower,ymax=wilson_upper),width=.025,linewidth=.35)+geom_point(size=1.7)+facet+common()+scales(ms)+scale_y_continuous(limits=ylim,expand=expansion(mult=c(.015,.015)))+labs(y='Rejection frequency')
# Population laws on the actual post-outcome scale. delta equals 4t, t, 6t.
L<-qnorm(.9); v<-seq(0,1,length.out=501); u<-seq(0,1,length.out=501)
pop<-rbindlist(lapply(2:4,function(k) rbindlist(lapply(c(0,.25,.5,.75),function(t) data.table(mechanism=k,depletion=t,delta=t*c('2'=4,'3'=1,'4'=6)[as.character(k)],v=v)))))
pop[,`:=`(post_y=3+L*(2*v-1),density=polynomial_density(v,delta[1],mechanism[1])/(2*L)),by=.(mechanism,depletion)]
pop<-decorate(pop);pop[,intensity:=factor(sprintf('t = %.2f',depletion),levels=sprintf('t = %.2f',c(0,.25,.5,.75)))]
tcols<-c('#333333','#0072B2','#D55E00','#009E73');ttypes<-c('solid','dashed','dotdash','twodash')
p<-ggplot(pop,aes(post_y,density,colour=intensity,linetype=intensity))+geom_line(linewidth=.65)+facet_wrap(~mechanism_label,nrow=1)+scale_colour_manual(values=tcols)+scale_linetype_manual(values=ttypes)+labs(x='Post-period outcome',y='Population density')
saveplot(p,'confirmation_population',8,3.5,pop)
effects<-rbindlist(lapply(2:4,function(k)rbindlist(lapply(c(.25,.5,.75),function(t)data.table(mechanism=k,depletion=t,probability=u,difference=2*L*(polynomial_quantile(u,t*c('2'=4,'3'=1,'4'=6)[as.character(k)],k)-qbeta(u,2,2)))))))
effects<-decorate(effects);effects[,intensity:=factor(sprintf('t = %.2f',depletion),levels=sprintf('t = %.2f',c(.25,.5,.75)))]
p<-ggplot(effects,aes(probability,difference,colour=intensity,linetype=intensity))+geom_hline(yintercept=0,colour='#999999',linewidth=.3)+geom_line(linewidth=.65)+facet_wrap(~mechanism_label,nrow=1)+scale_colour_manual(values=tcols[-1])+scale_linetype_manual(values=ttypes[-1])+labs(x='Population quantile level',y='Treated minus null quantile')
saveplot(p,'confirmation_population_effects',8,3.2,effects)
main<-decorate(s[ratio==6 & depletion==.5 & method!='did'])
p<-rateplot(main,facet_grid(rho_label~mechanism_label),methods[1:4],'Pointwise 95% Wilson intervals; 2,000 replications per setting.')
saveplot(p,'confirmation_main_power',8,7,main)
# Identical null laws: pool the three independent mechanism-labelled runs.
null<-s[depletion==0,.(rejections=sum(rejections),completed=sum(completed),cells=.N),by=.(n,ratio,copula_treated,method)]
stopifnot(nrow(null)==90,all(null$cells==3),all(null$completed==6000));null[,rejection_rate:=rejections/completed];w<-wilson(null$rejections,null$completed);null[,`:=`(wilson_lower=w$lower,wilson_upper=w$upper)]
null<-decorate(null);null[,ratio_label:=factor(ifelse(ratio==1,'m = n','m = 6n'),levels=c('m = n','m = 6n'))]
p<-rateplot(null,facet_grid(rho_label~ratio_label),methods,'Pointwise 95% Wilson intervals; three independent runs of the same null law\nare pooled (6,000 replications).',c(0,.12))
saveplot(p,'confirmation_null',7.5,6.6,null)
alts<-s[depletion>0];stopifnot(uniqueN(alts$cell_id)==162,nrow(alts)==810)
for(r in c(1,6)) for(rho in c(.5,.9,.99)) {x<-decorate(alts[ratio==r & copula_treated==rho]); stopifnot(uniqueN(x$cell_id)==27,nrow(x)==135);p<-rateplot(x,facet_grid(intensity_label~mechanism_label),methods,'Pointwise 95% Wilson intervals; 2,000 replications per setting.\nThe mean test has a true null under all alternatives.'); saveplot(p,sprintf('confirmation_power_m%d_r%03d',r,round(rho*100)),8,6.6,x)}
x<-copy(pair[ratio==6 & depletion==.5 & method %in% c('cdf','qte','cdf_l2') & reference=='proposed'])
stopifnot(nrow(x)==81,all(x$complete_pairs==2000),all(x$complete_cell),all(x$difference_lower<=x$rejection_difference & x$rejection_difference<=x$difference_upper))
x[,`:=`(estimate= -rejection_difference,lower= -difference_upper,upper= -difference_lower)];x<-decorate(x)
p<-ggplot(x,aes(n,estimate,colour=method,shape=method,linetype=method,group=method))+geom_hline(yintercept=0,colour='#444444',linetype='longdash',linewidth=.35)+geom_line(linewidth=.5)+geom_errorbar(aes(ymin=lower,ymax=upper),width=.025,linewidth=.35)+geom_point(size=1.7)+facet_grid(rho_label~mechanism_label)+common()+scales(c('cdf','qte','cdf_l2'))+labs(y='Proposed minus comparison rejection frequency')
saveplot(p,'confirmation_paired',8,6.6,x)
