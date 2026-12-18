#!/usr/bin/env Rscript
# Interval for the discrepancy and simultaneous band for the witness function
# (Section 3.7) on the starting-wage data of Section 5, primary specification.
script_arg<-grep('^--file=',commandArgs(),value=TRUE)
script_path<-sub('^--file=','',script_arg[1])
if(!file.exists(script_path))script_path<-gsub('~+~',' ',script_path,fixed=TRUE)
root<-dirname(normalizePath(script_path,mustWork=TRUE))
source(file.path(root,'R','paired_wages.R'));source(file.path(root,'R','proposed_test.R'))
source(file.path(root,'..','simulation','additional_studies','R','revision_effect.R'))
prepared<-prepare_paired_wages(root)
control<-as.matrix(prepared$control[,c('wage_st','wage_st2')]);treated<-as.matrix(prepared$treated[,c('wage_st','wage_st2')])
storage.mode(control)<-storage.mode(treated)<-'double'
sig<-c(.5,1,2,4);m<-nrow(control);n<-nrow(treated)
fit<-proposed_build_gram(control,treated,kernel_sigma=sig,density_bandwidth=1.5*m^(-1/5),representation='both')
set.seed(667);test<-revision_fitted_test(fit,null_draws=99999L)
grid<-seq(min(control,treated,fit$transported),max(control,treated,fit$transported),by=0.01)
set.seed(668);eff<-revision_effect_from_fit(fit,treated,sig,grid,test,band_draws=9999L)
out<-file.path(root,'results');dir.create(out,showWarnings=FALSE)
write.csv(data.frame(eff[c('V','sigma_hat','reported_lower','reported_upper','triangle_lower','triangle_upper',
  'band_critical','band_halfwidth','band_excludes_zero','band_pvalue','band_draws')],statistic=2*eff$omega*eff$V2),
  file.path(out,'effect_size_summary.csv'),row.names=FALSE)
write.csv(data.frame(wage=grid,witness=eff$witness,band_lower=eff$band_lower,band_upper=eff$band_upper),
  file.path(out,'effect_size_band.csv'),row.names=FALSE)
