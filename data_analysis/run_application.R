#!/usr/bin/env Rscript
script_arg<-grep('^--file=',commandArgs(),value=TRUE)
if(!length(script_arg))stop('Run with Rscript.')
script_path<-sub('^--file=','',script_arg[1])
if(!file.exists(script_path))script_path<-gsub('~+~',' ',script_path,fixed=TRUE)
root<-dirname(normalizePath(script_path,mustWork=TRUE))
results_dir<-file.path(root,'results');figures_dir<-file.path(root,'figures')
source(file.path(root,'R','paired_wages.R'))
source(file.path(root,'R','proposed_test.R'))
source(file.path(root,'R','original_reference_simulation.R'))
source(file.path(root,'min_wage_revised.R'))
start<-proc.time();prepared<-prepare_paired_wages(root)
control<-as.matrix(prepared$control[,c('wage_st','wage_st2')])
treated<-as.matrix(prepared$treated[,c('wage_st','wage_st2')])
storage.mode(control)<-'double';storage.mode(treated)<-'double'
write.csv(prepared$paired,file.path(results_dir,'complete_starting_wage_pairs.csv'),row.names=FALSE)
write.csv(prepared$all[,c('store_id','original_row','nj','co_owned','wage_st','wage_st2','complete_wage_pair')],
  file.path(results_dir,'restaurant_sample_audit.csv'),row.names=FALSE)
write.csv(prepared$source_comparison,file.path(results_dir,'public_source_comparison.csv'),row.names=FALSE)
write.csv(as.data.frame(table(ownership=ifelse(prepared$paired$co_owned==1,'company_owned','franchise_owned'),
  state=ifelse(prepared$paired$nj==1,'NJ','PA'))),file.path(results_dir,'ownership_by_state.csv'),row.names=FALSE)

# The primary bandwidth formula is fixed before outcomes are evaluated. Because
# 243=3^5, 1.5*243^(-1/5)=0.5 dollars per hour. Both additional values are reported.
spec<-data.frame(setting=c('primary','narrower_density','wider_density'),
  density_bandwidth=c(1.5*nrow(control)^(-1/5),.25,1),
  kernel_sigmas='0.5;1;2;4',seed=667L,normal_draws=100000L)
write.csv(spec,file.path(root,'fixed_specification.csv'),row.names=FALSE)
results<-list();summaries<-list()
for(i in seq_len(nrow(spec))) {
  z<-spec[i,];r<-compute_revised_wage_result(control,treated,z$density_bandwidth,
    seed=z$seed,Nsim=z$normal_draws)
  interval<-binom.test(sum(r$reference$S>=r$Q),length(r$reference$S))$conf.int
  summaries[[z$setting]]<-data.frame(setting=z$setting,density_bandwidth=z$density_bandwidth,
    control_n=nrow(control),treated_n=nrow(treated),Q=r$Q,
    fitted_reference_95_cutoff=r$reference$crit,
    fitted_reference_tail_probability=r$reference$pval,
    reference_MC_standard_error=r$reference$se_p,
    reference_MC_binomial95_lower=interval[1],reference_MC_binomial95_upper=interval[2],
    reference_decision=if(r$Q>=r$reference$crit)'reject_fitted_reference' else 'do_not_reject_fitted_reference',
    density_floor_fraction=mean(r$fit$fitted_density$floored),
    covariance_trace=r$spectrum$trace,treated_component_trace=r$fit$treated_trace,
    control_component_trace=r$fit$control_trace,
    reference_weight_multiplier=r$reference_weight_multiplier,
    reference_weight_sum=sum(r$reference_weights),positive_eigenvalues=length(r$reference_weights),
    seed=r$seed,normal_draws=r$Nsim,inference_status=r$inference_status)
  results[[z$setting]]<-r
  saveRDS(r,file.path(results_dir,paste0(z$setting,'_calculation.rds')))
  write.csv(data.frame(index=seq_along(r$reference_weights),
    covariance_eigenvalue=r$covariance_eigenvalues,Q_scale_reference_weight=r$reference_weights),
    file.path(results_dir,paste0(z$setting,'_eigenvalues.csv')),row.names=FALSE)
  write.csv(do.call(rbind,summaries),file.path(results_dir,'all_reference_results.csv'),row.names=FALSE)
  cat('\n',z$setting,'\n');print(summaries[[z$setting]],row.names=FALSE);flush.console()
}
write.csv(summaries$primary,file.path(results_dir,'primary_results.csv'),row.names=FALSE)
saveRDS(list(specification=spec,prepared=prepared,control=control,treated=treated,
  results=results,summary=do.call(rbind,summaries)),file.path(results_dir,'application_results.rds'))
writeLines(capture.output(sessionInfo()),file.path(results_dir,'session_info.txt'))
write.csv(data.frame(elapsed_seconds=unname((proc.time()-start)['elapsed'])),
  file.path(results_dir,'execution_time.csv'),row.names=FALSE)
