#!/usr/bin/env Rscript
# Verify saved numerical calculations; do not refit or redraw reference samples.
script_arg<-grep('^--file=',commandArgs(),value=TRUE)
if(!length(script_arg))stop('Run with Rscript.')
script_path<-sub('^--file=','',script_arg[1])
if(!file.exists(script_path))script_path<-gsub('~+~',' ',script_path,fixed=TRUE)
root<-dirname(normalizePath(script_path,mustWork=TRUE))
source(file.path(root,'R','paired_wages.R'))
source(file.path(root,'R','proposed_test.R'))
source(file.path(root,'min_wage_revised.R'))
saved<-readRDS(file.path(root,'results','application_results.rds'))
integrity<-read.csv(file.path(root,'provenance','file_integrity.csv'),stringsAsFactors=FALSE)
stopifnot(identical(unname(tools::md5sum(file.path(root,integrity$file))),integrity$md5))
p<-prepare_paired_wages(root)
stopifnot(identical(as.matrix(p$control[,c('wage_st','wage_st2')]),saved$control),
  identical(as.matrix(p$treated[,c('wage_st','wage_st2')]),saved$treated),
  nrow(saved$control)==243,nrow(saved$treated)==127,
  all(saved$specification$seed==667),all(saved$specification$normal_draws==100000),
  saved$specification$density_bandwidth[1]==.5,
  identical(sort(saved$specification$density_bandwidth),c(.25,.5,1)))
checks<-list()
for(nm in names(saved$results)) {
  r<-saved$results[[nm]];fit<-r$fit;n<-nrow(saved$treated);m<-nrow(saved$control)
  full<-eigen(fit$full_gram,symmetric=TRUE,only.values=TRUE)$values
  reduced<-eigen(fit$reduced_gram,symmetric=TRUE,only.values=TRUE)$values
  padded<-sort(c(reduced,rep(0,length(full)-length(reduced))),decreasing=TRUE)
  error<-max(abs(full-padded))
  stopifnot(error<1e-11,
    identical(reduced[reduced>0],r$covariance_eigenvalues),
    identical(r$reference_weights,(n+m)/m*r$covariance_eigenvalues),
    abs(r$Q-n*fit$mmd_squared)<1e-12,
    abs(fit$statistic*(n+m)/(2*m)-r$Q)<1e-12,
    abs(sum(r$covariance_eigenvalues)-fit$treated_trace-fit$control_trace)<1e-11,
    length(r$reference$S)==100000,
    identical(mean(r$reference$S>=r$Q),r$reference$pval),
    all(fit$fitted_density$value>=1/m),identical(r$kernel_sigmas,c(.5,1,2,4)))
  # The revised local map must equal the engine's map exactly, including at ties.
  local_map<-compute_theta_transport(saved$control[,1],saved$control[,2])$theta
  stopifnot(identical(local_map(saved$treated[,1]),fit$transported))
  # Independent generalized inverse of the empirical post distribution.
  probs<-proposed_ecdf_at(saved$control[,1],saved$treated[,1])
  inverse<-vapply(probs,function(u)min(saved$control[,2][ecdf(saved$control[,2])(saved$control[,2])>=u]),numeric(1))
  stopifnot(identical(unname(inverse),unname(fit$transported)))
  checks[[nm]]<-data.frame(setting=nm,full_reduced_spectrum_max_error=error,
    all_positive_eigenvalues_retained=TRUE,Q_scale_reference_weight_multiplier=(n+m)/m,
    original_normal_reference_draw_count=length(r$reference$S))
}
primary_map<-saved$results$primary$fit$transported
stopifnot(abs(min(primary_map)-5.05)<1e-5,abs(max(primary_map)-6.25)<1e-5,
  sum(p$paired$nj==1 & p$paired$wage_st2<5.05-1e-5)==1,
  p$paired$wage_st2[p$paired$store_id=='NJ_013']==5,
  p$paired$co_owned[p$paired$store_id=='NJ_013']==0)
order_check<-read.csv(file.path(root,'results','corrected_row_order_invariance.csv'))
quantiles<-read.csv(file.path(root,'results','company_observed_mapped_quantile_differences.csv'))
stopifnot(nrow(quantiles)==19,!anyDuplicated(quantiles$probability),
  identical(quantiles$probability,(1:19)/20))
stopifnot(nrow(order_check)==3,all(order_check$max_mapping_difference==0),
  all(order_check$mapping_values_changed==0))
write.csv(do.call(rbind,checks),file.path(root,'results','numerical_verification.csv'),row.names=FALSE)
writeLines(c('PASS: starting-wage response, original Stata floats and ownership groups retained.',
  'PASS: 243 franchise control pairs and 127 company pairs; fixed kernel, seed and density settings.',
  'PASS: revised integer-rank map equals the empirical generalized inverse.',
  'PASS: revised mapped values and statistic invariant to all three planned row orders.',
  'PASS: full and exact-QR covariance spectra agree, with all positive production eigenvalues retained.',
  'PASS: Q statistic and mixture weights use the same normalization.',
  'PASS: original normal-simulation draw count and tail arithmetic retained.',
  'These numerical checks do not establish continuous-reference applicability or a causal interpretation.'),
  file.path(root,'results','verification.txt'))
cat('Wage application data, map, covariance, normalization and saved-reference checks passed.\n')
