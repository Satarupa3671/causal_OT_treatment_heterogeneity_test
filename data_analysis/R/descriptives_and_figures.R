# Descriptive wage summaries retain the recorded units and all complete pairs.
# The figures preserve the original smoothed-density display convention.
wage_quantile_type1<-function(x,probs) {
  z<-length(x)*probs;near<-abs(z-round(z))<8*.Machine$double.eps*pmax(1,abs(z))
  z[near]<-round(z[near]);sort(x)[pmax(1,pmin(length(x),ceiling(z)))]
}

make_wage_descriptives<-function(saved,root) {
  out<-file.path(root,'results');p<-saved$prepared$paired
  r<-saved$results$primary;control<-saved$control;treated<-saved$treated
  mapped<-r$fit$transported
  groups<-list(franchise_before=control[,1],franchise_after=control[,2],
    company_before=treated[,1],company_after=treated[,2],mapped_company_baseline=mapped)
  tab<-do.call(rbind,lapply(names(groups),function(nm){
    x<-groups[[nm]];q<-wage_quantile_type1(x,c(.25,.5,.75))
    data.frame(distribution=nm,n=length(x),mean=mean(x),q25=q[1],median=q[2],q75=q[3],
      minimum=min(x),maximum=max(x),distinct_values=length(unique(x)),
      count_at_4_25=sum(abs(x-4.25)<1e-5),fraction_at_4_25=mean(abs(x-4.25)<1e-5),
      count_at_5_05=sum(abs(x-5.05)<1e-5),fraction_at_5_05=mean(abs(x-5.05)<1e-5))}))
  write.csv(tab,file.path(out,'wage_distribution_summary.csv'),row.names=FALSE)
  # Regenerate the exact manuscript table format from these computed summaries.
  labels<-c('Franchise-owned, before','Franchise-owned, after',
    'Company-owned, before','Company-owned, after','Mapped company-owned baseline')
  tex<-c('\\begin{tabular}{lrrrrr}','\\toprule',
    'Distribution & $N$ & Mean & $25\\%$ & Median & $75\\%$ \\\\',
    '\\midrule',vapply(seq_len(nrow(tab)),function(i)sprintf(
      '%s & %d & %.3f & %.3f & %.3f & %.3f \\\\',labels[i],tab$n[i],
      tab$mean[i],tab$q25[i],tab$median[i],tab$q75[i]),character(1)),
    '\\bottomrule','\\end{tabular}')
  writeLines(tex,file.path(out,'wage_summary_table.tex'))
  probs<-(1:19)/20
  qq<-data.frame(probability=probs,
    company_after=wage_quantile_type1(treated[,2],probs),
    mapped_company_baseline=wage_quantile_type1(mapped,probs))
  qq$observed_minus_mapped<-qq$company_after-qq$mapped_company_baseline
  write.csv(qq,file.path(out,'company_observed_mapped_quantile_differences.csv'),row.names=FALSE)
  knots<-sort(unique(c(treated[,2],mapped)))
  write.csv(data.frame(starting_wage=knots,observed_company_after=ecdf(treated[,2])(knots),
    mapped_company_baseline=ecdf(mapped)(knots)),file.path(out,'company_empirical_CDF_comparison.csv'),row.names=FALSE)
  write.csv(data.frame(store_id=saved$prepared$treated$store_id,before=treated[,1],after=treated[,2],
    mapped_baseline=mapped,franchise_baseline_rank=r$fit$control_ranks),
    file.path(out,'company_mapped_starting_wages.csv'),row.names=FALSE)
  ownership_state<-do.call(rbind,lapply(0:1,function(g)do.call(rbind,lapply(0:1,function(s){
    z<-p[p$co_owned==g&p$nj==s,]
    data.frame(ownership=if(g)'company_owned' else 'franchise_owned',state=if(s)'NJ' else 'PA',
      n=nrow(z),before_mean=mean(z$wage_st),after_mean=mean(z$wage_st2),
      after_minimum=min(z$wage_st2),after_maximum=max(z$wage_st2),
      after_below_5_05=sum(z$wage_st2<5.05-1e-5),after_at_5_05=sum(abs(z$wage_st2-5.05)<1e-5))}))))
  write.csv(ownership_state,file.path(out,'ownership_state_wage_summary.csv'),row.names=FALSE)
  flow<-do.call(rbind,lapply(0:1,function(g){
    z<-saved$prepared$all[saved$prepared$all$co_owned==g,]
    data.frame(ownership=if(g)'company_owned' else 'franchise_owned',original=nrow(z),
      before_missing=sum(is.na(z$wage_st)),after_missing=sum(is.na(z$wage_st2)),
      both_missing=sum(is.na(z$wage_st)&is.na(z$wage_st2)),complete_pairs=sum(z$complete_wage_pair))}))
  write.csv(flow,file.path(out,'wage_sample_flow_by_ownership.csv'),row.names=FALSE)
  # Ties no longer allow individual source-row barycenters to define different
  # answers. These three fixed orders keep every before/after restaurant pair.
  orders<-list(original=seq_len(nrow(control)),reverse=rev(seq_len(nrow(control))),
    sorted_store_id=order(saved$prepared$control$store_id))
  check<-do.call(rbind,lapply(names(orders),function(nm){
    c<-control[orders[[nm]],,drop=FALSE];tx<-proposed_transport(c,treated[,1])
    K<-proposed_gaussian(tx,tx,c(.5,1,2,4))-proposed_gaussian(tx,treated[,2],c(.5,1,2,4))-
      proposed_gaussian(treated[,2],tx,c(.5,1,2,4))+proposed_gaussian(treated[,2],treated[,2],c(.5,1,2,4))
    data.frame(control_order=nm,Q=nrow(treated)*mean(K),
      max_mapping_difference=max(abs(tx-mapped)),mapping_values_changed=sum(tx!=mapped))}))
  stopifnot(all(check$max_mapping_difference==0),all(abs(check$Q-r$Q)<1e-12))
  write.csv(check,file.path(out,'corrected_row_order_invariance.csv'),row.names=FALSE)
  invisible(tab)
}

# Keep the original two density illustrations and ggplot theme. The inputs are
# the already verified corrected fit; this routine does not re-estimate the test.
make_original_style_wage_plots<-function(saved,root) {
  if(!requireNamespace('ggplot2',quietly=TRUE))
    stop('Install ggplot2 to reproduce the original illustration style.')
  library(ggplot2)
  r<-saved$results$primary
  dens<-density(r$reference$S)
  df<-data.frame(q=dens$x,density=dens$y)
  p_null<-ggplot(df,aes(q,density))+
    geom_line(linewidth=1)+
    geom_vline(xintercept=r$reference$crit,linetype='dashed',color='red',linewidth=1)+
    geom_vline(xintercept=r$Q,linetype='dotted',color='blue',linewidth=1)+
    theme_minimal(base_size=24)+
    labs(title='Fitted reference distribution',x='Statistic',y='Density')+
    theme(plot.title=element_text(size=24))+
    annotate('text',x=r$reference$crit,y=max(df$density)*.90,
      label=sprintf('95%% = %.3f',r$reference$crit),color='red',
      angle=90,vjust=-.4,hjust=1,size=8)+
    annotate('text',x=r$Q,y=max(df$density)*.80,
      label=sprintf('Q = %.3f',r$Q),color='blue',
      angle=90,vjust=-.4,hjust=1,size=8)
  # Retain the original density() defaults, including the full smoothed tails.
  # Wage values, the empirical map, and the density bandwidths are unchanged.
  d1<-density(r$fit$transported);d2<-density(saved$treated[,2])
  df_sep<-rbind(data.frame(x=d1$x,y=d1$y,who='Mapped baseline'),
    data.frame(x=d2$x,y=d2$y,who='Observed after'))
  p_sep<-ggplot(df_sep,aes(x,y,color=who))+
    geom_line(linewidth=1)+theme_minimal(base_size=24)+
    scale_color_manual(values=c('Mapped baseline'='#F8766D','Observed after'='#00BFC4'))+
    labs(title='Starting-wage distributions',x='Starting hourly wage ($)',y='Density',color=NULL)+
    theme(legend.position='top',legend.text=element_text(size=21),
      plot.title=element_text(size=24))
  for(ext in c('pdf','png')) {
    ggsave(file.path(root,'figures',paste0('min_wage_null_dist.',ext)),
      plot=p_null,width=8,height=7,dpi=180,bg='white')
    ggsave(file.path(root,'figures',paste0('min_wage_separation.',ext)),
      plot=p_sep,width=8,height=7,dpi=180,bg='white')
  }
  invisible(list(reference=p_null,wages=p_sep))
}
