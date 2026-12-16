# Preserve the supplied response values and ownership groups exactly.
prepare_paired_wages<-function(root) {
  if(!requireNamespace('foreign',quietly=TRUE)) stop('The standard foreign package is required.')
  d<-foreign::read.dta(file.path(root,'data','m_wage.dta'))
  raw<-readLines(file.path(root,'data','author','public.dat'))
  official<-data.frame(nj=as.integer(substr(raw,9,9)),
    co_owned=as.integer(substr(raw,7,7)),
    wage_st=as.numeric(replace(substr(raw,44,48),trimws(substr(raw,44,48))=='.',NA)),
    wage_st2=as.numeric(replace(substr(raw,140,144),trimws(substr(raw,140,144))=='.',NA)))
  comparison<-do.call(rbind,lapply(names(official),function(v)data.frame(variable=v,
    missingness_matches=identical(is.na(d[[v]]),is.na(official[[v]])),
    maximum_absolute_difference=max(abs(d[[v]]-official[[v]]),na.rm=TRUE))))
  stopifnot(nrow(d)==410,all(comparison$missingness_matches),
    all(comparison$maximum_absolute_difference<1e-6))
  d$store_id<-paste(ifelse(d$nj==1,'NJ','PA'),sprintf('%03d',as.integer(substr(raw,1,3))),sep='_')
  d$original_row<-seq_len(nrow(d))
  d$complete_wage_pair<-complete.cases(d[,c('wage_st','wage_st2')])
  p<-d[d$complete_wage_pair,]
  control<-p[p$co_owned==0,];treated<-p[p$co_owned==1,]
  stopifnot(nrow(control)==243,nrow(treated)==127,!anyDuplicated(p$store_id))
  list(all=d,paired=p,control=control,treated=treated,source_comparison=comparison)
}
