# Base-R figures (no ggplot2 or data.table needed), mirroring the confirmation
# figures of the paper with the new competitors added. Every figure is written
# as PDF and PNG together with the CSV of the plotted values.

revision_method_style <- function() {
  data.frame(method=c("proposed","cdf","qte","cdf_l2","did","omit_control","energy","cvm_obs","cvm_normal","laplace"),
    label=c("Proposed (Gaussian kernel)","Distribution maximum","Quantile maximum","Integrated distribution (grid)",
            "Mean contrast","Omitted-map diagnostic","Energy distance","CvM, weight dF_obs (classical)",
            "CvM, weight N(3,1)","Laplace kernel"),
    colour=c("#0072B2","#D55E00","#009E73","#CC79A7","#666666","#999999","#E69F00","#56B4E9","#882255","#000000"),
    pch=c(16,17,15,18,4,3,1,2,0,8),lty=c(1,2,4,6,3,3,5,2,4,1),stringsAsFactors=FALSE)
}

revision_save_plot <- function(draw,file_stem,width,height,data=NULL) {
  dir.create(dirname(file_stem),recursive=TRUE,showWarnings=FALSE)
  if (!is.null(data)) utils::write.csv(data,paste0(file_stem,".csv"),row.names=FALSE)
  grDevices::pdf(paste0(file_stem,".pdf"),width=width,height=height,useDingbats=FALSE)
  tryCatch(draw(),finally=grDevices::dev.off())
  grDevices::png(paste0(file_stem,".png"),width=round(width*160),height=round(height*160),res=160)
  tryCatch(draw(),finally=grDevices::dev.off())
  invisible(file_stem)
}

# Grid of panels: rows x columns, x = treated sample size on a log scale.
revision_rate_grid <- function(data,row_var,col_var,row_labels,col_labels,methods,
                               y="rejection_rate",lower="wilson_lower",upper="wilson_upper",
                               x="n",ylim=c(0,1),hline=.05,ylab="Rejection probability",
                               xlab="Treated sample size n (log scale)",main="",note="",
                               legend_methods=methods,style=revision_method_style(),xlog=TRUE) {
  rows <- names(row_labels); cols <- names(col_labels)
  function() {
    nr <- length(rows); nc <- length(cols)
    graphics::layout(rbind(matrix(seq_len(nr*nc),nr,nc,byrow=TRUE),nr*nc+1L),heights=c(rep(1,nr),.55))
    graphics::par(mar=c(3.2,3.6,1.9,.6),oma=c(0,0,if (nzchar(main)) 2 else 0,0),mgp=c(2,.6,0))
    xs <- sort(unique(data[[x]])); off <- if (length(methods)>1) seq(-.045,.045,length.out=length(methods)) else 0
    for (r in rows) for (cc in cols) {
      part <- data[as.character(data[[row_var]])==r&as.character(data[[col_var]])==cc,,drop=FALSE]
      graphics::plot(NA,xlim=if (xlog) range(xs)*c(.85,1.15) else range(xs)+c(-.05,.05)*diff(range(xs)),
        ylim=ylim,log=if (xlog) "x" else "",xaxt="n",xlab=xlab,ylab=ylab,cex.lab=.8,cex.axis=.75)
      graphics::axis(1,at=xs,labels=xs,cex.axis=.75)
      graphics::title(main=paste(row_labels[[r]],col_labels[[cc]],sep=" | "),cex.main=.78,font.main=1)
      graphics::abline(h=pretty(ylim),col="#EEEEEE")
      if (!is.null(hline)) graphics::abline(h=hline,col="#888888",lty=2)
      for (k in seq_along(methods)) {
        st <- style[style$method==methods[k],]
        q <- part[part$method==methods[k],,drop=FALSE]
        q <- q[order(q[[x]]),,drop=FALSE]
        if (!nrow(q)) next
        xx <- if (xlog) q[[x]]*exp(off[k]) else q[[x]]+off[k]*diff(range(xs))
        ok <- is.finite(q[[y]])
        graphics::lines(xx[ok],q[[y]][ok],col=st$colour,lty=st$lty,lwd=1.1)
        okb <- ok&is.finite(q[[lower]])&is.finite(q[[upper]])&(q[[upper]]-q[[lower]])>1e-9
        if (any(okb)) graphics::arrows(xx[okb],q[[lower]][okb],xx[okb],q[[upper]][okb],angle=90,code=3,
                                       length=.02,col=st$colour,lwd=.8)
        graphics::points(xx[ok],q[[y]][ok],col=st$colour,pch=st$pch,cex=.8)
      }
    }
    if (nzchar(main)) graphics::mtext(main,outer=TRUE,cex=.9,font=2)
    graphics::par(mar=c(0,0,0,0)); graphics::plot.new()
    st <- style[match(legend_methods,style$method),]
    graphics::legend("center",legend=st$label,col=st$colour,pch=st$pch,lty=st$lty,ncol=min(4,length(legend_methods)),
                     bty="n",cex=.78)
    if (nzchar(note)) graphics::mtext(note,side=1,line=-1.1,cex=.62)
  }
}

revision_mechanism_labels <- c(`2`="Dispersion (degree 2)",`3`="Skewness (degree 3)",`4`="Fourth moment (degree 4)")

# Figures for Studies A and B from the summary and paired-difference tables.
make_revision_figures_AB <- function(summary,paired,outdir,study) {
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  rhos <- sort(unique(summary$copula_treated))
  rho_labels <- stats::setNames(sprintf("rho = %s",rhos),rhos)
  mech_labels <- revision_mechanism_labels[as.character(sort(unique(summary$mechanism)))]
  dist_methods <- c("proposed","cdf","qte","cdf_l2","energy","cvm_obs","cvm_normal","laplace")
  new_methods <- c("proposed","cdf_l2","energy","cvm_obs","cvm_normal","laplace")
  s <- summary[summary$available&summary$complete_cell,,drop=FALSE]
  files <- character()
  # 1. Main power: m = 6n, t = 0.5 (Figure 2 of the paper with all competitors).
  main <- s[s$ratio==6&abs(s$depletion-.5)<1e-12&s$method %in% dist_methods,]
  if (nrow(main)) files <- c(files,revision_save_plot(revision_rate_grid(main,"copula_treated","mechanism",
    rho_labels,mech_labels,dist_methods,main=sprintf("Study %s: rejection frequencies at t = 0.5, m = 6n",study),
    note="Bars: pointwise 95% Wilson intervals; 2,000 replications per setting."),
    file.path(outdir,paste0(study,"_main_power_all_methods")),9.5,2.4*length(rho_labels)+1,main))
  if (nrow(main)) files <- c(files,revision_save_plot(revision_rate_grid(main,"copula_treated","mechanism",
    rho_labels,mech_labels,new_methods,main=sprintf("Study %s: proposed test and whole-line competitors (t = 0.5, m = 6n)",study),
    note="Bars: pointwise 95% Wilson intervals."),
    file.path(outdir,paste0(study,"_main_power_new_competitors")),9.5,2.4*length(rho_labels)+1,
    main[main$method %in% new_methods,]))
  # 2. Null rates pooled over the three mechanism-labelled runs of the same null law.
  nul <- s[s$depletion==0,]
  if (nrow(nul)) {
    key <- interaction(nul$n,nul$ratio,nul$copula_treated,nul$method,drop=TRUE)
    pooled <- do.call(rbind,lapply(split(nul,key),function(d) {
      k <- sum(d$rejections); N <- sum(d$planned); w <- simulation_wilson(k,N)
      data.frame(n=d$n[1],ratio=d$ratio[1],copula_treated=d$copula_treated[1],method=d$method[1],
        cells=nrow(d),rejections=k,replications=N,rejection_rate=k/N,wilson_lower=w[[1]],wilson_upper=w[[2]])
    }))
    ratio_labels <- stats::setNames(paste0("m = ",sort(unique(pooled$ratio)),"n"),sort(unique(pooled$ratio)))
    allm <- c(dist_methods,"did")
    files <- c(files,revision_save_plot(revision_rate_grid(pooled,"copula_treated","ratio",rho_labels,ratio_labels,
      allm,ylim=c(0,max(.12,max(pooled$wilson_upper,na.rm=TRUE)+.01)),ylab="Null rejection probability",
      main=sprintf("Study %s: null rejection, mechanisms pooled",study),
      note="Pointwise 95% Wilson intervals; the three mechanism-labelled null runs share the same law and are pooled."),
      file.path(outdir,paste0(study,"_null_pooled")),8,2.3*length(rho_labels)+1,pooled))
  }
  # 3. Power by intensity for every (ratio, rho).
  alt <- s[s$depletion>0,]
  for (r in sort(unique(alt$ratio))) for (rho in rhos) {
    x <- alt[alt$ratio==r&alt$copula_treated==rho&alt$method %in% c(dist_methods,"did"),]
    if (!nrow(x)) next
    tl <- stats::setNames(sprintf("t = %.2f",sort(unique(x$depletion))),sort(unique(x$depletion)))
    files <- c(files,revision_save_plot(revision_rate_grid(x,"depletion","mechanism",tl,mech_labels,
      c(dist_methods,"did"),main=sprintf("Study %s: m = %gn, latent correlation %s",study,r,rho),
      note="Pointwise 95% Wilson intervals; the mean contrast tests a true mean null under every alternative."),
      file.path(outdir,sprintf("%s_power_m%g_rho%s",study,r,gsub("\\.","",format(rho)))),9.5,7.5,x))
  }
  # 4. Paired differences proposed minus comparison at t = 0.5, m = 6n.
  if (!is.null(paired)&&nrow(paired)) {
    p <- paired[paired$ratio==6&abs(paired$depletion-.5)<1e-12&paired$method %in% setdiff(dist_methods,"proposed")&
                paired$complete_cell,]
    if (nrow(p)) {
      p$estimate <- -p$rejection_difference; p$lower <- -p$difference_upper; p$upper <- -p$difference_lower
      files <- c(files,revision_save_plot(revision_rate_grid(p,"copula_treated","mechanism",rho_labels,mech_labels,
        setdiff(dist_methods,"proposed"),y="estimate",lower="lower",upper="upper",
        ylim=range(c(-.2,p$lower,p$upper),na.rm=TRUE),hline=0,ylab="Proposed minus comparison",
        main=sprintf("Study %s: paired rejection differences (t = 0.5, m = 6n)",study),
        note="Pointwise paired 95% Monte Carlo intervals on the same 2,000 panels."),
        file.path(outdir,paste0(study,"_paired_differences")),9.5,2.4*length(rho_labels)+1,p))
    }
  }
  # 5. Skewness across intensities, m = 6n, strongest pairing in the design.
  rmax <- max(rhos)
  sk <- s[s$mechanism==3&s$ratio==6&s$copula_treated==rmax&s$method %in% dist_methods,]
  if (nrow(sk)) {
    nl <- stats::setNames(paste0("n = ",sort(unique(sk$n))),sort(unique(sk$n)))
    sk$one <- "all"
    files <- c(files,revision_save_plot(revision_rate_grid(sk,"one","n",c(all="Skewness, m = 6n"),nl,dist_methods,
      x="depletion",xlog=FALSE,xlab="Intensity t",main=sprintf("Study %s: skewness across intensities, rho = %s",study,rmax),
      note="Pointwise 95% Wilson intervals."),file.path(outdir,paste0(study,"_skewness_intensity")),9.5,3.6,sk))
  }
  utils::write.csv(data.frame(file=basename(files)),file.path(outdir,"figure_index.csv"),row.names=FALSE)
  invisible(files)
}

# Figures for Study C: coverage by n, per t, for each rho x ratio and mechanism.
make_revision_figures_C <- function(coverage,outdir) {
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  style <- data.frame(method=c("t0","t0.25","t0.5","t0.75"),label=c("t = 0","t = 0.25","t = 0.5","t = 0.75"),
    colour=c("#333333","#0072B2","#D55E00","#009E73"),pch=c(16,17,15,18),lty=c(1,2,4,6),stringsAsFactors=FALSE)
  coverage$method <- paste0("t",coverage$depletion)
  coverage$setting <- paste0("rho = ",coverage$copula_treated,", m = ",coverage$ratio,"n")
  settings <- unique(coverage$setting)
  mech_labels <- revision_mechanism_labels[as.character(sort(unique(coverage$mechanism)))]
  files <- character()
  for (measure in c("reported_covers","wald_covers","triangle_covers","band_covers","band_excludes_zero","reject")) {
    d <- coverage[coverage$measure==measure,]
    if (!nrow(d)) next
    lab <- c(reported_covers="Coverage of the reported interval for T^(1/2)",
      wald_covers="Coverage of the Wald interval for T^(1/2)",triangle_covers="Coverage of the triangle interval (Prop. S.5.19(ii))",
      band_covers="Simultaneous coverage of the witness band",band_excludes_zero="Band excludes zero somewhere",
      reject="Rejection frequency of the test")[[measure]]
    hl <- if (measure %in% c("band_excludes_zero","reject")) .05 else .95
    files <- c(files,revision_save_plot(revision_rate_grid(d,"setting","mechanism",stats::setNames(settings,settings),
      mech_labels,style$method,y="rate",ylim=c(0,1),hline=hl,ylab="Frequency",main=paste("Study C:",lab),
      note="Pointwise 95% Wilson intervals; dashed line: nominal level.",style=style),
      file.path(outdir,paste0("C_",measure)),9.5,2.3*length(settings)+1,d))
  }
  utils::write.csv(data.frame(file=basename(files)),file.path(outdir,"figure_index.csv"),row.names=FALSE)
  invisible(files)
}
