# Deterministic population descriptions for all prespecified mechanisms.
# Source R/dgp.R first. This function never reads simulation rejection rates.
describe_populations <- function(outputdir) {
  dir.create(outputdir,recursive=TRUE,showWarnings=FALSE)
  L <- qnorm(.9)
  labels <- c(`2`="Variance change",`3`="Skewness change",`4`="Fourth-moment change")
  depletions <- c(0,.25,.5,.75)
  colors <- c("#222222","#0072B2","#D55E00","#009E73")
  outcomes <- seq(3-L,3+L,length.out=1001L)
  probabilities <- seq(.001,.999,length.out=999L)
  densities <- quantiles <- moments <- list()
  for (degree in 2:4) for (t in depletions) {
    delta <- unname(c(`2`=4,`3`=1,`4`=6)[as.character(degree)]*t)
    densities[[length(densities)+1L]] <- data.frame(mechanism=degree,depletion=t,delta=delta,
      outcome=outcomes,density=polynomial_density((outcomes-3+L)/(2*L),delta,degree)/(2*L))
    untreated <- 3+L*(2*qbeta(probabilities,2,2)-1)
    observed <- 3+L*(2*polynomial_quantile(probabilities,delta,degree)-1)
    quantiles[[length(quantiles)+1L]] <- data.frame(mechanism=degree,depletion=t,delta=delta,
      probability=probabilities,untreated=untreated,observed=observed,effect=observed-untreated)
    moments[[length(moments)+1L]] <- data.frame(mechanism=degree,label=labels[as.character(degree)],
      depletion=t,delta=delta,mean=3,
      variance=L^2/5+if(degree==2) 2*delta*L^2/35 else 0,
      central_third=if(degree==3) 2*delta*L^3/105 else 0,
      central_fourth=3*L^4/35+if(degree==2) 4*delta*L^4/105 else
        if(degree==4) 8*delta*L^4/1155 else 0)
  }
  densities <- do.call(rbind,densities)
  quantiles <- do.call(rbind,quantiles)
  moments <- do.call(rbind,moments)
  write.csv(densities,file.path(outputdir,"population_densities.csv"),row.names=FALSE)
  write.csv(quantiles,file.path(outputdir,"population_quantile_effects.csv"),row.names=FALSE)
  write.csv(moments,file.path(outputdir,"population_moments.csv"),row.names=FALSE)
  draw <- function(kind) {
    par(mfrow=c(1,3),mar=c(4.2,4.3,3.2,1),oma=c(3.5,0,0,0))
    for (degree in 2:4) {
      d <- if(kind=="densities") densities[densities$mechanism==degree,] else
        quantiles[quantiles$mechanism==degree,]
      x <- if(kind=="densities") d$outcome else d$probability
      y <- if(kind=="densities") d$density else d$effect
      plot(NA,xlim=range(x),ylim=if(kind=="densities")c(0,max(y)*1.05) else range(y)*1.1,
        xlab=if(kind=="densities")"Post-treatment outcome" else "Population quantile",
        ylab=if(kind=="densities")"Density" else "Treatment quantile difference",
        main=labels[as.character(degree)],cex.main=1.05)
      for(i in seq_along(depletions)) {
        z <- d[d$depletion==depletions[i],]
        lines(if(kind=="densities")z$outcome else z$probability,
              if(kind=="densities")z$density else z$effect,
              col=colors[i],lty=i,lwd=2)
      }
      if(kind!="densities")abline(h=0,col="#888888",lty=3)
    }
    mtext("Density depletion: black = null; blue = 0.25; orange = 0.50; green = 0.75",outer=TRUE,side=1,line=1,cex=.9)
    mtext("All mechanisms preserve the mean; the skewness and fourth-moment mechanisms also preserve variance.",outer=TRUE,side=1,line=2.3,cex=.8)
  }
  for(kind in c("densities","effects")) {
    pdf(file.path(outputdir,paste0("population_",kind,".pdf")),width=12,height=4.8)
    tryCatch(draw(kind),finally=dev.off())
    png(file.path(outputdir,paste0("population_",kind,".png")),width=2100,height=840,res=175)
    tryCatch(draw(kind),finally=dev.off())
  }
  invisible(moments)
}
