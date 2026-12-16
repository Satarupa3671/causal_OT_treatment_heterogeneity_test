#!/usr/bin/env Rscript
# Compare power after choosing method-specific p-value thresholds from a separate
# set of simulated null panels. This is a simulation diagnostic, not a proposed
# data-analysis procedure. It does not resample observations or replications.
# Usage: Rscript compare_at_null_rate.R /path/to/confirm /path/to/output
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Supply the confirmation-results and output directories.")
input <- normalizePath(args[1],mustWork=TRUE)
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
alpha <- .05
methods <- c("proposed","cdf","qte","cdf_l2")
columns <- c("cell_id","replication","method","status","pvalue","reject",
             "n","m","ratio","copula_treated","mechanism","depletion")
# gzip is available on macOS and HiPerGator; shQuote protects paths with spaces.
d <- fread(cmd=paste("gzip -dc",shQuote(file.path(input,"raw.csv.gz"))),
           select=columns,showProgress=FALSE)
d <- d[method %in% methods]
stopifnot(all(d$status=="ok"),all(is.finite(d$pvalue)),
          all(d$pvalue>=0 & d$pvalue<=1),nrow(d)==216L*2000L*4L)
setnames(d,"copula_treated","correlation")
groups <- c("n","m","ratio","correlation","method")

# The three mechanisms have exactly the same marginal and joint laws when the
# intensity is zero, but use independent random-number streams in the frozen
# manifest. Use mechanism 2 null panels to choose the thresholds, then mechanisms
# 3 and 4 null panels solely to check the resulting rejection probabilities.
# Ties in the finite-reference p-values are never broken or randomized.
training <- d[depletion==0 & mechanism==2L]
cutoffs <- training[,{
  counts <- table(pvalue)
  allowed <- cumsum(as.integer(counts)) <= floor(alpha*.N)
  cutoff <- if (any(allowed)) max(as.numeric(names(counts)[allowed])) else 0
  list(pvalue_threshold=cutoff,training_panels=.N,
       training_rejection=mean(pvalue<=cutoff))
},by=groups]
stopifnot(all(cutoffs$training_panels==2000L),
          all(cutoffs$training_rejection<=alpha))
d <- merge(d,cutoffs[,c(groups,"pvalue_threshold"),with=FALSE],by=groups,
           all.x=TRUE,sort=FALSE)
stopifnot(!anyNA(d$pvalue_threshold))
d[,adjusted_reject:=pvalue<=pvalue_threshold]

# Wilson intervals quantify binomial simulation error conditional on the
# selected thresholds. They do not include threshold-estimation uncertainty.
wilson <- function(x,n) {
  z <- qnorm(.975); p <- x/n; den <- 1+z*z/n
  center <- (p+z*z/(2*n))/den
  half <- z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
  c(lower=center-half,upper=center+half)
}
heldout <- d[depletion==0 & mechanism %in% c(3L,4L),{
  interval <- wilson(sum(adjusted_reject),.N)
  list(panels=.N,nominal_rejection=mean(reject),
       adjusted_rejection=mean(adjusted_reject),
       lower=interval[1],upper=interval[2])
},by=c(groups,"pvalue_threshold")]
power <- d[depletion>0,{
  interval <- wilson(sum(adjusted_reject),.N)
  list(panels=.N,nominal_rejection=mean(reject),
       adjusted_rejection=mean(adjusted_reject),
       lower=interval[1],upper=interval[2])
},by=c("cell_id",groups,"mechanism","depletion","pvalue_threshold")]

# Compare each method on the same alternative panels, retaining within-panel
# pairing. These normal intervals describe the conditional Monte Carlo error
# of the difference, not uncertainty about a population treatment effect.
wide <- dcast(d[depletion>0],
  cell_id+replication+n+m+ratio+correlation+mechanism+depletion~method,
  value.var="adjusted_reject")
paired <- rbindlist(lapply(setdiff(methods,"proposed"),function(competitor) {
  wide[,{
    delta <- as.integer(proposed)-as.integer(get(competitor))
    estimate <- mean(delta); se <- sd(delta)/sqrt(.N)
    list(comparison=competitor,panels=.N,difference=estimate,
         standard_error=se,lower=estimate-qnorm(.975)*se,
         upper=estimate+qnorm(.975)*se)
  },by=c("cell_id","n","m","ratio","correlation","mechanism","depletion")]
}))
for (name in c("cutoffs","heldout","power","paired"))
  fwrite(get(name),file.path(out,paste0(name,".csv")))
writeLines(c(
  "Power comparison at thresholds chosen from independent null simulations",
  "Training: all 2000 mechanism-2 null panels per design setting and method.",
  "Check: 4000 independent mechanism-3/4 null panels with the same null law.",
  "Threshold: largest observed p-value rejecting at most 5% of training panels.",
  "No observations or simulation replications were resampled.",
  "All nonzero intensities and all design settings are reported in power.csv.",
  "Intervals are conditional on the fitted thresholds; they omit uncertainty in",
  "estimating those thresholds. This is an explanatory simulation diagnostic,",
  "not a new feasible test for observed data.",
  paste("Source:",file.path(input,"raw.csv.gz")),
  paste("R:",R.version.string)),file.path(out,"README.txt"))
print(heldout[ratio==6 & correlation==.99 & n %in% c(300L,600L)])
print(power[ratio==6 & correlation==.99 & mechanism==3 & depletion==.5 &
              n %in% c(300L,600L)])
print(paired[ratio==6 & correlation==.99 & mechanism==3 & depletion==.5 &
               n %in% c(300L,600L)])
