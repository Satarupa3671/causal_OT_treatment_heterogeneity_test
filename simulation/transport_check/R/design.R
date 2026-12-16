# Fixed follow-up design. No outcome is selected using pilot power.
make_design <- function(profile=c("confirm","pilot","smoke")) {
  profile <- match.arg(profile)
  settings <- list(replications=2000L,gaussian_draws=4999L,null_draws=4999L,
    alpha=.05,master_seed=40361116L,chunk_size=20L)
  sizes <- c(300L,600L)
  if (profile=="pilot") {
    sizes <- 100L
    settings$replications <- 20L
    settings$gaussian_draws <- settings$null_draws <- 999L
    settings$master_seed <- 40361117L;settings$chunk_size <- 5L
  }
  if (profile=="smoke") {
    sizes <- 40L
    settings$replications <- 4L
    settings$gaussian_draws <- settings$null_draws <- 199L
    settings$master_seed <- 40361118L;settings$chunk_size <- 2L
  }
  rows <- list()
  for (map in c("additive","nonlinear")) for (n in sizes)
    for (ratio in c(1,6)) for (correlation in c(.9,.99)) for (intensity in c(0,.5)) {
      rows[[length(rows)+1L]] <- data.frame(family="shape",n=n,m=as.integer(n*ratio),
        ratio=ratio,alternative=if (intensity==0) "null" else "polynomial_shape",
        regime=if (intensity==0) "skewness_null" else "skewness_change",
        C=intensity,rate=0,delta=intensity,variant="fixed_reviewer2_check",
        rank_margin=.1,copula_control=correlation,copula_treated=correlation,
        kernel_multiplier=1,density_multiplier=1,study="reviewer2",
        treated_law="continuous",mechanism=3L,depletion=intensity,map=map,
        stringsAsFactors=FALSE)
    }
  design <- do.call(rbind,rows)
  design$cell_id <- sprintf("%s_%03d",profile,seq_len(nrow(design)))
  design <- design[,c("cell_id",setdiff(names(design),"cell_id"))]
  rownames(design) <- NULL
  list(profile=profile,design=design,settings=settings)
}
