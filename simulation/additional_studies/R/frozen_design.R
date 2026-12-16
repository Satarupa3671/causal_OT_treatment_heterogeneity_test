# Fresh mechanism study, specified before its exploratory run.
# Every method receives the same panel. All candidates, including the moderate
# pairing boundary, remain in the output. These experiments investigate a
# stated mechanism; they are not a representative benchmark of all alternatives.
# No scenario, effect, bandwidth or comparator is selected by observed power.
# rho=.99 is a secondary near-stability check added from the variance-order
# calculation before any rejection-rate pilot; its own null results are required.
#
# P2: mean-preserving variance change.
# P3: mean/variance-preserving skewness change.
# P4: first-three-moment-preserving fourth-moment change.
# Density = baseline density * (1 + delta * Pk).
# Depletion t bounds every density below by (1-t) times baseline; it does NOT
# make different alternatives equally separated in any statistical distance.

make_design <- function(profile = c("confirm", "explore", "smoke")) {
  profile <- match.arg(profile)
  settings <- list(replications=2000L,gaussian_draws=4999L,null_draws=4999L,
                   alpha=.05,master_seed=30361115L,chunk_size=20L)
  sizes <- c(100L,300L,600L)
  ratios <- c(1,6)
  correlations <- c(.5,.9,.99)
  depletions <- c(0,.25,.5,.75)
  if (profile == "explore") {
    sizes <- 300L
    settings$replications <- 100L
    settings$gaussian_draws <- settings$null_draws <- 999L
    settings$master_seed <- 30361116L
    settings$chunk_size <- 10L
  } else if (profile == "smoke") {
    sizes <- 40L; ratios <- 2; correlations <- .9; depletions <- c(0,.75)
    settings$replications <- 4L
    settings$gaussian_draws <- settings$null_draws <- 199L
    settings$master_seed <- 30361117L
    settings$chunk_size <- 2L
  }
  rows <- list()
  labels <- c(`2`="variance",`3`="skewness",`4`="fourth_moment")
  for (mechanism in 2:4) for (n in sizes) for (ratio in ratios)
    for (correlation in correlations) for (depletion in depletions) {
      delta <- c(`2`=4,`3`=1,`4`=6)[as.character(mechanism)] * depletion
      rows[[length(rows)+1L]] <- data.frame(family="shape",n=n,m=as.integer(n*ratio),
        ratio=ratio,alternative=if (depletion==0) "null" else "polynomial_shape",
        regime=paste0(labels[as.character(mechanism)],if(depletion==0) "_null" else "_change"),
        C=unname(delta),rate=0,delta=unname(delta),
        variant=if (correlation==.99) "very_stable_secondary_check" else
          if (correlation==.9) "stable_repeated_outcomes" else "moderate_pairing",
        rank_margin=.1,copula_control=correlation,copula_treated=correlation,
        kernel_multiplier=1,density_multiplier=1,study="mechanism",treated_law="continuous",
        mechanism=as.integer(mechanism),depletion=depletion,stringsAsFactors=FALSE)
    }
  design <- do.call(rbind,rows)
  design$cell_id <- sprintf("%s_%03d",profile,seq_len(nrow(design)))
  design <- design[,c("cell_id",setdiff(names(design),"cell_id"))]
  rownames(design) <- NULL
  list(profile=profile,design=design,settings=settings)
}
