# Fixed designs of the revision studies. No setting is selected from power.
#
# Master seeds (L'Ecuyer-CMRG; every seed differs from all earlier studies:
# confirmation 30361115, its exploration 30361116, its smoke 30361117,
# reviewer-2 checks 40361116-40361118):
#   Study A  confirmation design   30361115 (the stored study's own seed: the data
#            and existing methods reproduce the stored records; the new methods
#            use streams 217-432 of the same master, never used before)
#   Study B  paper 50361120, smoke 50361122, pilot 50361124
#   Study C  paper 50361121, smoke 50361123, pilot 50361125

revision_mechanism_rows <- function(prefix,mechanisms,sizes,ratios,correlations,
                                    depletions,variant_of,study) {
  rows <- list()
  labels <- c(`2`="variance",`3`="skewness",`4`="fourth_moment")
  for (mechanism in mechanisms) for (n in sizes) for (ratio in ratios)
    for (correlation in correlations) for (depletion in depletions) {
      delta <- c(`2`=4,`3`=1,`4`=6)[as.character(mechanism)]*depletion
      rows[[length(rows)+1L]] <- data.frame(family="shape",n=as.integer(n),
        m=as.integer(n*ratio),ratio=ratio,
        alternative=if (depletion==0) "null" else "polynomial_shape",
        regime=paste0(labels[as.character(mechanism)],if (depletion==0) "_null" else "_change"),
        C=unname(delta),rate=0,delta=unname(delta),variant=variant_of(correlation),
        rank_margin=.1,copula_control=correlation,copula_treated=correlation,
        kernel_multiplier=1,density_multiplier=1,study=study,treated_law="continuous",
        mechanism=as.integer(mechanism),depletion=depletion,stringsAsFactors=FALSE)
    }
  design <- do.call(rbind,rows)
  design$cell_id <- sprintf("%s_%03d",prefix,seq_len(nrow(design)))
  design <- design[,c("cell_id",setdiff(names(design),"cell_id"))]
  rownames(design) <- NULL
  design
}

# Study A: the frozen 216-cell confirmation design, byte-for-byte from
# frozen_design.R, with the frozen settings; two numerical settings of the
# new methods are added (they enter the run fingerprint).
revision_design_A <- function(profile=c("confirm","pilot","smoke")) {
  profile <- match.arg(profile)
  config <- frozen_env$make_design("confirm")
  config$settings$laplace_cells <- 400L
  config$settings$quadrature_nodes <- 2000L
  # Default cells for bounded runs (all on the confirm streams).
  config$default_cells <- NULL
  if (profile=="pilot") {
    config$settings$replications <- 6L; config$settings$chunk_size <- 2L
    config$default_cells <- sprintf("confirm_%03d",c(83,95,107,119,131,143,135))
  } else if (profile=="smoke") {
    config$settings$replications <- 3L; config$settings$chunk_size <- 1L
    config$settings$gaussian_draws <- config$settings$null_draws <- 199L
    config$default_cells <- sprintf("confirm_%03d",c(12,93,119,213))
  }
  config$profile <- profile
  config$study <- "A"
  config
}

revision_design_B <- function(profile=c("paper","pilot","smoke")) {
  profile <- match.arg(profile)
  settings <- list(replications=2000L,gaussian_draws=4999L,null_draws=4999L,
    alpha=.05,master_seed=50361120L,chunk_size=20L,laplace_cells=400L,quadrature_nodes=2000L)
  mechanisms <- 2:4; sizes <- c(100L,300L,600L); ratios <- c(1,6)
  correlations <- c(.995,.999); depletions <- c(0,.25,.5,.75)
  if (profile=="pilot") {
    mechanisms <- 3L; ratios <- 6; correlations <- .999; depletions <- c(0,.5)
    settings$replications <- 6L; settings$master_seed <- 50361124L; settings$chunk_size <- 2L
  } else if (profile=="smoke") {
    mechanisms <- 3L; sizes <- 40L; ratios <- 2; depletions <- c(0,.75)
    settings$replications <- 3L; settings$gaussian_draws <- settings$null_draws <- 199L
    settings$master_seed <- 50361122L; settings$chunk_size <- 1L
  }
  design <- revision_mechanism_rows(paste0("B_",profile),mechanisms,sizes,ratios,
    correlations,depletions,function(r) "stronger_pairing_revision","mechanism")
  list(profile=profile,design=design,settings=settings,study="B",default_cells=NULL)
}

revision_design_C <- function(profile=c("paper","pilot","smoke")) {
  profile <- match.arg(profile)
  settings <- list(replications=2000L,gaussian_draws=4999L,null_draws=4999L,
    band_draws=4999L,alpha=.05,master_seed=50361121L,chunk_size=20L,
    grid_points=201L,grid_margin=1,truth_nodes=200L)
  mechanisms <- c(3L,2L,4L); sizes <- c(100L,300L,600L); ratios <- c(6,1)
  correlations <- c(.9,.99); depletions <- c(0,.25,.5,.75)
  if (profile=="pilot") {
    mechanisms <- 3L; ratios <- 6; correlations <- .99; depletions <- .5
    settings$replications <- 6L; settings$master_seed <- 50361125L; settings$chunk_size <- 2L
  } else if (profile=="smoke") {
    mechanisms <- 3L; sizes <- 40L; correlations <- .9; depletions <- c(0,.75); ratios <- 6
    settings$replications <- 3L; settings$gaussian_draws <- settings$null_draws <- 199L
    settings$band_draws <- 199L; settings$master_seed <- 50361123L; settings$chunk_size <- 1L
  }
  design <- revision_mechanism_rows(paste0("C_",profile),mechanisms,sizes,ratios,
    correlations,depletions,function(r) paste0("coverage_rho_",r),"coverage")
  list(profile=profile,design=design,settings=settings,study="C",default_cells=NULL)
}

# Evaluation grid of Study C: 201 equally spaced points over the counterfactual
# support 3 +- L, L = qnorm(0.9), widened by 1 (twice the smallest kernel width)
# on each side: [0.718, 5.282].
revision_eval_grid <- function(settings,rank_margin=.1) {
  L <- stats::qnorm(1-rank_margin)
  seq(3-L-settings$grid_margin,3+L+settings$grid_margin,length.out=settings$grid_points)
}

revision_config <- function(study,profile) {
  switch(study,A=revision_design_A(profile),B=revision_design_B(profile),
         C=revision_design_C(profile),stop("study must be A, B or C."))
}
revision_profiles <- function(study) switch(study,A=c("confirm","pilot","smoke"),
  B=c("paper","pilot","smoke"),C=c("paper","pilot","smoke"))
