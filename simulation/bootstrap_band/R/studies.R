# Study definitions: designs, exact panel replay and bootstrap streams.
# Requires package_root. Frozen code is sourced into separate environments, so
# the confirmation generator and the reviewer-2 generator never overwrite each
# other. The bootstrap and QTE code (global) use the frozen test functions.

boot_master_seed <- 50361215L

# Global frozen functions: proposed_transport, comparison_quantile_type1,
# comparison_mc_result, proposed_build_gram, generate_panel (confirmation).
for (boot_file in c("frozen_proposed_test.R","frozen_comparators.R","frozen_dgp.R",
                    "bootstrap_band.R"))
  source(file.path(package_root,"R",boot_file))
rm(boot_file)

# The reviewer-2 population redefines make_population and generate_panel; keep
# it in its own environment, exactly as its package loaded it after frozen_dgp.R.
reviewer2_env <- new.env(parent=globalenv())
sys.source(file.path(package_root,"R","frozen_dgp.R"),envir=reviewer2_env)
sys.source(file.path(package_root,"R","frozen_followup_population.R"),envir=reviewer2_env)

# Study registry. offset places each study's cells in a disjoint block of
# bootstrap streams: confirmation cells 1-216, reviewer-2 cells 217-248
# (all 32 planned cells), Study B cells 249-392 (all 144 cells of Study B).
boot_studies <- function() list(
  confirm=list(label="216-cell confirmation study (master seed 30361115)",
               seeds="confirm_generator_seeds.rds",original="original_confirm.csv.gz",
               offset=0L,dgp="confirm"),
  r2=list(label="reviewer-2 additive/nonlinear transport study (master seed 40361116)",
          seeds="r2_generator_seeds.rds",original="original_r2.csv.gz",
          offset=216L,dgp="reviewer2"),
  rho999=list(label="revision Study B, rho = 0.999 cells (master seed 50361120)",
              seeds="rho999_generator_seeds.rds",original="original_rho999.csv.gz",
              offset=248L,dgp="confirm"))

# Loads the design restricted to cells with recorded original results.
boot_load_study <- function(study) {
  info <- boot_studies()[[study]]
  if (is.null(info)) stop("study must be confirm, r2 or rho999.")
  stored <- readRDS(file.path(package_root,"data",info$seeds))
  design <- stored$design
  full_design <- if (!is.null(stored$full_design)) stored$full_design else design
  if (study=="r2") design <- design[design$cell_id %in% stored$completed_cell_ids,]
  design$position <- match(design$cell_id,full_design$cell_id)
  rownames(design) <- NULL
  c(info,list(study=study,design=design,generator=stored$generator,
              master_seed=stored$master_seed))
}

boot_population <- function(study,cell) {
  if (study$dgp=="reviewer2") reviewer2_env$make_population(
    family=cell$family,rank_margin=cell$rank_margin,copula_control=cell$copula_control,
    copula_treated=cell$copula_treated,treated_law=cell$treated_law,
    mechanism=as.integer(cell$mechanism),map=cell$map) else
  make_population(family=cell$family,rank_margin=cell$rank_margin,
    copula_control=cell$copula_control,copula_treated=cell$copula_treated,
    treated_law=cell$treated_law,mechanism=as.integer(cell$mechanism))
}

# Exact replay: restore the recorded generator substream, then generate.
boot_panel <- function(study,cell,replication,population) {
  assign(".Random.seed",study$generator[[cell$cell_id]][replication,],envir=.GlobalEnv)
  if (study$dgp=="reviewer2")
    reviewer2_env$generate_panel(cell$n,cell$m,population,cell$alternative,cell$delta) else
    generate_panel(cell$n,cell$m,population,cell$alternative,cell$delta)
}

# Bootstrap streams: L'Ecuyer-CMRG, master 50361215. Global cell g uses stream
# g (the master stream advanced g-1 times); replication r uses substream r of
# that stream. Independent of core count, cell order and resumption.
boot_cell_streams <- function(global_index,replications) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(boot_master_seed)
  stream <- .Random.seed
  for (i in seq_len(global_index-1L)) stream <- parallel::nextRNGStream(stream)
  out <- matrix(0L,replications,7L)
  for (r in seq_len(replications)) {
    out[r,] <- stream
    stream <- parallel::nextRNGSubStream(stream)
  }
  out
}

boot_kernel_sigma <- function() c(.5,1,2,4)
boot_density_bandwidth <- function(cell) 1.5*cell$m^(-1/5)
