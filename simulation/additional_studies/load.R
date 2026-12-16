# Source from a known package_root with revision_study set to "A", "B" or "C".
# No study starts on source. Frozen files are byte-for-byte copies of
# Simulation/codes/mechanism_study_20261115/R/*.R (hashes checked in tests).
if (!exists("package_root",inherits=FALSE)) stop("Set package_root before sourcing load.R.")
if (!exists("revision_study",inherits=FALSE)||!revision_study %in% c("A","B","C"))
  stop("Set revision_study to A, B or C before sourcing load.R.")
revision_frozen_files <- c("frozen_proposed_test.R","frozen_comparators.R","frozen_dgp.R","frozen_runner.R")
# Global copies supply the frozen checkpoint/summary infrastructure.
for (revision_source in revision_frozen_files) source(file.path(package_root,"R",revision_source))
# An isolated copy keeps every frozen internal call bound to frozen definitions.
frozen_env <- new.env(parent=globalenv())
for (revision_source in c(revision_frozen_files,"frozen_design.R"))
  sys.source(file.path(package_root,"R",revision_source),envir=frozen_env)
for (revision_source in c("revision_df_family.R","revision_effect.R","revision_design.R",
  if (revision_study=="C") "revision_runner_C.R" else "revision_runner_AB.R"))
  source(file.path(package_root,"R",revision_source))
rm(revision_source)
