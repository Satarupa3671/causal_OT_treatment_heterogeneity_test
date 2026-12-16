# Source this file from a known package_root. No study starts on source.
if (!exists("package_root", inherits=FALSE)) stop("Set package_root before sourcing load.R.")
for (followup_source in c("frozen_proposed_test.R","frozen_comparators.R",
  "frozen_dgp.R","frozen_runner.R","followup_population.R",
  "followup_methods.R","design.R","followup_runner.R"))
  source(file.path(package_root,"R",followup_source))
