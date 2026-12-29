# Rscript verification/external/check_53w.R
source("verification/external/sequence_results.R")
check_results(paste0("published_",c("support","effects","observed","unsupported")),"53w")
