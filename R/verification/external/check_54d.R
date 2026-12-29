# Rscript verification/external/check_54d.R
source("verification/external/sequence_results.R")
check_results(paste0("tissue_",c("support","effects","observed","unsupported")),"54d","54_tissue/tables")
