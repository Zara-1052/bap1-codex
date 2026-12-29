# Rscript verification/external/check_53j.R
source("verification/external/sequence_results.R")
tags <- unlist(lapply(c("lab","sensitivity","match","selection"),function(stage)
           paste0(stage,c("_support","_effects","_pace","_unsupported"))))
check_results(c("within_correlations","variance_inflation",tags),"53j")
