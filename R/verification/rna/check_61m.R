# From research/R in mariner_env   Rscript verification/rna/check_61m.R
source("verification/rna/state_tables.R")
checks <- list(check61("postnatal_extra_states.tsv"),check61("postnatal_extra_profiles.tsv.gz"),
               check61("joint.tsv.gz",fitted=TRUE),check61("joint_weights.tsv.gz",fitted=TRUE),
               check61("joint_mature_limits.tsv.gz",fitted=TRUE))
write_checks(do.call(rbind,checks),"verification/rna/61m.tsv")
