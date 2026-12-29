# From research/R   Rscript verification/rna/check_62u.R
source("verification/rna/integrated_checks.R")
name <- "coverage_sensitivity.tsv"
key <- c("mature","mode","model","suffix","screen_batch","held_sex","held_batch","profiles")
observed <- read62("coverage_sensitivity_handoff.tsv")
checks <- list(integrated_table(name,key,observed),
               integrated_table(name,key,observed,raw=FALSE),
               compare_sheet(read62(name),observed,"full precision versus historical handoff",key,
                    atol=1e-9,rtol=1e-9,signed=c("observed","span","excess")))
write_checks(do.call(rbind,checks),file.path(products,"62u.tsv"))
