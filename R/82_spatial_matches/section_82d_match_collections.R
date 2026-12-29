# 82_spatial_matches/section_82d_match_collections.R
# How sensitive is overlap to control choice, peak eligibility and concurrent signals?
# Unit: a peak with a weight under one date allocation, DNA half and model.
# Inputs: 80m responses, 81d masks and 82a–b designs. See 82c for a single fit.
# Outputs: 82_spatial_matches/fits/<mask>_<rule>/{checks,terms,w}.rds
# and 82_spatial_matches/fits/models.tsv
# Working directory: research/R
# Rscript 82_spatial_matches/section_82d_match_collections.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/fit_responses.R")
rotations <- read_rotations()
selection <- screen_calls()
ridge <- .003
folder <- Sys.getenv("BAP1_MATCH_OUT",match_fits)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 1. Apply each rule to the main set, distal peaks, full-interval
# alternative, stricter DNA support and regions containing one peak.
# Edit this table to repeat an individual comparison in isolation.
tests <- data.frame(mask=rep(supports,each=length(specifications)),
                    spec=rep(specifications,times=length(supports)))
print(tests)
print(rotations[1:3, ])
print(table(selection$group,selection$rank))

# 2. Keep the calibration and evaluation dates disjoint in all 24
# rotations. Two allocations of the DNA pools give 48 fits per model.
fit_population <- function(i) {
  test <- tests[i, ]
  cat("Beginning",test$mask,test$spec,"\n")
  fit_comparison(test$mask,test$spec,selection,rotations,folder,ridge)
}
results <- parallel::mclapply(seq_len(nrow(tests)),fit_population,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(tests$mask[bad[1]]," ",tests$spec[bad[1]]," ",results[[bad[1]]])
summary <- bind_rows(results)
print(summary)
write_precise(summary,file.path(folder,"models.tsv"))
cat(sum(summary$models),"weighted and unweighted comparisons saved in",folder,"\n")
