# From research/R in mariner_env   Rscript verification/rna/check_61u.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
files <- c("ratio_calibration.tsv.gz","ratio_synthetic.tsv.gz","ratio_calibration_counts.tsv")
checks <- lapply(files,check61,fitted=TRUE)
# Each historical synthetic assignment is saved. Verify labels and order
# independently from the reassignments checked against itertools in 61e.
archived <- read61("ratio_calibration.tsv.gz",archived61)
subsample <- unique(archived$permutation[archived$condition=="P14diff" & archived$shift==.05])
stopifnot(length(subsample)==80L)
labels <- as.matrix(read61("genotype_assignments.tsv")[bulk_names])
indices <- t(apply(labels,1,function(y)
  c(which(!y & batch=="March"),which(!y & batch=="July"),
    which(y & batch=="March"),which(y & batch=="July"))-1L))
colnames(indices) <- bulk_names
expected <- data.frame(permutation=0:399,selected=0:399 %in% subsample,indices)
checks$order <- check61("ratio_calibration_orders.tsv",expected=expected)
write_checks(do.call(rbind,checks),"verification/rna/61u.tsv")
