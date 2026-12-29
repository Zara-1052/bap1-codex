# Rscript verification/external/check_68nd0809.R
# Only the two derived control ratios and percentages require
# floating precision. Count records and source labels are exact.
source("verification/external/nano_compare.R")
source("68_pairs/direct_pairs.R")
ev <- list(
  compare_nano(pair_tables,"wga_controls.tsv",c("standard","gc_upper"),
     c("M_per_100","H_per_100","modified_per_100","H_per_100_modified"),1e-12),
  compare_nano(pair_tables,"calibration_splits.tsv",c("kind","quantity","sample","split"),"value",1e-9,5.1e-10),
  compare_nano(pair_tables,"calibration_bounds.tsv",c("kind","quantity"),interval_fields,1e-9,5.1e-10))
s <- read_tsv(file.path(pair_tables,"calibration_simulation.tsv"))
stopifnot(nrow(s)==100L,max(s[3:5])<1e-12,any(grepl("100 synthetic confusion matrices passed",
  readLines("../investigations/nanopore/logs/calibration_bounds.log"),fixed=TRUE)))
save_comparison(do.call(rbind,ev),"verification/external/68nd0809.tsv")
