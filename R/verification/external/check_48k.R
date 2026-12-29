# Rscript verification/external/check_48k.R
# The historical window file reloaded the 12-digit codebook. Require
# exact eligibility, missingness and change directions, with 1e-13
# absolute on the 0–1 coded means. Record the full-precision sensitivity.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
root <- "48_nsd/tables"
observed <- readRDS(file.path(root,"windows.rds"))
reference <- read_parquet("../investigations/nsd_check/results/windows.parquet")
full <- readRDS(file.path(root,"windows_full_precision.rds"))
fields <- grep("^nc(wt|ko)_(?!paired)",names(reference),perl=TRUE,value=TRUE)
keys <- c("chrom","start")
stopifnot(length(fields)==18L,!anyDuplicated(observed[keys]),all(observed$chrom==reference$chrom),
          all(observed$start==reference$start))
direction <- function(x) sign(x$ncko_raw-x$ncwt_raw)
changes <- data.frame(observed[keys],old=direction(observed),full=direction(full),
  delta_old=observed$ncko_raw-observed$ncwt_raw,delta_full=full$ncko_raw-full$ncwt_raw)
print(table(changes$old,changes$full,useNA="ifany"))
write_precise(subset(changes,old!=full),"verification/external/48k_precision.tsv")
ev <- compare_tables(data.frame(observed,direction=direction(observed)),
                     data.frame(reference,direction=direction(reference)),"windows",keys,fields,1e-13)
save_comparison(ev,"verification/external/48k.tsv")
