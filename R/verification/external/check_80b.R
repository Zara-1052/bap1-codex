# Rscript verification/external/check_80b.R
# All fields must agree exactly, including row order, mask order,
# interval IDs and overlap multiplicities.
source("verification/core/compare.R")
source("80_discordance/intervals.R")
source("shared/formats.R")
reference <- "../investigations/discordance/results"
regions <- region_key()
old <- read_parquet(file.path(reference,"regions.parquet"))
checks <- list(compare_tables(regions,old,"regions"),
               compare_tables(region_exclusions(),file.path(reference,"mask.tsv.gz"),"mask"))
save_comparison(do.call(rbind,checks),"verification/external/80b.tsv")
