# Rscript verification/external/check_68nm03.R
# Both pilot tables are unrounded. Bound near-zero terms by 1e-9
# percentage points for cross-products and small linear-system solves.
source("verification/core/compare.R")
source("68_amount/estimate_slopes.R")
root <- "../investigations/nanopore/results"
earlier <- "verification/external/iterations/68/projections"
pilot <- read_tsv(file.path(amount_tables,"pilot.tsv.gz"))
initial <- read_tsv("68_amount/historical/pilot_early.tsv.gz")
keys <- c(fit_fields,"model","pred")
diff <- dplyr::bind_rows(compare_tables(pilot,file.path(root,"pilot.tsv.gz"),"current",keys,nano_outcomes,1e-9,1e-11),
              compare_tables(initial,file.path(earlier,"early_pilot.tsv.gz"),"earlier",keys,nano_outcomes,1e-9,1e-11))
repairs <- do.call(rbind,lapply(nano_outcomes,function(y) {
   missing <- is.na(pilot[[y]]) & !is.na(initial[[y]])
   stopifnot(all(initial[[y]][missing]==0),identical(initial[[y]][!missing],pilot[[y]][!missing]))
   data.frame(outcome=y,removed=sum(missing))
}))
print(repairs)
write_precise(repairs,"verification/external/68nm03_changes.tsv")
save_comparison(diff,"verification/external/68nm03.tsv")
