# Rscript verification/external/check_59dn0304.R
source("59_cerebellar_dnmt/sparse_comparisons.R")
source("verification/external/cerebellar_checks.R")
# The source uses a 1e-7 direct least-squares check after ten-digit
# rounding. Compare the unrounded estimates at 1e-8. Support counts
# are exact. Only two optional columns contain a raw signed mean.
checks <- list()
checks$counts <- dnmt_file("support","measure",c("mode","group","sample","screen"),
                   c("aligned_raw_gap","opposed_raw_gap"),1e-8)
numeric_fields <- c("value","lo","hi","se","screen_min","screen_max")
checks$effects <- dnmt_file("effects","measure",dnmt_keys,numeric_fields,1e-8)
checks$splits <- dnmt_file("splits","measure",dnmt_keys,age_screens,1e-8)
actual <- read_tsv(file.path(dnmt_tables,"effects.tsv.gz"))
expected <- recovered_table("measure","effects")
common <- dplyr::inner_join(actual,expected,by=dnmt_keys,suffix=c("_R","_prior"),relationship="one-to-one")
stopifnot(nrow(common)==nrow(expected))
difference <- dplyr::bind_rows(lapply(numeric_fields,function(name) {
  r <- common[[paste0(name,"_R")]]
  old <- common[[paste0(name,"_prior")]]
  data.frame(common[dnmt_keys],field=name,r,old)[sign(r)!=sign(old),]
}))
print(head(difference))
write_precise(difference,"verification/external/59dn04_signs.tsv")
stopifnot(all(abs(difference$r)<1e-8),all(abs(difference$old)<1e-8))
earlier <- read_tsv("59_cerebellar_dnmt/historical/effects.tsv.gz")
added <- read_tsv(file.path(dnmt_tables,"displaced_adjustment.tsv.gz"))
prior <- expected[!startsWith(expected$metric,"A21_"),]
checks$initial <- compare_tables(earlier,prior,"initial specification",dnmt_keys,numeric_fields,1e-8)
archive <- file.path(dirname(cerebellar_reference),"logs")
first <- readLines(file.path(archive,"measure_initial.log"))
final <- readLines(file.path(archive,"measure.log"))
stopifnot(identical(first[2:(length(first)-1L)],final[2:(length(first)-1L)]),
          nrow(earlier)==9541,nrow(added)==1785,all(startsWith(added$metric,"A21_")))
save_comparison(do.call(rbind,checks),"verification/external/59dn0304.tsv")
