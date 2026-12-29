# Rscript verification/external/check_76fg.R
# Require all positions, interval memberships and counts exactly.
# Use the 76b summation limits, then 2e-11 percentage points for
# average changes and nonmissing interval endpoints.
source("verification/core/compare.R")
source("shared/precision.R")
source("76_tet_controls/window_weights.R")
source("verification/external/control_memberships.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
result <- list(members=compare_support("quality"))
keys <- c("mode","support","selection","weight","group","window")
by_chr <- "quality_support_by_chrom.tsv.gz"
sums <- read_tsv(file.path(control_tables,by_chr))
continuous <- setdiff(names(sums),c(keys,"chrom","elements","n"))
result$raw <- compare_tables(sums,file.path(old,by_chr),"quality sums",c(keys,"chrom"),continuous,2e-10,3e-13)
file <- "quality_support.tsv.gz"
result$effects <- compare_tables(file.path(control_tables,file),file.path(old,file),"quality contrasts",
                       c(keys,"signal"),c("estimate","lo","hi"),2e-11)
save_comparison(do.call(rbind,result),"verification/external/76fg.tsv")
