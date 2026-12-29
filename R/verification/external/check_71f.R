# Rscript verification/external/check_71f.R
# Use the original 1e-5 percentage point bound for independently
# summed BigWig values (binary32 sum at dyad level). Require the same
# draw IDs and agree with reported maxima to 1e-12 percentage points.
source("verification/core/compare.R")
source("shared/precision.R")
base <- "71_purkinje_sites/tables"
previous <- "../investigations/tet_reference"
direct <- read_tsv(file.path(base,"direct_checks.tsv"))
values <- read_tsv(file.path(base,"direct_measurements.tsv.gz"))
original <- read_tsv(file.path(previous,"results/spotchecks.tsv"))
stopifnot(nrow(values)==40L*nrow(direct),all(is.finite(values$error_pp)),
          all(direct$max_err_pp<1e-5),all(values$error_pp<1e-5))
reported <- grep("^AssertionError",readLines(file.path(previous,"logs/verify.log")),value=TRUE)
stopifnot(direct$row[1]==96849,direct$window[1]=="core",
          grepl("33.333324640989304",reported,fixed=TRUE),direct$initial_max_pp[1]==33.333324640989304)
changed <- subset(direct,initial_max_pp>=1e-5)
print(head(changed))
print(range(changed$initial_max_pp))
cat(nrow(changed),"would have failed with unmatched strands.\n")
write_precise(changed,"verification/external/71f_historical.tsv")
summary <- compare_tables(direct[names(original)],original,"sampled regions",
                 c("chrom","row","window"),"max_err_pp",1e-12)
save_comparison(summary,"verification/external/71f.tsv")
