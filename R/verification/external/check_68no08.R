# Rscript verification/external/check_68no08.R
# Every mouse, term, arm and deletion. Condition numbers have
# relative tolerance 1e-9 for SVD, 12-digit estimates 5.1e-12 and
# released 10-digit summaries 5.1e-10. Allow 1e-9 points near zero.
source("verification/external/nano_compare.R")
source("68_orientation/inner_sequence.R")
keys <- c("model","variable","arm")
file <- "nested_omissions.tsv.gz"
part <- compare_nano(orientation_tables,file,c(keys,"sample","split","omit"),
             c("condition","retained",nested_outcomes),atol=1e-9,rtol=5.1e-12)
summary <- compare_nano(orientation_tables,"nested.tsv",c(keys,"outcome"),
             c("value","lo","hi","CBM2","CBM3"),1e-9,5.1e-10)
save_comparison(rbind(part,summary),"verification/external/68no08.tsv")
