# verification/chromatin/check_28z.R
# The review re-read rounded estimates. Require exact labels and the
# final printed strings including thresholds and signs.
# Working directory: research/R
# Rscript verification/chromatin/check_28z.R

source("verification/chromatin/compare_tables.R")
x <- fread("28_spike/tables/recount/review_numbers.tsv")
y <- fread("../reviews/opus_audit/code_delegates_2/results/readme_numbers.tsv")
joined <- merge(x,y,by="item",all=TRUE)
different <- joined[is.na(value.x) | is.na(value.y) | value.x!=value.y]
if(nrow(different)) print(different)
compare_tables("28_quotations",x,y,"item")
