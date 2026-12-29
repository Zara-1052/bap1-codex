# Rscript verification/contacts/check_66h4.R
# Same numerical criteria as 66h2, now aimed at the archived version.
source("verification/contacts/compare.R")
x <- fread("66_noncg/historical/pilot_pair_summary.tsv.gz")
y <- fread("../investigations/noncg/records/width_audit/pilot_pair_summary.tsv.gz")
key <- c("feature","method","context","aggregation","subset","group")
fields <- grep("^n_|_sites$",names(y),value = TRUE)
test <- check_columns(x,y,"prior paired summaries",keys = key,tolerance = 1e-11, relative = 5e-9, exact = fields)
stopifnot(!any(x$subset == "exact401"))
write_comparisons(list(test), "66h4.tsv")
