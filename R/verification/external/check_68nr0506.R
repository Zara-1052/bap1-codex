# Rscript verification/external/check_68nr0506.R
# Direct determinants use a different linear algebra implementation.
# The reference reports ten digits. Check contexts and assignment keys
# exactly, allow 1e-12 absolute for small determinants and 1e-9 for
# the residual and weights, plus half the last reported digit.
source("verification/external/nano_compare.R")
source("68_rank/affine_restriction.R")
a <- read_tsv(file.path(rank_tables,"validate_rank.tsv"))
b <- read_tsv(file.path(nano_reference,"validate_rank.tsv"))
keys <- c("folds","sample","group","minimum","n_orders","split")
smaller <- c("numerator","denominator")
fields <- c(keys,"contexts","mass","residual")
checks <- list(compare_tables(a[fields],b[fields],"fold assignments",keys,c("mass","residual"),1e-9,5.1e-10),
    compare_tables(a[c(keys,smaller)],b[c(keys,smaller)],"direct determinants",keys,smaller,1e-12,5.1e-10))
independent <- read_tsv(file.path(rank_tables,"anchor_recount.tsv"))
stopifnot(nrow(independent)==24,sum(independent$count_errors)==0,max(independent$max_abs)<1e-8)
save_comparison(do.call(rbind,checks),"verification/external/68nr0506.tsv")
