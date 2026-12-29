# Rscript verification/external/check_80l.R
# R pivoted QR versus LAPACK gelsy. Allow 2e-9 absolute after
# residual covariance inversion, with exact fit validity and signs.
source("verification/core/compare.R")
a <- read_tsv("80_discordance/tables/date_precision.tsv.gz")
b <- read_tsv("../investigations/discordance/results/date_precision.tsv.gz")
keys <- c("target","method","mark","adjustment","scope","omit")
fields <- setdiff(names(b),c(keys,"n","valid"))
result <- compare_tables(a,b,"date precision",keys,fields,2e-9)
scores <- function(x) data.frame(x[keys],adult_more=x$extra_adult>0,early_positive=x$early_sd>0,
                   adult_positive=x$adult_sd>0,possible=x$r2<=1+1e-6)
test <- compare_tables(scores(a),scores(b),"ordering and validity",keys)
save_comparison(rbind(result,test),"verification/external/80l.tsv")
