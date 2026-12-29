# Rscript verification/external/check_68od0204.R
# All support fields and the orientation decisions are exact. The
# underlying 12-digit product totals allow 5.1e-12 relative plus
# 1e-9 absolute for accumulation over many distinct pairs. Ratio
# reporting used 10 digits. Check the unit threshold separately.
source("verification/external/nano_compare.R")
source("68_odds/discordant_products.R")
keys <- c("length","group","sample","role","channel")
ev <- list(compare_nano(odds_tables,"odds_omissions.tsv.gz",c(keys,"split","omit"),
         c("numerator","denominator","ratio"),1e-9,5.1e-12),
         compare_nano(odds_tables,"odds.tsv",keys,interval_fields,1e-9,5.1e-10))
x <- read_tsv(file.path(odds_tables,"odds.tsv"))
y <- read_tsv(file.path(nano_reference,"odds.tsv"))
match_keys <- function(d) do.call(paste,c(d[keys],sep="|"))
hit <- match(match_keys(x),match_keys(y))
stopifnot(!anyNA(hit),all(sign(x[interval_fields]-1)==sign(y[hit,interval_fields]-1)))
test <- read_tsv(file.path(odds_tables,"validation_products.tsv"))
stopifnot(nrow(test)==144,all(test$top_error<1e-10),all(test$bottom_error<1e-10))
save_comparison(do.call(rbind,ev),"verification/external/68od0204.tsv")
