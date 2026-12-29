# Rscript verification/external/check_82fg.R
# 1e-10 on unrounded weighted averages, 1e-9 on interval endpoints,
# including t quantile evaluation across different libraries. For the
# historical 8-significant-digit print, add at most 5.01e-8 relative.
source("verification/core/compare.R")
source("82_spatial_matches/matched_weights.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/82/outcomes"
tests <- list()
x <- readRDS(file.path(match_tables,"assigned_profiles.rds"))
y <- read_parquet(file.path(replay,"assigned_profiles.parquet"))
ids <- c(model_keys,"group","zone","metric","omit")
tests$profiles <- compare_tables(x,y,"profiles",ids,measured_pairs,1e-10)
x <- read_tsv(file.path(match_tables,"effects.tsv.gz"))
y <- read_parquet(file.path(replay,"effects.parquet"))
prior <- read_tsv(file.path(old,"effects.tsv.gz"))
ids <- c(model_keys,"comparison","zone","outcome")
fields <- setdiff(names(y),ids)
stopifnot(!anyDuplicated(x[ids]),!anyDuplicated(y[ids]))
tests$estimates <- compare_tables(x,y,"estimates",ids,fields,1e-9)
tests$printed <- compare_tables(x,prior,"printed",ids,fields,1e-9,5.01e-8)
# Check every threshold and flag when one of the machine-zero values
# changes sign even if both magnitudes are below the numerical limit.
index <- match(do.call(paste,x[ids]),do.call(paste,y[ids]))
changes <- dplyr::bind_rows(lapply(fields,function(column) {
  a <- x[[column]]
  b <- y[[column]][index]
  stopifnot(identical(is.na(a),is.na(b)))
  i <- which(sign(a)!=sign(b))
  data.frame(x[i,ids],field=rep(column,length(i)),candidate=a[i],original=b[i],row.names=NULL)
}))
write_precise(changes,"verification/external/82fg_signs.tsv")
stopifnot(nrow(changes)==0L)
a <- read_tsv(file.path(match_tables,"previous_comparison.tsv"))
stopifnot(nrow(a)==150L,max(abs(a$shift))<1e-9)
save_comparison(do.call(rbind,tests),"verification/external/82fg.tsv")
