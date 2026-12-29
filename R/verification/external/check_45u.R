# Rscript verification/external/check_45u.R
# Summit and split order is material to downstream position indexing.
# Only log arithmetic, normal signals and atlas CPMs can vary in the low
# bits. Means over subsets were released with nine significant digits.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
old <- "../investigations/acquisition/results"
x <- readRDS(file.path(tables,"ring_early_only.rds"))
y <- read_parquet(file.path(old,"ring_early_only.parquet"))
keys <- c("group","early","late")
stopifnot(!anyDuplicated(x[c(keys,"row")]),!anyDuplicated(y[c(keys,"row")]))
decimal <- grep("_d$|_sep$|_f$|^(P[0-9]+|Zhao|Laas|cre_P[0-9]+_.+)$",names(x),value=TRUE)
ev <- list(peaks=compare_tables(x,y,"assignments",numeric_fields=decimal,atol=2e-13))
ev$positions <- compare_tables(file.path(tables,"summit_distance.tsv"),file.path(old,"summit_distance.tsv"),
                               "distances",c(keys,"feature"))
q <- read_tsv(file.path(tables,"summit_groups.tsv"))
fields <- setdiff(names(q),c(keys,"subset","cre_distinct",grep("^n(_|$)",names(q),value=TRUE)))
ev$groups <- compare_tables(q,file.path(old,"summit_groups.tsv"),"groups",c(keys,"subset"),fields,
                            atol=2e-13,rtol=5.01e-9)
save_comparison(do.call(rbind,ev),"verification/external/45u.tsv")
