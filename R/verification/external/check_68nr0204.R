# Rscript verification/external/check_68nr0204.R
# Validate 12-digit omission and 10-digit final exports. Sensitivity
# fractions for measured gaps near zero allow 5e-10 absolute after
# determinant expansion. Small raw minors themselves allow 1e-13.
source("verification/external/nano_compare.R")
source("68_rank/affine_restriction.R")
keys <- c("sample","threshold","group","base")
sim <- read_tsv(file.path(rank_tables,"known_maps.tsv"))
stopifnot(nrow(sim)==2500,max(abs(sim$original),abs(sim$known_error),abs(sim$direct_error))<1e-9,
      any(grepl("2500 synthetic word-specific maps verified",
            readLines("../investigations/nanopore/logs/rank_check.log"),fixed=TRUE)))
x <- read_tsv(file.path(rank_tables,"rank_omissions.tsv.gz"))
y <- read_tsv(file.path(nano_reference,"rank_omissions.tsv.gz"))
stopifnot(all(x$weight*10==round(x$weight*10)))
id <- c(keys,"omit","split")
minor <- c("numerator","denominator")
values <- c("measured_gap","weighted_gap","residual","signed_fraction","positive_fraction")
checks <- list(
    compare_tables(x[c(id,minor)],y[c(id,minor)],"minors",id,minor,1e-13,5.1e-12),
    compare_tables(x[setdiff(names(x),minor)],y[setdiff(names(y),minor)],"omissions",id,values,5e-10,5.1e-12),
    compare_nano(rank_tables,"rank_check.tsv",c(keys,"metric"),interval_fields,5e-10,5.1e-10))
save_comparison(dplyr::bind_rows(checks),"verification/external/68nr0204.tsv")
