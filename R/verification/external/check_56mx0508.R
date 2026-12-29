# Rscript verification/external/check_56mx0508.R
source("56_mixtures/profile_span.R")
source("verification/external/direction_checks.R")
stage <- "mature"
sets <- readRDS(file.path(mixture_folder,"amount_sets.rds"))
draws <- readRDS(file.path(mixture_folder,"bootstrap_weights.rds"))
source <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
sample_keys <- c(mature_design,"split","arm")
checks <- list()
# Every bootstrap assignment is an ordered vector of 19 integer
# weights. Source reset the generator for each of three source halves.
resampled <- source[source$half=="draws",]
stopifnot(nrow(resampled)==3,all(resampled$sha==direction_hash(draws[-(1:20),])),
          all(resampled$size==nrow(draws)-20))
members <- dplyr::bind_rows(lapply(sets,function(d) {
  x <- d$sizes[sample_keys]
  x$split <- as.integer(x$split)
  x$size <- d$sizes$retained
  x$sha <- vapply(d$positions,function(a) {
    a[,"window"] <- a[,"window"]-1L
    direction_hash(a)
  },"")
  x
}))
checks$members <- compare_tables(members,source[source$half!="draws",],"positions, coverage and weights",sample_keys)
checks$sizes <- direction_file("mature_sizes",stage,sample_keys,folder=mixture_folder)
checks$skip <- direction_file("mature_skipped",stage,mature_design,folder=mixture_folder)
# 500 bp means and predicted spans are in percentage points. Bound
# deviations from regrouping at 1e-8 including bootstrap percentiles.
# Allow 1e-7 for weighted chromosome sums made from thousands of
# such means, exact denominators and exact extremal classes.
checks$chrom <- direction_file("mature_chrom",stage,c(sample_keys,"chrom"),1e-7,
                        exact="weight",folder=mixture_folder)
checks$obs <- direction_file("mature_observed",stage,sample_keys,1e-8,folder=mixture_folder)
for (name in c("mature_contrasts","mature_limits")) {
  labels <- if (name=="mature_limits") c("evidence","quantity") else "measure"
  checks[[name]] <- direction_file(name,stage,c(mature_design,labels),1e-8,
              exact=c("n_both","n_ac"),signed=c("value","low","high","minimum_omit","maximum_omit"),
              folder=mixture_folder)
}
cat("Verified all 5000 bootstrap rows against each of the three source streams\n")
save_comparison(do.call(rbind,checks),"verification/external/56mx0508.tsv")
