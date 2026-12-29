# Rscript verification/external/check_51kl.R
# Integer binning, support counts and metric eligibility must match.
# Within-element sums and deletion intervals have a 1e-9 absolute
# allowance and one final step at ten significant digits. Test signs
# independently of these tolerances, including the interval bounds.
source("verification/core/compare.R")
ref <- "../investigations/dyads/results"
tables <- "51_dyads/tables"
files <- c("matched_support.tsv.gz","matched_splits.tsv.gz","matched_average.tsv","within_counts.tsv",
           "within_splits.tsv.gz","within_average.tsv")
checks <- list()
for (file in files) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  key <- intersect(c("panel","window","test","pair","metric","mode","rule","test_pair",
                     "distribution","minimum"),names(y))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  exact <- c(key,"n","n0","n1","available","cells","core_occurrences","flank_occurrences","core_in_support",
             "flank_in_support","n_min","n_max","n_total","splits")
  continuous <- setdiff(names(y),exact)
  checks[[file]] <- compare_tables(x,y,file,key,continuous,1e-9,1e-9)
  signs <- intersect(continuous,c("value","gap","lo","hi","min_gap","max_gap","smallest_lo","largest_hi",
                               "min_lo","max_hi","omit_min","omit_max"))
  if (length(signs)) {
    rule <- function(d) data.frame(d[key],sign(d[signs]))
    tag <- paste0(file,"_signs")
    checks[[tag]] <- compare_tables(rule(x),rule(y),tag,key)
  }
}
save_comparison(do.call(rbind,checks),"verification/external/51kl.tsv")
