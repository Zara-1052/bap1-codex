# Rscript verification/external/check_44hi.R
# Cover all discrete thresholds and publication IDs. Raw agreement
# summaries allow 2e-13 for double-precision reductions and quantiles.
# The contribution tables have nine significant digits.
source("verification/core/compare.R")
data.table::setDTthreads(2L)
ref <- "../investigations/valleys/results"
tables <- "44_valleys/tables"
ev <- list()
for (file in c("li_supplement_check.tsv","li_dmr_ends.tsv","li_reported_levels.tsv",
               "li_weakest.tsv","li_labels.tsv.gz","early_frequency.tsv","early_intervals.tsv")) {
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  keys <- switch(file,"li_dmr_ends.tsv"=c("label","chrom","end"),
     "early_frequency.tsv"=c("cut","early","late","group","state"),
     "early_intervals.tsv"=c("cut","group","state","measure"),NULL)
  decimal <- switch(file,"li_reported_levels.tsv"=setdiff(names(y),c("level","n","above_05","above_10")),
      "li_weakest.tsv"=grep("author|recalc",names(y),value=TRUE),
      "early_frequency.tsv"=c("sum_effect","sum_all"),
      "early_intervals.tsv"=c("value","lo","hi","split_low","split_high"),character())
  ev[[file]] <- compare_tables(x,y,file,keys,decimal,atol=2e-13,
       rtol=if (startsWith(file,"early_")) 5.01e-9 else 1e-13)
}
save_comparison(do.call(rbind,ev),"verification/external/44hi.tsv")
