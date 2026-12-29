# The same screen comparison as 57, now with the review's own estimates,
# ordered memberships, point values and omission statistics.
source("verification/external/em_tests.R")
source("57_alternatives/pool_assignments.R")
em_tables <- review_folder
em_iterations <- "verification/external/iterations/57x"
em_reference <- "../reviews/em_alternatives/results"
review_members <- function(stage,fields,keys,values) {
  stopifnot(nrow(fields)==length(values))
  ref <- read_tsv(file.path(em_iterations,stage,"sites.tsv"))
  labels <- data.frame(pair=fields$pair,screen=fields$screen,key=do.call(paste,fields[keys]),
      n=vapply(values,function(x) nrow(as.matrix(x)),0L),
      sha=vapply(values,function(x) em_hash(t(as.matrix(x))),""))
  id <- c("pair","screen","key")
  stopifnot(!anyDuplicated(labels[id]),!anyDuplicated(ref[id]))
  compare_tables(labels,ref,paste0(stage," membership"),id)
}
# Compare unordered rows using explicit group keys. The screens have
# site counts. The summaries have interval limits and individual pairs.
review_tests <- function(stage,table,keys,exact=c("sites","windows"),atol=1e-9,rtol=1e-11,
                         signs=c("value","chr_lo","chr_hi","omit_min","omit_max",pair_labels)) {
  list(em_test(paste0(table,"_screens"),stage,c(keys,"pair","screen"),atol,rtol,exact),
       em_test(table,stage,c(keys,"metric"),atol,rtol,character(),signs))
}
