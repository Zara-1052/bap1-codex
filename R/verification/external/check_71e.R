# Rscript verification/external/check_71e.R
# Exact site count and ordering. Both implementations use binary32
# inputs and double-precision prefix sums. Allow 2e-12 percentage
# points for the last operations in averaging the four libraries.
source("verification/core/compare.R")
source("71_purkinje_sites/region_means.R")
data.table::setDTthreads(1L)
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
old <- "../investigations/tet_reference/results"
result <- list()
for (name in c("common","strict","pconly","split","libraries")) {
  base <- if (name %in% c("split","libraries")) work else old
  expected <- read_parquet(file.path(base,paste0(name,".parquet")))
  table <- pc_regions(name)
  fields <- setdiff(names(table),c("id","window","n","fold"))
  stopifnot(all(table$id==expected$id),all(table$window==expected$window))
  for (field in fields) stopifnot(identical(is.na(table[[field]]),table$n==0))
  result[[name]] <- compare_tables(table,expected,name,numeric_fields=fields,atol=2e-12)
  cat(name,nrow(table),"rows,",length(fields),"measurement columns checked\n")
  rm(table,expected)
  invisible(gc())
}
save_comparison(do.call(rbind,result),"verification/external/71e.tsv")
