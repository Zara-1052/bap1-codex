# Rscript verification/external/check_75b.R
# Every percentage is built from the ordered site sums. Preserve
# all old ties for the later rank comparisons. Require exact values,
# including row order in each of the three source parquet streams.
source("verification/core/compare.R")
source("75_shared_regions/region_changes.R")
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
data.table::setDTthreads(1L)
all <- shared_profiles()
result <- list()
for (tag in c("WT1","WT2","both")) {
  x <- all[all$control==tag,setdiff(names(all),"control")]
  ref <- read_parquet(file.path(archive,paste0("same_regions_",tag,".parquet")))
  result[[tag]] <- compare_tables(x,ref,paste(tag,"regions"))
  cat(tag,nrow(x),"profiles\n")
  rm(x,ref)
  invisible(gc())
}
save_comparison(do.call(rbind,result),"verification/external/75b.tsv")
