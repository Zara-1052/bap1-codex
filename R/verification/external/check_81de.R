# Rscript verification/external/check_81de.R
# Exact keyed transfers, masks, counts, raw values and missingness.
# The original weights are parsed at the archived TSV handoff, the
# raw H2AK119ub weights at the full-precision fit in 59j.
source("verification/core/compare.R")
source("81_joint_sites/selected_panel.R")
root <- "../investigations/discordance/results"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
compare_zone <- function(zone) {
  tests <- list()
  for (kind in c("dna","chromatin")) {
    name <- paste(kind,zone,sep="_")
    y <- read_parquet(file.path(root,paste0(name,".parquet")))
    x <- readRDS(file.path(panel_root,paste0(name,".rds")))
    stopifnot(!anyDuplicated(x$row),identical(x$row,read_panel_map()$row))
    tests[[kind]] <- compare_tables(x,y,name)
    cat(name,nrow(x),ncol(x),sum(tests[[kind]]$failed),"disagreements\n")
  }
  do.call(rbind,tests)
}
parts <- parallel::mclapply(all_bands,compare_zone,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
for (name in c("weights","panel","support")) {
  x <- readRDS(file.path(panel_root,paste0(name,".rds")))
  y <- read_parquet(file.path(root,paste0(name,".parquet")))
  parts[[name]] <- compare_tables(x,y,name)
}
save_comparison(do.call(rbind,parts),"verification/external/81de.tsv")
