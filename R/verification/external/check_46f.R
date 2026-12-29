# Rscript verification/external/check_46f.R
# Require exact equality per-sample and per-position. The decimal
# aggregate summaries have a 1e-13 relative accumulation allowance.
source("verification/core/compare.R")
source("shared/formats.R")
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna/gu")
tables <- "46_ring_dna/tables"
original <- "../investigations/ring_dna/results"
data.table::setDTthreads(2L)
checks <- list()
for (name in c("gu_dyads_by_chr","gu_joint")) {
  x <- read_tsv(file.path(tables,paste0(name,".tsv")))
  y <- read_tsv(file.path(original,paste0(name,".tsv")))
  checks[[name]] <- compare_tables(x,y[names(x)],name,c("chrom","gsm"),grep("_sum$",names(x),value=TRUE),
                                  rtol=1e-13)
}
for (chr in paste0("chr",1:19)) {
  x <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  y <- read_npz(file.path(retained,paste0(chr,".npz")))
  stopifnot(all(x$pos==y$pos),all(colnames(x$milli)==y$samples),all(dim(x$milli)==dim(y$values)))
  y$values[y$values<0] <- NA_integer_
  colnames(y$values) <- y$samples
  checks[[chr]] <- compare_tables(as.data.frame(x$milli),as.data.frame(y$values),chr)
  cat(chr,length(x$pos),"positions\n")
}
save_comparison(do.call(rbind,checks),"verification/external/46f.tsv")
