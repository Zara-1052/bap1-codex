# Rscript verification/external/check_45st.R
# Every stored count and the records contributing to the coordinate
# convention tests are discrete. A zero-depth dyad is retained as 0/0.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
original <- "../investigations/acquisition/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition/tab")
data.table::setDTthreads(1L)
ev <- list()
for (name in c("TAB_sources","TAB_files","TAB_by_chr","TAB_grid")) {
  x <- read_tsv(file.path(tables,paste0(name,".tsv")))
  y <- read_tsv(file.path(original,paste0(name,".tsv")))
  ev[[name]] <- compare_tables(x,y[names(x)],name)
}
gsm <- read_tsv(file.path(tables,"TAB_files.tsv"))$gsm
check_sample <- function(id) {
  old <- read_npz(file.path(retained,paste0(id,".npz")))
  differences <- list()
  for (chr in paste0("chr",1:19)) {
    x <- readRDS(file.path("45_acquisition/tab",id,paste0(chr,".rds")))
    y <- old[[chr]]
    stopifnot(identical(dim(x),dim(y)))
    colnames(y) <- c("m","n")
    label <- paste(chr,id,sep="_")
    differences[[chr]] <- compare_tables(as.data.frame(x),as.data.frame(y),label)
  }
  cat(id,nrow(old[[1]]),"rows on chr1\n")
  do.call(rbind,differences)
}
parts <- parallel::mclapply(gsm,check_sample,mc.cores=as.integer(Sys.getenv("BAP1_WORKERS","2")))
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
save_comparison(do.call(rbind,c(ev,parts)),"verification/external/45st.tsv")
