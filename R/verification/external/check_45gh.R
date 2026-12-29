# Rscript verification/external/check_45gh.R
# Exact integer decisions and float32 signal fields. Compare the edgeR
# alternative scalings against 12-digit files and require exact depths.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition/tiles")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
ev <- list()
for (key in c("base","me1")) {
  file <- paste0("scales_",key,".tsv")
  ev[[key]] <- compare_tables(file.path(tables,file),file.path(ref,file),key,c("sample","scope"),
                               c("TMM","TMMwsp"),rtol=5.1e-12)
}
support <- read_tsv(file.path(tables,"profile_support.tsv"))
check_chr <- function(chr) {
  comparisons <- list()
  for (key in c("base","me1")) {
    name <- paste0(chr,"_",key)
    x <- readRDS(file.path("45_acquisition/profiles",key,paste0(chr,".rds")))
    file <- file.path(retained,paste0(name,".parquet"))
    info <- read_tsv(file.path(ref,paste0("profiles_",key,".tsv")))
    record <- info[info$chrom==chr, ]
    stopifnot(record$sha256==digest::digest(file=file,algo="sha256"),record$n==nrow(x),
              record$columns==ncol(x),record$n==support$n[support$set==key & support$chrom==chr])
    y <- read_parquet(file)
    checks <- compare_tables(x,y,name)
    bad <- checks$field[checks$failed>0]
    if (length(bad)) {
      rows <- do.call(rbind,lapply(bad,function(f) {
        i <- which(x[[f]]!=y[[f]])
        data.frame(chrom=chr,start=x$start[i],field=f,observed=x[[f]][i],expected=y[[f]][i])
      }))
      data.table::fwrite(rows,file.path("verification/external/iterations",paste0("45h_",name,".tsv.gz")),
                         sep="\t")
    }
    comparisons[[key]] <- checks
    cat(name,nrow(x),ncol(x),sum(checks$failed),"different\n")
  }
  do.call(rbind,comparisons)
}
checks <- parallel::mclapply(paste0("chr",1:19),check_chr,mc.cores=workers)
bad <- which(!vapply(checks,is.data.frame,TRUE))
if (length(bad)) stop("See ",checks[[bad[1]]])
save_comparison(do.call(rbind,c(ev,checks)),"verification/external/45gh.tsv")
