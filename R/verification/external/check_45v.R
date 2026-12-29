# Rscript verification/external/check_45v.R
# For these tables all measurements have the same float32 storage. Every
# value, observation count and missing cell should be exactly identical.
source("verification/core/compare.R")
source("shared/formats.R")
old <- "../investigations/acquisition/results"
original <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition/outside")
directory <- "45_acquisition/outside"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
x <- read_tsv("45_acquisition/tables/independent_grid.tsv")
y <- read_tsv(file.path(old,"independent_grid.tsv"))
metadata <- setdiff(names(y),c("sha256","bytes"))
keys <- c("chrom","category","mode")
check <- compare_tables(x[metadata],y[metadata],"coverage",keys)
stopifnot(!anyDuplicated(x[keys]),nrow(x)==152L)
check_grid <- function(i) {
  key <- paste(x$chrom[i],x$category[i],x$mode[i],sep="_")
  target <- file.path(directory,paste0(key,".rds"))
  reference <- file.path(original,paste0(key,".parquet"))
  j <- which(y$chrom==x$chrom[i] & y$category==x$category[i] & y$mode==x$mode[i])
  stopifnot(length(j)==1L,digest::digest(file=target,algo="sha256")==x$sha256[i],
            digest::digest(file=reference,algo="sha256")==y$sha256[j])
  a <- readRDS(target)
  b <- read_parquet(reference)
  stopifnot(!anyDuplicated(a$id),nrow(a)==x$windows[i],sum(a$n>0L)==x$any_cg[i])
  compare_tables(a,b,key)
}
comparisons <- parallel::mclapply(seq_len(nrow(x)),check_grid,mc.cores=workers)
bad <- which(!vapply(comparisons,is.data.frame,TRUE))
if (length(bad)) {print(x[bad,keys]);stop(comparisons[[bad[1]]])}
out <- do.call(rbind,c(list(check),comparisons))
cat(sum(out$rows),"checked cells\n")
save_comparison(out,"verification/external/45v.tsv")
