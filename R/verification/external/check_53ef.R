# Rscript verification/external/check_53ef.R
# All coordinates, word and agreement codes and site counts are discrete.
source("verification/core/compare.R")
source("53_sequence/word_grid.R")
data.table::setDTthreads(1L)
tables <- "53_sequence/tables"
old <- "../investigations/sequence/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence")
ev <- list()
for (tag in c("grid","cross_assembly")) {
  name <- paste0(tag,".tsv")
  x <- read_tsv(file.path(tables,name))
  y <- read_tsv(file.path(old,name))
  fields <- setdiff(names(y),c("bytes","sha256"))
  ev[[tag]] <- compare_tables(x[fields],y[fields],tag,"chrom")
  for (i in seq_len(nrow(y))) {
    chr <- y$chrom[i]
    key <- paste(tag,chr)
    if (tag=="grid") {
      path <- file.path(cache,paste0(chr,".npz"))
      stopifnot(digest::digest(file=path,algo="sha256")==y$sha256[i])
      a <- as.data.frame(read_words(chr))
      b <- as.data.frame(read_npz(path))
    } else {
      path <- file.path(cache,paste0(chr,"_good9.npy"))
      stopifnot(digest::digest(file=path,algo="sha256")==y$sha256[i])
      a <- data.frame(matched=readRDS(file.path("53_sequence/agreement",paste0(chr,".rds"))))
      packed <- read_npy(path)
      j <- seq_len(y$n[i])-1L
      b <- data.frame(matched=bitwAnd(packed[1L+j%/%8L],bitwShiftL(1L,7L-j%%8L))>0L)
    }
    ev[[key]] <- compare_tables(a,b,key)
    cat(key,nrow(a),"dyads\n")
  }
}
save_comparison(do.call(rbind,ev),"verification/external/53ef.tsv")
