# Rscript verification/external/check_55f.R
# Every single precision effect, raw count, coordinate and sample ID
# must match exactly. TMM metadata alone were exported at 12 digits.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
old <- "../investigations/regulatory_dna/results"
tables <- "55_regulatory/tables"
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/regulatory_dna/collections")
samples <- read_tsv(file.path(tables,"collection_samples.tsv"))
reference <- read_tsv(file.path(old,"collection_samples.tsv"))
stopifnot(!anyDuplicated(samples$sample),all(samples$sample==reference$sample))
ev <- list(samples=compare_tables(samples,reference[names(samples)],"samples","sample",c("TMM","TMMwsp"),0,5.1e-12))
files <- read_tsv(file.path(tables,"collection_sources.tsv"))
ref <- read_tsv(file.path(old,"collection_sources.tsv"))
ev$panel <- compare_tables(files[1:2],ref[1:2],"sizes","chrom")
# The original Parquet byte and hash fields pertain to 46c grid files.
# Check those in addition to the 46c per-bin agreement already recorded.
for (k in seq_len(nrow(reference))) {
  file <- file.path(dirname(dirname(archive)),"acquisition/reads",reference$filename[k])
  stopifnot(file.size(file)==reference$bytes[k],digest::digest(file=file,algo="sha256")==reference$sha256[k],
    reference$input[k]==samples$source[k],reference$width[k]==250L,reference$row_groups[k]==19L)
}
for (i in seq_len(nrow(ref))) {
  chr <- ref$chrom[i]
  path <- file.path(archive,paste0(chr,".parquet"))
  stopifnot(digest::digest(file=path,algo="sha256")==ref$sha256[i],file.size(path)==ref$bytes[i])
  x <- readRDS(file.path("55_regulatory/collections",paste0(chr,".rds")))
  y <- read_parquet(path)
  stopifnot(!anyDuplicated(x$start),all(x$start==y$start))
  ev[[chr]] <- compare_tables(x,y,chr,"start")
  cat(chr,nrow(x),"windows\n")
}
save_comparison(do.call(rbind,ev),"verification/external/55f.tsv")
