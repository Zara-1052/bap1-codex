# Rscript verification/external/check_46g.R
# Confirm all retained count arrays, depths and labels. Orientation and
# the loss of nonreference sites cannot be independently checked upstream.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "46_ring_dna/tables"
ref <- "../investigations/ring_dna/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/ring_dna/li")
summaries <- read_tsv(file.path(tables,"li_counts.tsv"))
old <- read_tsv(file.path(ref,"li_counts.tsv"))
by_chr <- read_tsv(file.path(tables,"li_counts_chromosome.tsv"))
expected <- read_tsv(file.path(ref,"li_counts_chromosome.tsv"))
ev <- list()
fields <- c("gsm","coverage","modified","sample","allc","rate")
ev$summary <- compare_tables(summaries[fields],old[fields],"Li_published","gsm","rate",rtol=1e-14)
ev$chr <- compare_tables(by_chr,expected[names(by_chr)],"Li_chromosomes",c("gsm","chrom"))
check_sample <- function(id) {
  path <- file.path(retained,paste0(id,".npz"))
  stopifnot(digest::digest(file=path,algo="sha256")==old$sha256[match(id,old$gsm)])
  observed <- read_npz(path)
  records <- list()
  for (chr in paste0("chr",1:19)) {
    counts <- readRDS(file.path("46_ring_dna/li",id,paste0(chr,".rds")))
    stopifnot(identical(dim(counts),dim(observed[[chr]])),all(counts==observed[[chr]]))
    records[[chr]] <- data.frame(gsm=id,chrom=chr,cells=length(counts),differences=sum(counts!=observed[[chr]]))
  }
  cat(id,"all counts agree\n")
  do.call(rbind,records)
}
parts <- parallel::mclapply(summaries$gsm,check_sample,mc.cores=as.integer(Sys.getenv("BAP1_WORKERS","2")))
stopifnot(all(vapply(parts,is.data.frame,TRUE)))
data.table::fwrite(do.call(rbind,parts),"verification/external/46g_arrays.tsv",sep="\t")
save_comparison(do.call(rbind,ev),"verification/external/46g.tsv")
