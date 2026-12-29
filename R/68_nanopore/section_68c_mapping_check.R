# 68_nanopore/section_68c_mapping_check.R
# Does a second interval implementation confirm both orientation and word?
# Unit: one inversion, chain-boundary neighbor or random match from 68b.
# Inputs: 68b probes and the two chain files and 2bit file verified in 68a.
# Outputs: 68_nanopore/tables/rtracklayer.tsv and checked_probes.tsv.gz
# Working directory: research/R
# Rscript 68_nanopore/section_68c_mapping_check.R

suppressPackageStartupMessages({library(rtracklayer);library(Biostrings)})
source("68_nanopore/nano_inputs.R")
data.table::setDTthreads(1L)
probes <- read.delim(file.path(nano_tables,"mapping_check.tsv.gz"))
stopifnot(all(nchar(probes$word)==8),all(substr(probes$word,4,5)=="CG"))

# 1. Lifting the eight bases together makes a gap or a duplicate
# mapping explicit. pos10 and pos39 are zero-based positive-strand C
# coordinates. The first base is three positions earlier, plus one for R.
origin <- GRanges(probes$chrom,IRanges(probes$pos10-2L,width=8L),strand="+")
target <- GRanges(probes$chrom,IRanges(probes$pos39-2L,width=8L),strand=ifelse(probes$step==1,"+","-"))
map_context <- function(query,destination,file) {
  chain <- file.path(tempdir(),file)
  status <- system2("gzip",c("-dc",shQuote(file.path(nano_downloads,paste0(file,".gz")))),stdout=chain)
  stopifnot(status==0L)
  hits <- liftOver(query,import.chain(chain))
  if (!all(lengths(hits)==1)) {print(query[which(lengths(hits)!=1)[1]]); stop("Ambiguous destination")}
  mapped <- unlist(hits,use.names=FALSE)
  same <- start(mapped)==start(destination) & end(mapped)==end(destination) &
          as.character(seqnames(mapped))==as.character(seqnames(destination)) &
          as.character(strand(mapped))==as.character(strand(destination))
  if (!all(same)) {print(mapped[which(!same)[1]]); stop("Incompatible mapped interval")}
  mapped
}
probes$forward_start <- start(map_context(origin,target,"mm10ToMm39.over.chain"))
probes$reverse_start <- start(map_context(target,origin,"mm39ToMm10.over.chain"))

# 2. Extract the positive-strand sequence. Reverse-complement exactly
# the intervals aligned in the opposite genomic direction.
genome <- TwoBitFile(file.path(nano_downloads,"mm39.2bit"))
strand(target) <- "+"
raw <- as.character(getSeq(genome,target))
reverse <- which(probes$step<0)
raw[reverse] <- as.character(reverseComplement(DNAStringSet(raw[reverse])))
stopifnot(all(raw==probes$word))
probes$read_back <- raw
summary <- as.data.frame(table(chromosome=probes$chrom,direction=probes$step))
print(summary)
write_precise(summary,file.path(nano_tables,"rtracklayer.tsv"))
write_precise(probes,file.path(nano_tables,"checked_probes.tsv.gz"))
cat(nrow(probes),"probe words recovered, including",length(reverse),"inversions\n")
print(sessionInfo())
