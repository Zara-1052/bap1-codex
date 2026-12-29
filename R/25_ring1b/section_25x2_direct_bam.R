# 25_ring1b/section_25x2_direct_bam.R
# Do the individual alignments support the same core and peak counts?
# Unit    Positive-template-length primary alignment from a proper pair.
# Inputs  25w1 ordered sites, eight original indexed BAMs and htslib.
# Outputs 25_ring1b/tables/direct/ alignment diagnostics and all peak counts.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25x2_direct_bam.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
destination <- file.path(out,"direct")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
libraries <- fread(file.path(out,"libraries.tsv"))
peaks <- peak_locations(out)
mariner <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"environments/mariner_env")
samtools <- file.path(mariner,"bin/samtools")
decoder <- file.path(tempdir(),"alignment_fields")
args <- c("-O3","-std=c++17","25_ring1b/alignment_fields.cpp",
          paste0("-I",mariner,"/include"),paste0("-L",mariner,"/lib"),
          paste0("-Wl,-rpath,",mariner,"/lib"),"-lhts","-o",shQuote(decoder))
if (system2("g++",args)!=0L) stop("Could not build the htslib decoder")

# 25x2.1  Apply the independent fragment definition ----
# Read *all* alignments in chromosome order. Choose a mapped primary
# left mate by positive TLEN. Check the other mate's mapping quality
# only if its MQ tag is present. No filtering by duplicate flag.
fragment_reads <- function(reads,minimum) {
  use <- bitwAnd(reads$flag,3L)==3L & bitwAnd(reads$flag,2308L)==0L &
    reads$span>0L & reads$mapq>=minimum & (reads$mq<0L | reads$mq>=minimum)
  reads[use,.(tid,left,read_end,span)]
}
peak_index <- split(peaks[order(seqnames,start)],by="seqnames")
for (p in peak_index) stopifnot(all(head(p$end,-1L)<tail(p$start,-1L)))
print(head(peak_index[["chr14"]]))

# 25x2.2  Follow the verifier's 2 kb upstream fetch as well as the overlap ----
# The full BAM is available here. Every peak whose start is strictly
# before the fragment end and whose end exceeds its left coordinate
# is a candidate. A read ending before the padded fetch is invisible
# to the original query. Keep these separately to check this limit.
peak_hits <- function(x,p) {
  first <- findInterval(x$left,p$end)+1L
  last <- findInterval(x$left+x$span-1L,p$start-1L)
  selected <- which(last>=first)
  if (!length(selected)) return(NULL)
  repeats <- last[selected]-first[selected]+1L
  hit <- sequence(repeats,from=first[selected])
  index <- rep(selected,repeats)
  data.table(source_row=p$source_row[hit],left=x$left[index],span=x$span[index],
             included=x$read_end[index]>p$start[hit]-1L-2000L)
}

# 25x2.3  Inspect the evidence for an excision junction separately ----
# A read through intron 5 with its mate in intron 12 could mark a new
# junction. Both mate positions in the original query were one-based.
# Retain the CIGAR-aware endpoint for reads overlapping the query.
diagnose_core <- function(chr14) {
  around <- chr14[left<32000000L & read_end>30999999L]
  nearby <- chr14[left<31280000L & read_end>31230000L]
  junction <- around[left<31254100L & read_end>31253499L & tid==mate_tid &
                       mate_left+1L>31256700L & mate_left+1L<31257400L]
  list(stats=c(junction_like_pairs=nrow(junction),
               nonproper_pairs_chr14_31_32Mb=sum(bitwAnd(around$flag,2L)==0L),
               nonproper_chr14=sum(bitwAnd(chr14$flag,2L)==0L),nearby=nrow(nearby),
               supplementary_nearby=sum(bitwAnd(nearby$flag,2048L)!=0L),
               clipped_nearby=sum(nearby$clip)),core=fragment_reads(nearby,30L))
}

# 25x2.4  Count each peak independently, then collapse identical endpoints ----
# Coordinate blocks never break the deduplication key. A fragment
# that overlaps two peaks contributes to both, once per peak after
# collapse. Core counts instead use the fragment midpoint (25x1).
count_bam <- function(path,id) {
  chromosomes <- fread(cmd=paste(shQuote(samtools),"idxstats",shQuote(path)),header=FALSE)
  setnames(chromosomes,c("chrom","bp","mapped","unmapped"))
  tid14 <- match("chr14",chromosomes$chrom)-1L
  needed <- match(names(peak_index),chromosomes$chrom)-1L
  stopifnot(!anyNA(needed),!is.na(tid14))
  stream <- pipe(paste(shQuote(decoder),shQuote(path)),open="rb")
  on.exit(close(stream))
  fields <- c("tid","mate_tid","left","mate_left","read_end","flag","mapq","span","mq","clip")
  hits <- core <- stats <- list()
  n <- 0
  records <- 0
  repeat {
    v <- readBin(stream,integer(),n=4000000L,size=4L)
    last <- length(v)%%10L==1L && tail(v,1L)==-2147483647L
    if (last) v <- head(v,-1L)
    if (length(v)%%10L || (!length(v) && !last)) stop("Truncated BAM stream in ",id)
    reads <- as.data.table(matrix(v,ncol=10L,byrow=TRUE,dimnames=list(NULL,fields)))
    records <- records+nrow(reads)
    if (any(reads$tid==tid14)) {
      nearby <- diagnose_core(reads[tid==tid14])
      core[[length(core)+1L]] <- nearby$core
      stats[[length(stats)+1L]] <- nearby$stats
    }
    fragments <- fragment_reads(reads,15L)
    for (ch in intersect(unique(fragments$tid),needed)) {
      p <- peak_index[[chromosomes$chrom[ch+1L]]]
      n <- n+1L
      hits[n] <- list(peak_hits(fragments[tid==ch],p))
    }
    if (last) break
  }
  status <- close(stream)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("BAM decoding stopped in ",id)
  stopifnot(records==sum(chromosomes$mapped+chromosomes$unmapped))
  all_hits <- rbindlist(hits)
  all_hits[,first:=!duplicated(all_hits,by=c("source_row","left","span","included"))]
  totals <- all_hits[,.(frag_all=sum(included),frag_dedup=sum(included & first),
                        skipped=sum(!included)),by=source_row]
  counts <- totals[peaks,on="source_row"]
  counts[is.na(frag_all),c("frag_all","frag_dedup","skipped"):=0L]
  stopifnot(all(counts$peak==peaks$peak),all(counts$frag_dedup<=counts$frag_all))
  locus <- rbindlist(core)
  local <- cbind(data.table(library=id,bam=path,mapped_reads=sum(chromosomes$mapped)),
                 as.data.table(as.list(core_counts(locus,wide=FALSE))))
  diagnostic <- cbind(data.table(library=id),as.data.table(as.list(colSums(do.call(rbind,stats)))))
  print(local[,!"bam"])
  print(diagnostic)
  print(counts[,lapply(.SD,sum),.SDcols=c("frag_all","frag_dedup","skipped")])
  list(counts=counts,core=local,diagnostic=diagnostic,fragments=locus,
       missed=all_hits[included==FALSE],chromosomes=chromosomes)
}
selected <- strsplit(Sys.getenv("BAP1_RING_IDS",paste(libraries$id,collapse=",")),",",fixed=TRUE)[[1]]
stopifnot(length(selected)>0L,all(selected %in% libraries$id))
for (who in selected) {
  result <- count_bam(libraries[id==who,bamReads],who)
  saveRDS(result,file.path(destination,paste0(who,".rds")))
  cat("Saved",who,"in",destination,"\n")
  gc()
}
