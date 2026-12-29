# 62_mixture_critique/section_62o_chr19_recount.R
# Does a separate FASTA recount confirm the offset and excess-sum diagnostics on chr19?
# Unit    One isolated CpG and its two candidate strand positions.
# Inputs  mm10 FASTA and indexed GEO BigWigs from 62j. Compare to 62n base queries.
# Outputs 62_mixture_critique/tables/chr19_check.tsv and chr19_intervals.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62o_chr19_recount.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/geo_offsets.R")
genome <- file.path(work,"reference_data/mm10.fa")
chr <- "chr19"
tracks <- read.delim(file.path(out,"laas_tracks.tsv"))
baseline <- subset(read.delim(file.path(out,"geo_offset_chrom.tsv")),chrom==chr & group=="genome")

# 1. Locate the C bases afresh from FASTA. A neighboring CG less than
# five bases away could contaminate one of the candidate positions.
fasta <- Rsamtools::FaFile(genome)
open(fasta)
index <- Rsamtools::scanFaIndex(fasta)
region <- index[as.character(GenomicRanges::seqnames(index))==chr]
sequence <- Rsamtools::scanFa(fasta,param=region)[[1]]
close(fasta)
digest <- paste0(openssl::sha256(charToRaw(as.character(sequence))))
cat(chr,"uppercase SHA256",digest,"\n")
write_precise(data.frame(chr=chr,sha256=digest),file.path(out,"chr19_fasta.tsv"))
sites <- Biostrings::matchPattern("CG",sequence,fixed=TRUE)
pos <- BiocGenerics::start(sites)-1L
distance <- diff(c(-100L,pos,length(sequence)+100L))
i <- pos[head(distance,-1L)>4L & tail(distance,-1L)>4L & pos>=2L & pos+3L<length(sequence)]
query <- outer(i,shifts,"+")
cat(length(i),"isolated CpGs on",chr,"\n")

# 2. Read the full stored runs, then assign a base to the last run
# starting before it or at it. The end coordinate is exclusive.
summary <- measurements <- list()
for (k in seq_along(track_labels)) {
  label <- track_labels[k]
  path <- file.path(work,"retained/mixture_critique",tracks$track[k])
  stopifnot(sha(path)==tracks$sha256[k])
  runs <- read_bigwig(path,chr)
  stopifnot(all(runs$end>runs$start),all(tail(runs$start,-1)>=head(runs$end,-1)))
  j <- findInterval(as.vector(query),runs$start)
  present <- j>0L & runs$end[pmax(j,1L)]>as.vector(query)
  signal <- matrix(ifelse(present,runs$value[pmax(j,1L)],NA_real_),nrow=length(i))
  coverage <- colSums(is.finite(signal))
  positive <- colSums(signal>0,na.rm=TRUE)
  old <- baseline[baseline$track==label,]
  stopifnot(all(old$offset==shifts),all(old$covered==coverage),all(old$positive==positive))
  summary[[label]] <- data.frame(track=label,intervals=nrow(runs),wide=sum(runs$end-runs$start!=1L),
      longest=max(runs$end-runs$start),offset=shifts,covered=coverage,positive=positive)
  measurements[[label]] <- signal[,3:4]
}
write_precise(do.call(rbind,summary),file.path(out,"chr19_intervals.tsv"))

# 3. How far above 100% can the reported sum go, after matching strands?
rows <- list()
for (age in c("P7","P21")) for (strand in 0:1) {
  hm <- measurements[[paste0(age,"_h")]][,strand+1L]
  m <- measurements[[paste0(age,"_m")]][,strand+1L]
  shared <- is.finite(hm+m)
  difference <- hm[shared]+m[shared]-100
  excess <- difference[difference>.0001]
  rows[[length(rows)+1L]] <- data.frame(chrom=chr,age=age,offset=strand,shared=sum(shared),
    above_100=length(excess),above_105=sum(difference>5),above_110=sum(difference>10),
    median_excess=median(excess),max_excess=max(excess))
}
details <- do.call(rbind,rows)
print(details)
write_precise(details,file.path(out,"chr19_check.tsv"))
cat("Saved the chr19 verification to",out,"\n")
