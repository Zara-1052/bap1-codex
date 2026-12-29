# 90_genotype/control_loci.R
# Genomic backgrounds for Hi-C, evoC and both pilot assays. Coordinates
# in tables are mm10, zero based and half open.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
autosomes <- paste0("chr",1:19)
bap1 <- data.table(chrom="chr14",span_start=31243400L)
span <- 24000L
avoid <- data.table(chrom=c("chr14","chr6","chr8"),
                    start=c(29254000L,63725000L,29000000L),
                    end=c(33267000L,65735000L,51000000L))
windows <- data.table(part=c("left","core","right"),
                      start=c(0L,10632L,14000L),end=c(10000L,13391L,24000L))

# Use the recorded PCG64 generator and draw order. Every valid integer
# start has equal probability before rejection. Reserve 1 Mb at each end.
# Return the rejected trials too, so choices near a mask can be inspected.
draw_background <- function(fasta,n,seed,mask=avoid) {
    fai <- fread(paste0(fasta,".fai"),select=1:2,header=FALSE,col.names=c("chrom","size"))
    lengths <- fai$size[match(autosomes,fai$chrom)]
    eligible <- lengths-span-2000000
    probability <- eligible/sum(eligible)
    stopifnot(all(eligible>0))
    rng <- reticulate::import("numpy")$random$default_rng(as.integer(seed))
    records <- vector("list",n)
    passed <- i <- 0L
    while (passed<n) {
        j <- as.integer(rng$choice(length(autosomes),p=probability))+1L
        s <- as.integer(rng$integers(1000000L,lengths[j]-span-1000000L))
        hit <- which(mask$chrom==autosomes[j] & mask$start<s+span & mask$end>s)
        if (!length(hit)) passed <- passed+1L
        i <- i+1L
        records[[i]] <- list(trial=i,chrom=autosomes[j],span_start=s,
                             first_mask=hit[1],accepted=!length(hit))
    }
    rbindlist(records)
}

# Convert once to one-based inclusive coordinates for the indexed FASTA.
reference_windows <- function(fasta,chrom,start,width) {
    ranges <- GenomicRanges::GRanges(chrom,IRanges::IRanges(start+1L,width=width))
    seq <- Rsamtools::scanFa(fasta,param=ranges)
    stopifnot(all(BiocGenerics::width(seq)==width))
    seq
}

# Rows are loci. Each contributes a left flank, core and right flank.
window_ranges <- function(loci) {
    rbindlist(lapply(seq_len(nrow(windows)),function(i)
        loci[,.(locus,chrom,part=windows$part[i],start=span_start+windows$start[i],
                end=span_start+windows$end[i])]))
}
