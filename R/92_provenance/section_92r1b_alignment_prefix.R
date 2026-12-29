# 92_provenance/section_92r1b_alignment_prefix.R
# Did the early 200,000-record diagnostic keep only first mates?
# Unit  coordinate-sorted alignment, both mates or first mates separately
# Inputs  92r1 laboratory BAM paths and random read-1 length tables
# Outputs  92_provenance/tables/read_scope/{prefix_all,prefix_lengths,full_length}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r1b_alignment_prefix.R
# Historical diagnostic. A coordinate prefix overrepresents early loci.

suppressPackageStartupMessages({library(data.table);library(Rsamtools)})
setDTthreads(1L)
source("shared/precision.R")
out <- "92_provenance/tables/read_scope"
samples <- fread(file.path(out,"libraries.tsv"))
lengths <- fread(file.path(out,"lengths.tsv"))
n <- 200000L

# 92r1b.1  Reopen the start of each BAM with both mates present -----------
# The early log retained the chosen BAMs and summary values but no
# command line. Keep both this literal prefix and the read-1 prefix
# from 92r1 to distinguish the two possible selections.
prefix <- function(path) {
    reader <- BamFile(path,yieldSize=n,index=character())
    open(reader)
    on.exit(close(reader))
    p <- ScanBamParam(what=c("rname","qwidth","isize","mapq","flag"))
    y <- as.data.table(scanBam(reader,param=p)[[1L]])
    y[is.na(qwidth),qwidth:=1L]
    stopifnot(nrow(y)==n)
    y
}
records <- setNames(lapply(samples$path,prefix),samples$file)
data <- rbindlist(records,idcol="file")
summary <- data[,.(n=.N,low=mean(mapq<10L),read1=sum(bitwAnd(flag,64L)!=0L),
          positive=sum(isize>0L),long=sum(isize>500L),short=sum(isize>0L & isize<120L)),by=file]
sizes <- data[,.(n=.N),by=.(file,qwidth)]
sizes[,fraction:=n/sum(n),by=file]
print(summary)
write_precise(summary,file.path(out,"prefix_all.tsv"))
write_precise(sizes,file.path(out,"prefix_lengths.tsv"))
write_precise(data[,.N,by=.(file,rname)],file.path(out,"prefix_chromosomes.tsv"))

# 92r1b.2  Separate the stated full-length fractions from their display ---
# For the random draw the narrative added the two most common full-length
# fractions at their printed precision. Compare the unrounded sum and
# the verifier's broader union of 100–101 and 150–151 bp ranges.
full <- lengths[sample=="random",{
    longest <- max(qwidth)
    profile <- fraction[qwidth %in% c(longest-1L,longest)]
    list(max_bp=longest,assay_sum=sum(profile),displayed=sum(round(profile,3)),
         either_length=sum(fraction[qwidth %in% c(100,101,150,151)]))
},by=file]
print(full)
write_precise(full,file.path(out,"full_length.tsv"))
cat("Saved both prefix and length comparisons under",out,"\n")
