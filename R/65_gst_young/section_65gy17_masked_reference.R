# 65_gst_young/section_65gy17_masked_reference.R
# How much sequence is actually available as background for the early GST libraries?
# Unit    An autosomal base in the alignment reference or a sampled read-one span.
# Inputs  04a sequence lengths and packed masks, 65ga01 BAMs and 65gy04 adult peaks.
# Outputs 65_gst_young/tables/ adult_visible_bases.tsv.gz, mask_totals.tsv,
#         alignment_queries.tsv and alignment_mask_summary.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_young/section_65gy17_masked_reference.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(Rsamtools)
  library(dplyr)
})
source("shared/dyad_counts.R")
source("65_gst_runs/input_tables.R")
source("65_gst_runs/indexed_reads.R")
lib <- gst_libraries()
sizes <- read.delim("04_reference/tables/sequence.tsv")
lengths <- sizes[sizes$chrom %in% autosomes,]
peaks <- read_gst("fc_counts.rds",young_tables)$regions
seed <- 20261219L
n <- 20L
query_width <- 200000L
margin <- 5000000L

# 1. A BAM header names the Bowtie2 index. Check whether actual
# read spans avoid stretches of masked sequence. Use one P13 and one
# adult control and advance the same generator between libraries.
ids <- c("P13_ctrl1","a250917_ctrl1")
path <- lib$bam[match(ids,lib$lib)]
stopifnot(length(path)==2,!anyNA(path))
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
queries <- list()
for (i in seq_along(path)) for (chr in autosomes) {
  limit <- lengths$length[lengths$chrom==chr]
  a <- as.integer(array_from_file(rng$integers(margin,as.integer(limit-margin),n)))
  queries[[paste(i,chr)]] <- data.frame(lib=ids[i],chrom=chr,start0=a,end=a+query_width)
}
all <- bind_rows(queries)
print(head(all))

# 2. A CIGAR deletion or reference skip consumes reference bases.
# Include that span when computing the fraction of Ns under a read.
# The study sampled by query, so a pair in two queries counts twice.
reads <- list()
for (i in seq_along(path)) {
  q <- all[all$lib==ids[i],]
  windows <- GRanges(q$chrom,IRanges(q$start0+1L,q$end))
  records <- query_reads(path[i],windows,c("flag","pos","mapq","cigar"))
  parts <- lapply(seq_along(records),function(k) {
    r <- records[[k]]
    use <- bitwAnd(r$flag,0x42L)==0x42L & bitwAnd(r$flag,0x900L)==0L & r$mapq>=15
    size <- GenomicAlignments::cigarWidthAlongReferenceSpace(r$cigar[use])
    data.frame(query=rep(which(all$lib==ids[i])[k],length(size)),a=r$pos[use]-1L,b=r$pos[use]-1L+size)
  })
  reads[[i]] <- bind_rows(parts)
}
spans <- bind_rows(reads)
spans$chrom <- all$chrom[spans$query]
spans$visible <- NA_integer_
peaks$visible <- NA_integer_

# 3. The chapter 04 mask stores each known base in one bit. Count
# visible bases by subtracting cumulative totals at the half-open
# boundaries. Compare region footprints with the sampled alignments.
for (chr in autosomes) {
  mask <- read_visibility(chr)
  select_peaks <- which(peaks$chrom==chr)
  select_reads <- which(spans$chrom==chr)
  a <- c(peaks$a[select_peaks],spans$a[select_reads])
  b <- c(peaks$b[select_peaks],spans$b[select_reads])
  n_known <- visibility_counts(mask,a,b)
  peaks$visible[select_peaks] <- n_known[seq_along(select_peaks)]
  spans$visible[select_reads] <- n_known[length(select_peaks)+seq_along(select_reads)]
  cat(chr,length(select_peaks),"adult regions and",length(select_reads),"read spans\n")
}
stopifnot(!anyNA(spans$visible),!anyNA(peaks$visible))
all$sampled <- tabulate(spans$query,nbins=nrow(all))
masked <- 2*spans$visible<spans$b-spans$a
all$mostly_n <- tabulate(spans$query[masked],nbins=nrow(all))
checks <- all %>% group_by(lib) %>% summarise(read1=sum(sampled),mostly_n=sum(mostly_n),.groups="drop")
print(checks)
peaks$width <- peaks$b-peaks$a
peaks$lab_up <- peaks$FDR<threshold & peaks$Fold>0
targets <- peaks$lab_up
total <- data.frame(collection=c("autosomes","adult","lab_up"),
     bp=c(sum(lengths$length),sum(peaks$width),sum(peaks$width[targets])),
     nonN=c(sum(lengths$length-lengths$N_historical),sum(peaks$visible),sum(peaks$visible[targets])))
total$N <- total$bp-total$nonN
print(total)
write_precise(peaks[,c("rid","chrom","a","b","lab_up","width","visible")],
              file.path(young_tables,"adult_visible_bases.tsv.gz"))
write_precise(total,file.path(young_tables,"mask_totals.tsv"))
write_precise(all,file.path(young_tables,"alignment_queries.tsv"))
write_precise(checks,file.path(young_tables,"alignment_mask_summary.tsv"))
cat("Saved mask sizes and sampled alignments in",young_tables,"\n")
