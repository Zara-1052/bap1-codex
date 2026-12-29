# 64_atac/section_64r2_chr8.R
# How much of the ATAC regional clustering can be flagged by the later ancestry screens?
# Unit    A called full peak and the 2 Mb bin containing its left edge.
# Inputs  64p complete lab test and regional results, 64r Cre overlap and 67 genome screen.
# Outputs 64_atac/regional/{ancestry_flags.tsv.gz,mask_effects.tsv,ancestry_bins.tsv,
#         chr8_boundaries.tsv}. This is an exploratory follow-up.
# From research/R run   Rscript 64_atac/section_64r2_chr8.R

source("shared/precision.R")
folder <- "64_atac/regional"
peak <- read.delim(file.path(folder,"peak_bins.tsv.gz"))
assay <- read.delim(file.path(folder,"cre_membership.tsv.gz"))
regional <- read.delim(file.path(folder,"regional_bins_2Mb.tsv"))
ranges <- read.delim("67_snp_blocks/genome/selected_ranges.tsv")
data.table::setDTthreads(1L)
stopifnot(identical(peak$rid,assay$rid),identical(peak$Peak_Chr,assay$chr),
          all(peak$Peak_Start==assay$start),all(peak$Peak_End==assay$end))

# 1. Flag actual overlaps with either set of selected windows.
# Then ask what happens if chromosome 8 between 30 and 72 Mb,
# including gaps in those tests, is all treated as uncertain.
# The original 28–30 Mb cluster motivates an even wider example.
other <- data.frame(method=c("chr8_30_72","chr8_28_72"),chrom="chr8",
                    start_mb=c(30,28),end_mb=72)
windows <- rbind(ranges[names(other)],other)
write_precise(windows,file.path(folder,"chr8_boundaries.tsv"))
flags <- data.frame(rid=peak$rid,chr=peak$Peak_Chr,start=peak$Peak_Start,end=peak$Peak_End,
                    call=peak$sig,up=peak$up,down=peak$dn,cre=assay$cre)
for (method in unique(windows$method)) {
  segments <- windows[windows$method==method,]
  flag <- rep(FALSE,nrow(flags))
  for (i in seq_len(nrow(segments))) {
    segment <- segments[i,]
    inside <- with(flags,chr==segment$chrom & start<segment$end_mb*1e6 & end>segment$start_mb*1e6)
    flag <- flag | inside
  }
  flags[[method]] <- flag
}

# 2. The historical clustering null assigns by start. Preserve
# its decisions and compare call density without testing again
# on the same data. Unscreened sparse bins are marked separately.
key <- paste(regional$Peak_Chr,regional$bin)
stopifnot(!anyDuplicated(key))
j <- match(paste(flags$chr,peak$bin2),key)
flags$tested <- !is.na(j)
flags$cluster <- !is.na(j) & regional$perm_q[j]<.05
write_precise(flags,file.path(folder,"ancestry_flags.tsv.gz"))
print(table(flags$tested,flags$cluster,flags$call))

# 3. Count both flagged and unflagged regions. Keep FDR and bin
# selection fixed. This measures sensitivity of an existing claim,
# without treating individual peaks or neighboring bins as replicates.
summaries <- list()
for (mask in c("cre",unique(windows$method))) {
  selected <- flags[[mask]]
  for (inside in c(TRUE,FALSE)) {
    rows <- selected==inside
    n_call <- sum(flags$call[rows])
    summaries[[paste(mask,inside)]] <- data.frame(mask,inside,regions=sum(rows),
      called=n_call,up=sum(flags$up[rows]),down=sum(flags$down[rows]),
      in_clusters=sum(flags$cluster[rows] & flags$call[rows]),
      clustered_bins=length(unique(j[rows & flags$cluster])),
      overlap_cre=sum(rows & flags$call & flags$cre),
      fraction_called=n_call/sum(rows),fraction_up=sum(flags$up[rows])/n_call)
  }
}
totals <- do.call(rbind,summaries)
print(totals)
write_precise(totals,file.path(folder,"mask_effects.tsv"))
counts <- aggregate(flags[c("call","cre","audit","review","chr8_30_72","chr8_28_72")],
                    list(bin_key=paste(flags$chr,peak$bin2)),sum)
k <- match(key,counts$bin_key)
stopifnot(!anyNA(k),all(counts$call[k]==regional$up+regional$dn))
bins <- cbind(regional,counts[k,-1])
print(head(bins[c("Peak_Chr","start_Mb","n","call","cre","audit","review","chr8_30_72")],10))
write_precise(bins,file.path(folder,"ancestry_bins.tsv"))
cat("Saved descriptive coverage under all ancestry boundaries in",folder,"\n")
