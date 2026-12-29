# 67_snp_blocks/section_67j5_peak_resampling.R
# Are gains enriched compared with windows with a similar number of tested peaks?
# Unit    One occupied megabase in each of four regions and one matched reference draw.
# Inputs  67j3 autosomal full-peak counts.
# Outputs 67_snp_blocks/tables/{peak_resampling.tsv,matched_windows.tsv.gz,matched_shares.tsv.gz}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67j5_peak_resampling.R

source("shared/formats.R")
source("shared/precision.R")
out <- "67_snp_blocks/tables"
windows <- read.delim(file.path(out,"ub_diffbind_window_shares.tsv.gz"))
regions <- data.frame(lo=c(46,49,32,69),hi=c(69,69,44,72))
replicates <- 2000L
np <- reticulate::import("numpy",convert=FALSE)
data.table::setDTthreads(1L)

# 1. Compare with windows outside the extended Cre region. A bin
# with k tested peaks matches any reference bin with k±1 peaks.
reference <- subset(windows,!(chrom=="chr8" & mb>=30L & mb<72L))
print(subset(windows,chrom=="chr8" & mb>=49L & mb<69L))
draws <- summaries <- values <- list()
for (i in seq_len(nrow(regions))) {
  lo <- regions$lo[i]
  hi <- regions$hi[i]
  x <- subset(windows,chrom=="chr8" & mb>=lo & mb<hi)
  candidates <- lapply(x$n,function(n) which(abs(reference$n-n)<=1L))
  keep <- lengths(candidates)>0L
  cat(lo,"to",hi,sum(keep),"matched of",nrow(x),"occupied windows\n")

  # 2. Reinitialize the same stream for each region. Draw one reference
  # per matched window, in order and with replacement. Convert to
  # one-based indices within the pool of candidates for that window.
  rng <- np$random$default_rng(3L)
  sizes <- rep(lengths(candidates)[keep],replicates)
  offsets <- as.integer(array_from_file(rng$integers(sizes)))+1L
  index <- rep(seq_len(sum(keep)),replicates)
  selected <- unlist(candidates[keep],use.names=FALSE)
  start <- cumsum(lengths(candidates)[keep])-lengths(candidates)[keep]
  chosen <- selected[start[index]+offsets]
  draw <- rep(seq_len(replicates)-1L,each=sum(keep))
  draws[[i]] <- data.frame(lo,hi,draw,source_mb=x$mb[keep][index],
                            chrom=reference$chrom[chosen],mb=reference$mb[chosen])

  # 3. Combine the counts before dividing. Include ties in the upper
  # tail with no pseudocount, as in the historical comparison.
  numerator <- rowsum(reference$up[chosen],draw,reorder=FALSE)[,1]
  total <- rowsum(reference$n[chosen],draw,reorder=FALSE)[,1]
  fraction <- numerator/total
  observed <- sum(x$up)/sum(x$n)
  values[[i]] <- data.frame(lo,hi,draw=seq_len(replicates)-1L,numerator,total,fraction)
  summaries[[i]] <- data.frame(lo,hi,occupied=nrow(x),matched=sum(keep),up=sum(x$up),n=sum(x$n),
     share=observed,reference_up=sum(reference$up),reference_n=sum(reference$n),
     reference_share=sum(reference$up)/sum(reference$n),mean=mean(fraction),
     lower=quantile(fraction,.025),upper=quantile(fraction,.975),p=mean(fraction>=observed),row.names=NULL)
}
summary <- do.call(rbind,summaries)
print(summary)
write_precise(summary,file.path(out,"peak_resampling.tsv"))
write_precise(do.call(rbind,draws),file.path(out,"matched_windows.tsv.gz"))
write_precise(do.call(rbind,values),file.path(out,"matched_shares.tsv.gz"))
cat("Saved occupied-window draws and enclosing regions to",out,"\n")
