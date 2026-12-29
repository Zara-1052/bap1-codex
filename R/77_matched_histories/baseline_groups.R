# 77_matched_histories/baseline_groups.R
# A history is the early/late classification of the same external
# interval source. The rank direction is set before estimating DNA.
source("74_tet_reads/paired_contrasts.R")
source("74_tet_reads/strand_baselines.R")
history_tables <- "77_matched_histories/tables"
paired_histories <- function() {
  data.frame(late=c("pc_late","pc_late","pc_late_p7_0","frank_late","gc_late","gc_late_pc_late"),
             other=c("pc_early","pc_both","pc_late_p7_2","frank_early","gc_early","gc_late_pc_neither"))
}
history_keys <- c("chrom","group","window","stratum")
history_names <- unique(unlist(paired_histories(),use.names=FALSE))
# Add an entire observation vector into exactly one of 64 cells.
# Return zero totals for empty bins, not zero fractions.
state_sum <- function(x,bin) {
  x <- as.matrix(x)
  result <- matrix(0,64L,ncol(x),dimnames=list(NULL,colnames(x)))
  if (!length(bin)) return(result)
  partial <- rowsum(x,bin,reorder=FALSE)
  result[as.integer(rownames(partial))+1L, ] <- partial
  result
}
# Map each laboratory dyad onto the two possible reference strata.
# A dyad with two observed P7 strands splits its vote equally.
lab_bins <- function(i,state,represented,lab) {
  j <- (i+1L)%/%2L
  take <- lab$common[j]
  j <- j[take]
  bin <- state[i[take]]
  w <- 1/represented[j]
  stopifnot(all(is.finite(w)),sum(w)==length(unique(j)))
  ordered <- aperm(lab$milli[j, , ,drop=FALSE],c(1,3,2))
  dim(ordered) <- c(length(j),32L)
  colnames(ordered) <- as.vector(rbind(paste0("lib",0:15,"_m"),paste0("lib",0:15,"_h")))
  n <- state_sum(w,bin)
  # Laboratory input units are thousandths. Keep the archived
  # weighted sum in percent for each of the sixteen measured pools.
  total <- state_sum(ordered*w,bin)/10
  data.frame(n=n[,1],total)
}
