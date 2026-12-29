# 29_contacts/section_29n04_favored_pairs.R
# When Hi-C favors one side consistently, which partner better resembles the center?
# Unit    a central bin within one lag band, contact rule and boundary stratum
# Inputs  29n01 split measurements and 29n02 geometry and preferred side
# Outputs 29_contacts/tables/ neighbor_contrasts.rds, neighbor_pair_counts.tsv
# Working directory research/R
# Rscript 29_contacts/section_29n04_favored_pairs.R

library(data.table)
setDTthreads(1L)
source("29_contacts/neighbor_measures.R")
signals <- c("A0_diff","A1_diff","P_wt")

# 29n04.1  Determine whether a preferred contact crosses a control boundary ----
# When one candidate crosses a boundary and one stays on the same
# side as the center, record which one was preferred. All comparisons
# require the strong, replicated direction from 29n02.
categories <- function(choice,j) {
  strong <- choice$strong[,j,drop=FALSE]
  r <- choice$boundary_right[,j,drop=FALSE]
  l <- choice$boundary_left[,j,drop=FALSE]
  prefer_right <- choice$observed[,j,drop=FALSE]>0
  same <- (prefer_right & !r) | (!prefer_right & !l)
  masks <- list(all=strong,both_same=strong & !l & !r,
                one_same_preferred=strong & (l!=r) & same,
                one_across_preferred=strong & (l!=r) & !same,both_across=strong & l & r)
  stopifnot(all(Reduce("+",masks[-1L])==strong))
  masks
}

# 29n04.2  Compare independent halves of the adult libraries ----
# A0 at the partner requires B at the center. A1 uses A. For the
# separate P12 control question compare with the mean across adult
# halves, preserving the original float32 storage. For each center
# average over eligible distances before pooling it with other centers.
pair_values <- function(sites,partners,choice,label,method_id) {
  columns <- distance_sets[[label]]-1L
  masks <- categories(choice,columns)
  preferred_right <- choice$observed[,columns,drop=FALSE]>0
  outcomes <- list()
  for (signal in signals) {
    y <- switch(signal,A0_diff=sites$me3_b_d,A1_diff=sites$me3_a_d,
                P_wt=float32((sites$me3_a_d+sites$me3_b_d)/2))
    left <- partners[[signal]]$left[,columns,drop=FALSE]
    right <- partners[[signal]]$right[,columns,drop=FALSE]
    favored <- ifelse(preferred_right,right,left)
    other <- ifelse(preferred_right,left,right)
    gain <- abs(favored-y)
    loss <- abs(other-y)
    for (category in names(masks)) {
      include <- masks[[category]]
      n <- rowSums(include)
      retained <- n>0L
      if (!any(retained)) next
      average <- function(values) rowSums(ifelse(include,values,0))[retained]/n[retained]
      outcomes[[paste(signal,category)]] <- data.table(method=method_id,chrom=sites$chrom[retained],
         band=label,category=category,signal=signal,landmark=sites$landmark[retained],
         n=as.integer(n[retained]),focal=y[retained],favored=average(favored),other=average(other),
         favored_sq=average(favored^2),other_sq=average(other^2),
         favored_closer=average(gain<loss),other_closer=average(gain>loss))
    }
  }
  rbindlist(outcomes)
}
sites <- focal[chrom=="chr1"]
test <- pair_values(sites,neighbor_values("chr1",sites$bin),directions[["chr1 P13_ice_ctrl"]],"2_4","P13_ice_ctrl")
print(head(test))

# 29n04.3  Keep the spacing and boundary definitions distinct ----
pairs <- list()
for (chr in grid$chrom) {
  sites <- focal[chrom==chr]
  neighbors <- neighbor_values(chr,sites$bin)
  for (method_id in sources$method) for (label in names(distance_sets)) {
    choice <- directions[[paste(chr,method_id)]]
    pairs[[paste(chr,method_id,label)]] <- pair_values(sites,neighbors,choice,label,method_id)
  }
  cat("Compared equidistant partners on",chr,"\n")
}
comparisons <- rbindlist(pairs)
stopifnot(!anyDuplicated(comparisons,by=c("landmark","method","band","category","signal")))
totals <- comparisons[,.(n=.N,n_pairs=sum(n)),by=.(chrom,method,band,category,signal)]
fwrite(totals,file.path(neighbor_directory,"neighbor_pair_counts.tsv"),sep="\t")
saveRDS(comparisons,file.path(neighbor_directory,"neighbor_contrasts.rds"))
cat("Saved",nrow(comparisons),"central-bin summaries in",neighbor_directory,"\n")
