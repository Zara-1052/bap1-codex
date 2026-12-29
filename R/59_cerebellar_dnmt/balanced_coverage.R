# 59_cerebellar_dnmt/balanced_coverage.R
# Two different matching units, a measured CpG or a measured strand.
# In either case the target is common support across all four sparse
# libraries. The two normal references have no role as genotype replicates.
source("59_cerebellar_dnmt/sparse_comparisons.R")
balance_folder <- "59_cerebellar_dnmt/strata"
motif_groups <- c("gain","stable","loss")
matching_terms <- c("T","He_dyad","He_placed")
read_strata <- function(chr) readRDS(file.path(balance_folder,paste0(chr,".rds")))
# Return an ordered table at the chosen measurement unit. A strand
# on the reverse side takes the complementary word before matching.
strand_bins <- function(d,j,p,he,scores,flank_gc) {
  eligible <- rowSums(is.finite(he))==2 & rowSums(is.finite(p[,j,]))>0
  i <- which(eligible)
  value <- p[i,j,]
  covered <- is.finite(value)
  reference <- he[i,]
  baseline <- rowMeans(reference)
  code <- d$code[i]
  masked <- reference
  masked[!covered] <- NA_real_
  # Round in tenths of the percentage scale before floor. In
  # particular a value of 100 belongs to the final bin, number 9.
  bin <- pmin(9L,floor(round((baseline/10)*1e6)/1e6))
  index <- flank_gc[code+1L]*10L+bin
  level <- cbind(T=rowMeans(value,na.rm=TRUE),He_dyad=baseline,He_placed=rowMeans(masked,na.rm=TRUE))
  stopifnot(all(index>=0 & index<70),all(is.finite(level)))
  # Read plus then minus at each site, preserving both if observed.
  location <- which(t(covered),arr.ind=TRUE)
  row <- location[,2]
  strand <- location[,1]
  word <- code[row]
  minus <- strand==2L
  word[minus] <- scores$comp[word[minus]+1L]
  raw <- value[cbind(row,strand)]
  ref <- reference[cbind(row,strand)]
  oriented <- cbind(T=raw,He_dyad=baseline[row],He_placed=ref,centered=raw-baseline[row])
  stopifnot(all(is.finite(oriented)),length(word)==sum(covered))
  list(level=list(site=i,key=index,value=level),motif=list(site=i[row],side=strand-1L,key=word,value=oriented))
}
# Bins with no observation still have a row for every study and
# chromosome. This matters when a chromosome is later omitted.
stratum_totals <- function(entry,selected,width) {
  z <- entry$value[selected,,drop=FALSE]
  terms <- c("n",colnames(z))
  result <- matrix(0,width,length(terms),dimnames=list(NULL,terms))
  if (nrow(z)) {
    counts <- rowsum(cbind(n=1,z),entry$key[selected],reorder=FALSE)
    result[as.integer(rownames(counts))+1L,] <- counts
  }
  stopifnot(sum(result[,"n"])==sum(selected))
  result
}
