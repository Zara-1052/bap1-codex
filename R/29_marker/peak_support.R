# 29_marker/peak_support.R
# Resolve which combinations of library peaks can generate a given
# released autosomal set. The count unit is one library at each base.
source("29_marker/peak_coverage.R")

# At each distinct boundary, store the libraries covering the base to
# its right. Sorting ties together makes the BED ends exclusive. Within
# a library, overlapping peaks count once even when they touch.
membership_grid <- function(libraries) {
  merged <- lapply(libraries,function(b) joint_spans(b[chrom %in% autos]))
  edges <- rbindlist(lapply(merged,function(x) {
    rbind(x[,.(chrom,position=start)],x[,.(chrom,position=end)])
  }))
  edges <- unique(edges)
  edges[,ordinal:=match(chrom,autos)]
  setorder(edges,ordinal,position)
  observed <- vapply(merged,function(x) {
    first <- edges[x,on=c(chrom="chrom",position="start"),which=TRUE]
    last <- edges[x,on=c(chrom="chrom",position="end"),which=TRUE]
    counts <- cumsum(tabulate(first,nrow(edges))-tabulate(last,nrow(edges)))
    stopifnot(all(counts %in% 0:1))
    counts==1L
  },logical(nrow(edges)))
  stopifnot(!any(observed[!duplicated(edges$chrom,fromLast=TRUE),]))
  list(edges=edges,observed=observed)
}

# A segment continues across a change of contributing libraries as
# long as support stays above the caller's cutoff. The last edge of
# every chromosome has zero support, so no segment can cross to the next.
supported_peaks <- function(grid,selected,threshold,minimum=1L) {
  support <- rowSums(grid$observed[,selected,drop=FALSE])
  step <- diff(c(FALSE,support>=threshold))
  first <- which(step==1L)
  last <- which(step== -1L)
  e <- grid$edges
  stopifnot(identical(e$chrom[first],e$chrom[last]))
  peaks <- data.table(chrom=e$chrom[first],start=e$position[first],end=e$position[last])
  peaks[end-start>=minimum]
}

# Enumerate subsets in the original order of binary inclusion patterns.
# The one-based selection refers to the rows AFTER sorting by replicate.
# It may differ from the actual replicate identifiers in the sheet.
scan_support <- function(grid,target,tag) {
  n <- ncol(grid$observed)
  patterns <- if (tag=="ub") seq_len(2^n-1L) else 2^n-1L
  widths <- if (tag=="ub") c(1L,150L,201L) else c(1L,150L,200L,201L)
  results <- list()
  for (pattern in patterns) {
    selected <- which(as.logical(intToBits(pattern)[seq_len(n)]))
    rules <- if (tag=="ub") seq_len(min(4L,length(selected))) else 2L
    for (rule in rules) {
      peaks <- supported_peaks(grid,selected,rule)
      same <- posted(peaks,target)
      eligible <- lapply(widths,function(cutoff) peaks$end-peaks$start>=cutoff)
      test <- data.table(selection=paste(selected,collapse=","),n_libraries=length(selected),
        threshold=rule,minimum=widths,reported=nrow(target),
        rebuilt=vapply(eligible,sum,integer(1L)),exact=vapply(eligible,function(z) sum(z & same),integer(1L)))
      test[,missed:=reported-exact]
      test[,extra:=rebuilt-exact]
      test[,errors:=missed+extra]
      results[[length(results)+1L]] <- test
    }
  }
  rbindlist(results)
}
