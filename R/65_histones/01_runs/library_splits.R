# 65_histones/01_runs/library_splits.R
# Each unordered 4+4 split appears once, with the first measured
# library in set A. Return the signed and absolute correlations.
# The first test logs each group mean. The second averages log counts.
split_four <- function(X,targets,log_first=FALSE) {
  stopifnot(ncol(X)==8L,!anyNA(X),nrow(X)==nrow(targets))
  group_a <- combn(1:8,4L,simplify=FALSE)
  group_a <- Filter(function(a) 1L %in% a,group_a)
  names <- colnames(X)
  transformed <- if (log_first) log2(X+1) else X
  average <- function(i) {
    value <- rowMeans(transformed[,i,drop=FALSE])
    if (log_first) value else log2(value+1)
  }
  compare <- function(a) {
    b <- setdiff(1:8,a)
    delta <- average(a)-average(b)
    correlations <- vapply(targets,function(fold) cor(delta,fold),0)
    data.frame(groupA=paste(names[a],collapse="+"),groupB=paste(names[b],collapse="+"),
       reference=all(startsWith(names[a],"ctrl")),as.list(correlations),check.names=FALSE)
  }
  d <- do.call(rbind,lapply(group_a,compare))
  stopifnot(nrow(d)==35L,sum(d$reference)==1L)
  d
}

# Orient the higher-agreement side as the inferred mutant group.
# Absolute order chooses the best labeling, independent of whether
# column A happens to contain ctrl1.
rank_splits <- function(signed,run,n) {
  d <- signed[order(-abs(signed$r)),]
  data.frame(run,rank=seq_len(nrow(d)),windows=n,abs_r=abs(d$r),signed_r=d$r,
      grouped_as_mut=ifelse(d$r>0,d$groupA,d$groupB),
      grouped_as_ctrl=ifelse(d$r>0,d$groupB,d$groupA),
      r_of_genotype_split=-d$r[d$reference])
}
