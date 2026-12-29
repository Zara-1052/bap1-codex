# 28_specificity/selection_changes.R
# Relate a decision in one release to the same peak and draw in another.
# Quiet windows can move when a single start becomes newly available.
# Count draws with conserved membership and genomic addresses separately.

# For each original row, find its counterpart in the other release.
# Peak IDs use the ordered coordinate list for each universe. The quiet
# and binomial tables add a draw number, starting at zero.
draw_mapping <- function(a,b,kind) {
  before <- a[,.(chrom,start,end)]
  after <- b[,.(chrom,start,end)]
  if (kind=="peaks") {
    stopifnot(identical(as.data.frame(before),as.data.frame(after)))
    return(list(after=seq_len(nrow(a)),same=rep(TRUE,nrow(a))))
  }
  before[,c("peak","draw"):=a[,.(peak,draw)]]
  after[,c("peak","draw"):=b[,.(peak,draw)]]
  stopifnot(!anyDuplicated(before,by=c("peak","draw")),!anyDuplicated(after,by=c("peak","draw")))
  index <- after[before,on=c("peak","draw"),which=TRUE]
  same <- !is.na(index) & before$chrom==after$chrom[index] &
       before$start==after$start[index] & before$end==after$end[index]
  list(after=index,same=same)
}

# Decode one ranked tail. The bits are positions within the eligible
# subset. The returned IDs refer to rows in the complete 28d table.
tail_ids <- function(population,weighting="tail",index=1L) {
  packed <- population[[weighting]][[index]]
  flag <- which(rawToBits(packed)==as.raw(1))
  population$rows[flag]
}

# For one ordered pair of sets, report retained, removed and gained
# assignments. A draw retained at a new address contributes to moved.
selection_change <- function(mapping,before,after) {
  shared <- mapping$after[before] %in% after
  n <- sum(shared)
  conserved <- sum(mapping$same[before[shared]])
  c(before=length(before),after=length(after),lost=length(before)-n,
    gained=length(after)-n,retained=n,unchanged_address=conserved,moved=n-conserved)
}

# Compare the 72 tails of a single weighting scheme. Packets follow
# rank, selection dates, direction and tail fraction, in that order.
# Express the second set in the right array once, before all ranks.
rank_changes <- function(mapping,left,right,scheme) {
  row_map <- match(mapping$after[left$rows],right$rows)
  spatial_match <- mapping$same[left$rows]
  a <- left[[scheme]]
  b <- right[[scheme]]
  stopifnot(length(a)==72L,length(b)==72L)
  values <- vapply(seq_along(a),function(j) {
    first <- which(rawToBits(a[[j]])==as.raw(1))
    second <- rawToBits(b[[j]])==as.raw(1)
    retained <- first[which(second[row_map[first]])]
    n <- length(retained)
    same <- sum(spatial_match[retained])
    c(before=length(first),after=sum(second),lost=length(first)-n,
      gained=sum(second)-n,retained=n,unchanged_address=same,moved=n-same)
  },integer(7L))
  as.data.table(t(values))
}

# Unlike ranked tails, a replicated band test has explicit integer
# positions for both the observed peak and the matched null. Retain
# the identities of all observed peaks that switch sides.
band_changes <- function(left,right,maps,group) {
  kind <- sub(" .*","",group)
  a <- left[[group]]$band
  b <- right[[group]]$band
  stopifnot(identical(names(a),names(b)))
  counts <- ids <- list()
  for (test in names(a)) {
    for (set in c("peaks","reference")) {
      source <- if (set=="peaks") "peaks" else group
      address <- if (set=="peaks") "peaks" else kind
      before <- left[[source]]$rows[a[[test]][[set]]]
      after <- right[[source]]$rows[b[[test]][[set]]]
      key <- paste(test,set)
      counts[[key]] <- cbind(test=test,set=set,as.data.table(as.list(selection_change(maps[[address]],before,after))))
      if (set=="peaks") {
        entering <- setdiff(after,before)
        leaving <- setdiff(before,after)
        if(length(entering)+length(leaving)) ids[[test]] <- data.table(test=test,
          peak=c(entering,leaving)-1L,transition=rep(c("enter","leave"),c(length(entering),length(leaving))))
      }
    }
  }
  list(counts=rbindlist(counts),ids=rbindlist(ids))
}
