# 59_cerebellar_dnmt/filter_regions.R
# Connect the raw filter diagnostic to the full common genomic grid.
# A site need not appear in the released Gabel file to enter this test.
source("59_cerebellar_dnmt/sparse_comparisons.R")
source("59_cerebellar_dnmt/alignment_inputs.R")
cutoffs <- c(none=4L,run3=3L,any3=2L,any1=1L)
filter_groups <- c("gain","stable","gain_KR","gain_Aclow","loss")
filter_metrics <- c("T","A","A_centered","A_net","A21","A21_net","aligned","opposed")
# Classify all exact assembly matches, including any position unseen
# in the deposited summary. Catch a missing population before filtering.
raw_grid <- function(chr) {
  panel <- word_population(chr)
  valid <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))[panel$sub]
  tags <- matrix(0L,length(valid),4,dimnames=list(NULL,age_screens))
  counts <- list()
  for (screen in age_screens) {
    groups <- dnmt_masks(panel,screen)
    for (j in seq_along(groups)) {
      flag <- groups[[j]]
      keep <- flag[panel$region]
      tags[keep,screen] <- tags[keep,screen]+bitwShiftL(1L,j-1L)
      counts[[length(counts)+1L]] <- data.frame(group=names(groups)[j],screen,
            windows=sum(flag),grid=sum(keep),exact=sum(keep & valid))
    }
  }
  i <- panel$sub[valid]
  list(pos=panel$grid[i],index=i,tags=tags[valid,,drop=FALSE],code=panel$code[valid],
       near=panel$shift[valid],counts=dplyr::bind_rows(counts))
}
check_raw_calls <- function(calls,qc) {
  stopifnot(all(calls$strand %in% 0:1),all(calls$m %in% 0:1),all(calls$filter %in% 0:3),
            !anyDuplicated(calls[c("fragment","pos")]))
  stopifnot(all(calls$filter==calls$filter[match(calls$fragment,calls$fragment)]))
  total <- tabulate(calls$filter+1L,4)
  mcg <- tabulate(calls$filter[calls$m==1]+1L,4)
  stopifnot(all(total==qc$cg[match(0:3,qc$filter)]),all(mcg==qc$mcg[match(0:3,qc$filter)]))
}
# Count the protected and total calls at each position by strand
# and mutually exclusive filter class. Use the full denominator
# from the deposited release for the reverse coverage comparison.
filter_array <- function(calls,positions) {
  index <- match(calls$pos,positions)
  found <- which(!is.na(index))
  row <- sort(unique(index[found]))
  n <- length(row)
  code <- match(index[found],row)+n*(calls$strand[found]+2L*calls$filter[found])
  modified <- tabulate(code[calls$m[found]==1],8L*n)
  depth <- tabulate(code,8L*n)
  x <- array(c(modified,depth),c(n,2,4,2),
         dimnames=list(NULL,c("plus","minus"),0:3,c("m","n")))
  stopifnot(sum(modified)==sum(calls$m[found]),sum(depth)==length(found),all(modified<=depth))
  list(row=row,counts=x)
}
# Removing classes 3, 2–3 and 1–3 gives the run, any-three and
# any-one tests. The original pair index does not set a CpG weight.
filtered_positions <- function(x,cut) {
  counts <- matrix(0,nrow(x),2)
  m <- depth <- counts
  for (k in seq_len(cut)) {
    m <- m+matrix(x[,,k,"m"],nrow(x),2)
    depth <- depth+matrix(x[,,k,"n"],nrow(x),2)
  }
  removed <- rowSums(x[,,,"n",drop=FALSE])-rowSums(depth)
  list(depth=depth,m=m,removed=removed,rate=100*m/depth)
}
release_overlap <- function(sample,label,placed,released,rows) {
  raw <- placed$depth
  old <- matrix(released[rows,,"n",drop=FALSE],nrow(raw),2)
  original <- matrix(released[rows,,"m",drop=FALSE],nrow(raw),2)
  both <- raw==1 & old==1
  data.frame(sample,filter=label,raw=sum(raw>0),geo=sum(released[,,"n"]>0),
       shared=sum(raw>0 & old>0),unit_both=sum(both),agree=sum(both & placed$m==original))
}
# A dyad is touched by the rule whenever even one contributing
# fragment disappears. An absent dyad loses every observed call.
filter_support <- function(tags,sample,label,placed) {
  present <- rowSums(placed$depth)>0L
  rows <- list()
  for (group in filter_groups) for (screen in age_screens) {
    i <- which(dnmt_member(tags,group,screen))
    rows[[length(rows)+1L]] <- data.frame(filter=label,group,screen,sample,starting_dyads=length(i),
            touched=sum(placed$removed[i]>0),absent=sum(!present[i]),
            removed_calls=sum(placed$removed[i]),remaining_calls=sum(placed$depth[i,,drop=FALSE]))
  }
  dplyr::bind_rows(rows)
}
raw_sums <- function(d,placed,scores,he) {
  x <- dnmt_matrix(d,scores)
  n <- placed$depth
  covered <- rowSums(n)>0
  masks <- list(observed=covered,He=covered & rowSums(is.finite(he))==2L,paired=rowSums(n>0)==2L)
  estimates <- list()
  for (mode in names(masks)) {
    groups <- if (mode=="observed") filter_groups else c("gain","stable")
    ref <- if (mode=="He") he else NULL
    q <- sparse_dyads(mode,masks[[mode]],d,placed$rate,n,x,ref,placed$m)
    for (group in groups) for (screen in age_screens) {
      i <- dnmt_member(q$tags,group,screen)
      estimates[[paste(mode,group,screen)]] <- sparse_contribution(q,mode,i)
    }
  }
  estimates
}
