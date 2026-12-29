# 29_contacts/partner_controls.R
# The same mask and shifted positions are used at all ages. A site
# must be visible in its own bin and the two adjacent 5 kb bins.
source("29_contacts/contact_grid.R")
complete_bins <- function(valid) {
  valid & c(FALSE,head(valid,-1L)) & c(tail(valid,-1L),FALSE)
}
# Rows are focal pairs, columns are one of six offsets. For the
# "bait" control the bait stays fixed and the partner moves. For
# "partner" the partner is fixed. The "same" control preserves distance.
shifted_pairs <- function(pairs,valid,mode) {
  stopifnot(mode %in% c("same","bait","partner"))
  zero <- rep(0L,length(shifts))
  left <- outer(pairs$bait,if (mode=="bait") zero else shifts,"+")
  right <- outer(pairs$partner,if (mode=="partner") zero else shifts,"+")
  keep <- left>0L & right>0L & left<length(valid)-1L & right<length(valid)-1L
  left[] <- pmax(1L,pmin(left,length(valid)-2L))
  right[] <- pmax(1L,pmin(right,length(valid)-2L))
  keep <- keep & valid[left+1L] & valid[right+1L] & abs(left-right)>=4L
  list(a=left,b=right,keep=keep)
}
# Retain the highest-priority candidate if its 15 kb neighborhood
# is disjoint from previously retained bins at the same promoter.
disjoint_bins <- function(partners) {
  retain <- rep(FALSE,length(partners))
  for (i in seq_along(partners)) retain[i] <- all(abs(partners[i]-partners[retain])>=3L)
  retain
}
