# 57_em/local_changes.R
# Follow a pair of neighboring selected CpGs in one window. Use a
# separate observation to choose the direction of each contrast.
source("57_alternatives/adjacent_sites.R")
source("57_em/outside_profiles.R")
local_regions <- c("gain","gain_KR","gain_Aclow","gain_neither_noac","loss")
local_ranges <- rbind(c(2,499),c(2,30),c(31,100),c(101,499))
# Keep a zero for any numerical tie at nine decimal places.
direction_of <- function(x) sign(round(x,9))

# The two local hypotheses compare different contrasts. The first
# gives each endpoint a chance to be the anchor. The second chooses
# the endpoint with the larger gap once for each pair.
choose_endpoints <- function(pair,selector,low,high,comparison) {
  i <- pair$left
  k <- pair$right
  available <- is.finite(rowSums(selector[i,])) & is.finite(rowSums(selector[k,]))
  eligible <- available & pair$distance>=low & pair$distance<=high
  delta <- selector[,1]-selector[,2]
  side <- direction_of(delta)
  if (comparison=="strand_mean") {
    order <- direction_of(rowMeans(selector[i,])-rowMeans(selector[k,]))
    which_end <- cbind(side[i]!=0,side[k]!=0) & (eligible & order!=0)
    slot <- which(t(which_end),arr.ind=TRUE)
    use <- slot[,2]
    end <- slot[,1]
    between_sign <- order[use]
  } else {
    larger <- direction_of(abs(delta[i])-abs(delta[k]))
    use <- which(eligible & side[i]!=0 & side[k]!=0 & larger!=0)
    end <- 1L+(larger[use]<0)
    between_sign <- side[ifelse(end==1L,k[use],i[use])]
  }
  anchor <- ifelse(end==1L,i[use],k[use])
  partner <- ifelse(end==1L,k[use],i[use])
  stopifnot(length(use)>=30L,all(abs(side[anchor])==1),all(abs(between_sign)==1))
  data.frame(left=i[use],right=k[use],end,anchor,partner,
             side=side[anchor],between_sign)
}
# The between-site mean contrast is left minus right. Its sign comes
# from that same ordering even for a right anchor.
endpoint_products <- function(selection,comparison,gap,mean,chrom) {
  d <- gap[selection$anchor,]*selection$side
  if (comparison=="strand_mean") h <- mean[selection$left,]-mean[selection$right,]
  else h <- gap[selection$partner,]
  h <- h*selection$between_sign
  local_products(chrom[selection$left],d[,1],d[,2],h[,1],h[,2])
}
