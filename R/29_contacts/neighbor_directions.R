# 29_contacts/neighbor_directions.R
# Left and right refer to genomic coordinate order. Each row has one
# focal summit. Columns enumerate nonzero distances in units of 25 kb.
source("35_partners/regions.R")
neighbor_directory <- "29_contacts/tables"
distance_bins <- 2:80
distance_sets <- list("2_4"=2:4,"5_10"=5:10,"11_20"=11:20,"21_40"=21:40,"41_80"=41:80)
sources <- data.table(age=c("P13","P13","adult","adult","P13","adult"),
     scale=c(rep("ice",4),"raw","raw"),genotype=c("ctrl","mut","ctrl","mut","ctrl","ctrl"))
sources[,method:=paste(age,scale,genotype,sep="_")]
# Read an upstream or downstream band from the original upper triangle.
# A temporary lookup at 0 avoids invalid indices beyond the left edge.
# The eligibility rule rejects these positions before using the score.
contact_preference <- function(values,bin,group,distances=distance_bins) {
  n <- dim(values)[1]
  m <- length(bin)
  first <- rep(bin,length(distances))
  offset <- rep(distances,each=m)
  inside <- first-offset>=0L & first+offset<n
  from <- if (group=="ctrl") 1:3 else 4:6
  right <- vapply(from,function(j) values[cbind(first+1L,offset,j)],numeric(length(first)))
  left <- vapply(from,function(j) values[cbind(pmax(first-offset,0L)+1L,offset,j)],numeric(length(first)))
  r <- (right[,1]+right[,2]+right[,3])/3
  l <- (left[,1]+left[,2]+left[,3])/3
  used <- inside & is.finite(r) & is.finite(l)
  preference <- ifelse(used,(r-l)/(r+l+.2),0)
  replicated <- rowSums(sign(right-left)==sign(preference),na.rm=TRUE)>=2L
  list(preference=matrix(preference,nrow=m),valid=matrix(used,nrow=m),
       replicated=matrix(replicated,nrow=m),right=matrix(r,nrow=m),left=matrix(l,nrow=m))
}
# Endpoints index the chromosome grid, never just the clean rows.
# nearest index 1 corresponds to the zero-based input bin 0.
neighbor_indices <- function(bin,size) {
  left <- outer(bin,distance_bins,"-")
  right <- outer(bin,distance_bins,"+")
  left[] <- pmax(left,0L)+1L
  right[] <- pmin(right,size-1L)+1L
  list(left=left,right=right)
}
