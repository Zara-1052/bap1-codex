# 84_spatial_recount/recount_design.R
# Expose the two kinds of weights separately. The main panel already
# has unit sums within allocation. Earlier weights can lose mass when
# a 500 bp window has too few sites in an adjacent band.
source("82_spatial_matches/matched_weights.R")
audit_root <- "84_spatial_recount"
audit_tables <- file.path(audit_root,"tables")
four_groups <- function() {
  d <- balance_results("w","main","group")
  d[d$model=="control",c("row","group","rot","fold","w")]
}
raw_windows <- function() {
  w <- assigned_weights()
  m <- panel_masks()
  i <- match(w$row,m$row)
  stopifnot(!anyNA(i))
  w[w$comparison=="raw_U" & m$windows[i],c("row","group","assignment","weight")]
}
# Directly omit one chromosome at a time. The initial row uses all
# autosomes. Retain even the omissions that remove no mass in this arm.
deletion_weights <- function(chrom,weight) {
  keep <- outer(0:19,chrom,"!=")
  x <- sweep(keep,2L,weight,"*")
  if (any(rowSums(x)<=0)) stop("Empty arm after omitting chr",which.min(rowSums(x))-1L)
  x/rowSums(x)
}
# The same two genotype tracks of protected CH are available for every
# adult allocation. No P12 EM-seq measurement enters this review.
recount_pair <- function(dna,selected,band) {
  d <- dna[selected$index, ]
  W <- deletion_weights(selected$chr,selected$weight)
  cg <- function(offset) {
    fields <- paste0(c("T","M","H"),offset)
    values <- W %*% as.matrix(d[fields])
    colnames(values) <- c("T","M","H")
    share <- 100*values[,"H"]/(values[,"M"]+values[,"H"])
    cbind(values,share)
  }
  ch <- W %*% as.matrix(d[c("CAC_ctrl","CAC_mut","CC_ctrl","CC_mut")])
  shift <- cbind(CAC=ch[,2]-ch[,1],CC=ch[,4]-ch[,3])
  compare_age <- function(stage,ctrl,em) {
    change <- cg(ctrl+4L)-cg(ctrl)
    if (any(!is.finite(change))) stop("Unavailable CG fraction for ",band," offset ",ctrl)
    data.frame(zone=band,panel=selected$panel,group=selected$group,rot=selected$rot,
               stage,pair=ctrl%%4L,drop=0:19,change,em,row.names=NULL)
  }
  rbind(compare_age("P12",selected$early,shift*NA_real_),
        compare_age("adult",selected$adult,shift))
}
