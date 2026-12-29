# 29_joint/relative_acquisition.R
# A comparison to an external peak distribution is a calibrated
# relative measurement within each track. It cannot identify total
# H3K27me3 abundance per nucleus.
source("29_polycomb/matched_signals.R")
joint_root <- "29_joint/tables"
direct_probs <- Sys.getenv("BAP1_TERTILE_INPUT","percent")=="direct"
if (direct_probs) joint_root <- file.path(joint_root,"direct_probabilities")
joint_fields <- c("ref_ctrl","ref_ctrl_a","ref_ctrl_b","ref_mut","ref_mut_a","ref_mut_b",
   "ref_diff","cross","cross_both","relative_new","old_obs","old_gains","old_losses","GT1","GT05",
   "positive_both","negative_both","early","k36")
public_reference <- function(sites,signals,medians,cutoff) {
  idx <- match(sites$row,signals$row)
  stopifnot(!anyNA(idx),all(sites$center==signals$center[idx]))
  values <- as.matrix(signals[idx,medians$track,with=FALSE])
  normalized <- sweep(values,2L,medians$reference_median,"/")
  d <- copy(sites)
  # Two disjoint pairs per half in the historical plotting order.
  d[,ref_ctrl:=rowMeans(normalized[,1:4])]
  d[,ref_ctrl_a:=rowMeans(normalized[,1:2])]
  d[,ref_ctrl_b:=rowMeans(normalized[,3:4])]
  d[,ref_mut:=rowMeans(normalized[,5:8])]
  d[,ref_mut_a:=rowMeans(normalized[,5:6])]
  d[,ref_mut_b:=rowMeans(normalized[,7:8])]
  d[,ref_diff:=ref_mut-ref_ctrl]
  d[,cross:=ref_ctrl<cutoff & ref_mut>=cutoff]
  d[,cross_both:=ref_ctrl_a<cutoff & ref_mut_a>=cutoff & ref_ctrl_b<cutoff & ref_mut_b>=cutoff]
  d[,relative_new:=!epi_me3 & epi_me3_mut]
  d[,old_obs:=is.finite(historic_Fold)]
  d[,old_gains:=old_obs & historic_Fold>0 & historic_FDR<.05]
  d[,old_losses:=old_obs & historic_Fold<0 & historic_FDR<.05]
  d[,GT1:=me3_d>1]
  d[,GT05:=me3_d>.5]
  d[,positive_both:=me3_a_d>0 & me3_b_d>0]
  d[,negative_both:=me3_a_d<0 & me3_b_d<0]
  d
}
# A tie remains below the boundary. Apply the same two training-derived
# cutoffs to held-out sites and all broader definitions.
classify_sites <- function(d,cuts) {
  d[,early:=findInterval(e_me3_d,cuts$e_me3_d,left.open=TRUE)+1L]
  d[,k36:=findInterval(k36me2_d,cuts$k36me2_d,left.open=TRUE)+1L]
  d
}
joint_sites <- function(use="all") {
  d <- readRDS(file.path(joint_root,"matched_relative.rds"))
  d[chrom %in% chromosome_set(use)]
}

