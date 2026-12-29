# 68_rank/reference_groups.R
# A word-specific detector is allowed to differ on the two strands.
# Group membership comes from the other animal or the control age screen.
source("68_orientation/oriented_rates.R")
rank_tables <- "68_rank/tables"
rank_axes <- c("Tmean","Hmean","dH","dT")
rank_bases <- c("reported","valid")
rank_fields <- c("n",paste0("reported_",rank_axes),paste0("valid_",rank_axes))
rank_names <- c("quiet","M_rich","H_minus","H_plus",
                as.vector(outer(c("gain","loss"),age_screens,function(g,s) paste(s,g,sep="_"))))
rank_file <- function(chr) file.path("68_rank/words",paste0(chr,".rds"))
# The all-reported denominator retains failed, deleted, differing and
# uncalled observations. Neither denominator recovers an absent read.
rank_levels <- function(counts,base) {
  t <- counts[,,"H"]+counts[,,"M"]
  denominator <- t+counts[,,"C"]
  if (base=="reported") {
    denominator <- denominator+counts[,,"del"]+counts[,,"fail"]+counts[,,"diff"]+counts[,,"nocall"]
  }
  # Zeros in empty rows never enter a measured comparison. The
  # minimum per-library depth restriction removes them before grouping.
  modified <- ratio_or_zero(t,denominator)
  h <- ratio_or_zero(counts[,,"H"],denominator)
  cbind(Tmean=(modified[,1]+modified[,2])/2,Hmean=(h[,1]+h[,2])/2,
        dH=h[,1]-h[,2],dT=modified[,1]-modified[,2])
}
rank_classes <- function(profile) {
  scores <- sequence_matrix(profile,0:4095,"strand")
  a <- scores[,"A"]
  t <- scores[,"TM"]
  use <- cbind(both=abs(a)>=1 & sign(a)*t>=.5,opposed=abs(a)>=1 & sign(a)*t<= -.5,
       A=abs(a)>=1,TM=abs(t)>=1,reference_plus=TRUE)
  direction <- cbind(both=sign(a),opposed=sign(a),A=sign(a),TM=sign(t),reference_plus=1)
  list(use=use,direction=direction)
}
