# 56_direction/chemical_channels.R
# Link a separate WGBS and TAB assay from one mouse to H and M
# measurements from different normal cerebella. Positions are common
# within an assignment. This comparison never pairs the animals directly.
source("56_direction/age_pairs.R")
channel_mice <- c("W7_1","W7_2","W79_1","W79_2","N8_1","N8_2")
channel_fields <- c("T","H","T_minus_H","H_above_T","T_zero","depth_T","depth_H")
channel_sides <- c("favored","other","gap","level")
channel_groups <- c("gain","loss","gain_ac_loss","loss_ac_loss","gain_both","gain_neither")
channel_rules <- c("both","opposed","Astrong","TMstrong","shift")
channel_keys <- c("support","class_name","group")
# For each chemical outcome return four oriented observations. An
# indicator such as H_above_T is expressed as a percentage of sites.
animal_channels <- function(total,hydroxy,nT,nH,reverse) {
  m <- total-hydroxy
  quantities <- list(T=total,H=hydroxy,T_minus_H=m,H_above_T=100*(m< -1e-8),T_zero=100*(total==0),
                   depth_T=nT,depth_H=nH)
  measures <- lapply(names(quantities),function(name) {
    x <- orient_matrix(quantities[[name]],reverse)
    value <- cbind(x[,1],x[,2],x[,1]-x[,2],rowMeans(x))
    colnames(value) <- paste(name,channel_sides,sep="_")
    value
  })
  result <- do.call(cbind,measures)
  stopifnot(all(is.finite(result)),max(abs(result[,"T_gap"]-result[,"H_gap"]-result[,"T_minus_H_gap"]))<1e-8)
  result
}
