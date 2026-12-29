# 56_direction/paired_counts.R
# 56_direction/paired_counts.R
# Read only the selected windows, retaining the common order of the
# forward C. Each count array has axes site, animal, strand and field.
source("56_direction/selected_sites.R")
source("45_acquisition/genomic_intervals.R")
direction_tables <- "56_direction/tables"
pilot_ids <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
age_ids <- c("young1","young2","old1","old2")
paired_panel <- function() readRDS(file.path(direction_tables,"paired_index.rds"))
paired_calls <- function(stage) readRDS(file.path(direction_tables,paste0("paired_",stage,".rds")))
panel_mask <- function(panel,group,screen) panel$masks[,paste(group,screen,sep="_")]
per_animal <- function(calls) {
  depth <- calls[,,,"n"]
  fraction <- calls[,,,"m"]/depth
  fraction[depth==0] <- NA_real_
  stopifnot(all(is.finite(fraction)==(depth>0)),all(fraction[depth>0]>=0 & fraction[depth>0]<=1))
  list(rate=fraction,depth=depth)
}
# Query the signed A and TET differences at the actual reference dyad
# and at the 21 bp shift. A threshold in single-orientation SD stays
# on that scale when comparing sides. Keep both directions distinct.
sequence_groups <- function(panel) {
  library <- read_preferences()
  direct <- orientation_scores(panel$code,library)
  displaced <- orientation_scores(panel$shift,library)
  a <- direct[,"A"]
  t <- direct[,"TM"]
  rule <- function(test,score=a,shift=FALSE) list(keep=test,sign=sign(score),shift=shift)
  both <- sign(a)*t
  offset <- displaced[,"A"]
  list(both=rule(abs(a)>=1 & both>=.5),opposed=rule(abs(a)>=1 & both<= -.5),
       both_2=rule(abs(a)>=2 & both>=1),opposed_2=rule(abs(a)>=2 & both<= -1),
       Astrong=rule(abs(a)>=2),TMstrong=rule(abs(t)>=1,t),
       shift=rule(abs(offset)>=1 & sign(offset)*displaced[,"TM"]>=.5,offset,TRUE))
}
# Reverse the two columns for a negative direction. Works with
# matrices of counts or probabilities, and with site × mouse × side
# arrays in which every animal must use the same orientation.
orient_matrix <- function(values,reverse) {
  if (is.matrix(values)) values[reverse,] <- values[reverse,2:1,drop=FALSE]
  else values[reverse,,] <- values[reverse,,2:1,drop=FALSE]
  values
}
# A reference can include unmeasured chromosomes. Take a minimum over
# all remaining dimensions while keeping the first (site) dimension.
minimum_count <- function(x) Reduce(pmin,as.data.frame(matrix(x,nrow=nrow(x))))
maximum_count <- function(x) Reduce(pmax,as.data.frame(matrix(x,nrow=nrow(x))))

nano_percent <- function(counts,field="T") {
  value <- 100*counts[[field]]/counts$n
  value[counts$n==0] <- NA_real_
  value
}
