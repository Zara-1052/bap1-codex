# 56_mixtures/window_inputs.R
# Total modification in 500 bp windows. This question uses every
# covered site, including CpGs with only one observed strand.
source("56_mixtures/mature_classes.R")
mature_libraries <- paste0("evo",0:15)
external_controls <- c("he7","he79","nano")
class_halves <- c("all","0","1")
chromatin_arms <- c("H3K4me3_RING1B","H3K27ac_loss")
restrictions <- c("all","no_repeat","distal","confirm_marks","tails_union","loss_only")
mature_design <- c("half","profile","unit","restriction","design")
tile_input <- function() readRDS(file.path(mixture_folder,"tile_inputs.rds"))
class_input <- function(half) readRDS(file.path(mixture_folder,paste0("class_amounts_",half,".rds")))

# A region may rise in two marks and lose H3K27ac. Use disjoint
# groups for the primary comparison. The shared design admits
# these same windows to both arms with their original support.
marker_membership <- function(windows,screen,restriction="all",design="separate") {
  eligible <- windows[[paste0("gain",screen)]]
  if (restriction=="loss_only") eligible <- windows[[paste0("loss",screen)]]
  if (restriction=="tails_union") eligible <- rep(TRUE,nrow(windows))
  if (restriction=="distal") eligible <- eligible & windows$distal
  if (restriction=="no_repeat") eligible <- eligible & windows$repeats_bp==0
  both <- windows$flag_both
  acetyl <- windows$flag_ac_loss
  if (restriction=="confirm_marks") {
    both <- both & windows$k4_d0>0 & windows$k4_d1>0 & windows$ring_extra_d>0
    acetyl <- acetyl & windows$ac_d0<0 & windows$ac_d1<0 & windows$ac_d2<0
  }
  shared <- if (design=="separate") both & acetyl else FALSE
  cbind(H3K4me3_RING1B=eligible & both & !shared,H3K27ac_loss=eligible & acetyl & !shared)
}
