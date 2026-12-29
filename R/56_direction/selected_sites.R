# 56_direction/selected_sites.R
# The retained chromosomes store positions and library counts in mm10
# forward-C order. Age and mark masks can overlap between screens.
source("53_sequence/window_groups.R")
source("53_sequence/public_measurements.R")
source("68_nanopore/nano_inputs.R")
panels <- c("gain","loss","gain_both","gain_neither","gain_ac","gain_ac_loss",
            "loss_both","loss_neither","loss_ac","loss_ac_loss")
screen_labels <- unlist(lapply(panels,function(g) paste(g,age_screens,sep="_")))
read_selected <- function(chr) readRDS(file.path("56_direction/selected",paste0(chr,".rds")))
# The forward-minus-reverse score uses the SD across the full oriented
# reference table. Taking a strand difference does not reset its units.
orientation_scores <- function(code,scores=read_preferences()) {
  profiles <- scores$profiles
  delta <- profiles["forward", , ]-profiles["reverse", , ]
  reverse <- scores$complement+1L
  stopifnot(max(abs(profiles["forward",reverse, ]-profiles["reverse", , ]))<1e-12,
            max(abs(delta[,8:9]))<1e-12,max(abs(delta[reverse, ]+delta))<1e-12)
  delta[code+1L,1:7,drop=FALSE]
}
