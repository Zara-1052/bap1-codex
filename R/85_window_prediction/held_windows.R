# 85_window_prediction/held_windows.R
# One normal-gain screen and the adult batch set aside for outcomes.
source("85_window_prediction/window_inputs.R")
# Arm, Ub_hi and other group labels are for subset selection. The
# predictor list in 85c explicitly excludes observed held-out DNA.
one_screen <- function(x,screen) {
  fold <- screen-1L
  flag <- paste0("gain",screen,screen)
  u <- x[x[[flag]], ]
  for (base in c(0L,8L)) for (z in dna_bands) for (mark in c("T","H")) {
    key <- paste0(z,"_",mark)
    female <- u[[paste0(key,base+fold)]]
    male <- u[[paste0(key,base+fold+2L)]]
    u[[paste0("normal_",key,base)]] <- float32((female+male)*.5)
  }
  # The >=20 rule was applied in 45l. This recomputation from single
  # precision profiles is only a consistency check on retained sites.
  delta <- float32(u$normal_core_T8-u$normal_core_T0)
  if (any(delta<=19.99998)) stop("Normal gain differs at site ",u$site[which.min(delta)])
  held <- c(F=9L-fold,M=11L-fold)
  for (sex in names(held)) {
    ctrl <- held[[sex]]
    for (z in dna_bands) {
      control <- u[[paste0(z,"_T",ctrl)]]
      mutant <- u[[paste0(z,"_T",ctrl+4L)]]
      u[[paste0(z,"_",sex)]] <- float32(mutant-control)
    }
    u[[paste0("shape_",sex)]] <- float32(u[[paste0("core_",sex)]]-u[[paste0("outer_",sex)]])
  }
  u
}
window_models <- function() readRDS(file.path(window_tables,"models.rds"))
# Chromosomes with the same remainder are kept together. A second
# analysis for four models excludes both marker classes from training.
training_masks <- function(u,block) {
  held <- u$x_fold==block
  stopifnot(!length(intersect(u$chrom[held],u$chrom[!held])))
  list(all=!held,other=!held & u$arm=="other",held=held)
}
cohort_keys <- c("site","chrom","start","arm","Ub_hi","Ub_size","x_fold")
unmarked_models <- c("control","control_early","early_U","all")
prediction_file <- function(screen,sex,outcome,block,folder=window_fits) {
  file.path(folder,paste0("screen",screen,"_",sex,"_",outcome,"_",block,".rds"))
}
