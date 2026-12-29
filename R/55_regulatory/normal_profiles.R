# 55_regulatory/normal_profiles.R
# The screen, the calibration control and the evaluated control come
# from distinct pools. Use the sample order verified in 01a and 45b.
source("45_acquisition/calibration.R")
source("45_acquisition/history_estimates.R")
source("shared/age_effects.R")
source("shared/precision.R")

normal_levels <- c("p12","adult","p12h","adulth")
screen_levels <- paste0("screen_",normal_levels)
pred_levels <- paste0("pred_",normal_levels)
cross_terms <- c(paste0(pred_levels,"2"),"t_pair","h_pair","p12_joint","adult_joint")
exposures <- c("flag_k4","flag_ring","flag_ac_loss","flag_atac")
sex_folds <- data.frame(early=rep(age_folds$early,each=2),adult=rep(age_folds$late,each=2),
                        test_sex=rep(c("F","M"),4))

# Return exactly the inputs for the chromatin contrasts and later
# collection checks. The site ID is the zero-based index before filtering.
regulatory_grid <- function() {
  x <- readRDS("45_acquisition/tables/full_panel.rds")
  ids <- c("chrom","start","n","wide","clean","distal","n5","repeats","external_n",
           "ub_gain","ub_tested","ring_gain","ring_tested","ac_gain","ac_loss","atac_gain","atac_loss")
  dna <- unlist(lapply(0:15,function(i) paste0(c("total","mc","hmc","cov"),i)))
  splits <- unlist(lapply(c("11","12","21","22"),function(i)
    paste0(c("gain","loss","total_adult","total_P12","total_interaction"),i)))
  pooled <- unlist(lapply(c("k4","ring","ring_extra","ac","atac"),function(mark)
    paste0(mark,c("_pool","_d","_c","_TMM"))))
  individual <- unlist(lapply(c(k4=2,ac=3,atac=2),function(n) c(paste0("c",0:(n-1)),paste0("d",0:(n-1)))))
  marks <- c(pooled,paste0(rep(c("k4_","ac_","atac_"),c(4,6,4)),individual),
             exposures,"flag_both","flag_neither")
  fields <- unique(c(ids,dna,splits,marks,base_terms,cell_stages,regional_terms))
  stopifnot(all(x$wide),all(x$clean),!anyDuplicated(x[c("chrom","start")]))
  data.frame(site=seq_len(nrow(x))-1L,x[fields],ub_loss=x$ub_loss,check.names=FALSE)
}

# Equal weight for the two screening controls. The predictors include
# the disagreement within each pair and log2 reads per observed CpG.
screen_profiles <- function(t,indices) {
  z <- list()
  for (mark in c("total","hmc","cov")) {
    y <- as.matrix(t[paste0(mark,indices-1L)])
    if (mark=="cov") {
      stopifnot(min(y)>0,min(t$n)>0)
      y <- log2(y/t$n)
    }
    for (age in c("p12","adult")) {
      j <- if (age=="p12") 1L else 3L
      name <- paste0(age,switch(mark,total="",hmc="h",cov="n"))
      z[[paste0("screen_",name)]] <- (y[,j]+y[,j+1L])/2
      z[[paste0("apart_",name)]] <- abs(y[,j]-y[,j+1L])
    }
  }
  as.data.frame(z)
}
control_regression <- function(t,screen,indices,method) {
  design <- as.matrix(cbind(screen,t[c("log_n","log_nref","gc","visible",exposures)]))
  target <- as.matrix(t[c(paste0("total",indices-1L),paste0("hmc",indices-1L))])
  colnames(target) <- pred_levels
  chr <- match(t$chrom,autosomes)
  stopifnot(all(is.finite(design)),all(is.finite(target)),!anyNA(chr))
  predict_controls(design,target,chr,method)
}
# Name each physical assignment explicitly. The historical run used
# gains and quadratic calibration. Losses and trees were available options.
screen_name <- function(meta,method) with(meta,paste(direction,method,paste0(early,adult),test_sex,sep="_"))
normal_panel <- function(x,meta,pools,tables="55_regulatory/tables",method="quadratic") {
  idx <- which(x[[with(meta,paste0(direction,early,adult))]])
  t <- x[idx, ]
  roles <- age_roles(meta$early,meta$adult,pools)
  screen <- screen_profiles(t,roles$screen)
  predicted <- readRDS(file.path(tables,paste0(screen_name(meta,method),".rds")))
  stopifnot(identical(predicted$site,t$site),all(predicted$chrom==t$chrom),all(predicted$start==t$start))
  extra <- cbind(screen[screen_levels],predicted[pred_levels])
  extra[paste0(pred_levels,"2")] <- lapply(extra[pred_levels],function(v) v^2)
  extra$t_pair <- extra$pred_p12*extra$pred_adult
  extra$h_pair <- extra$pred_p12h*extra$pred_adulth
  extra$p12_joint <- extra$pred_p12*extra$pred_p12h
  extra$adult_joint <- extra$pred_adult*extra$pred_adulth
  y <- held_sex_measurements(t,meta$early,meta$adult,meta$test_sex,pools)
  stopifnot(all(is.finite(as.matrix(y))))
  cbind(t,extra,y)
}
