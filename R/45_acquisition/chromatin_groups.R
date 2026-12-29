# 45_acquisition/chromatin_groups.R
# Laboratory signals at 500 bp tiles. All joins are by chromosome and
# zero-based start. Keep both early and adult assays in the same order.
source("45_acquisition/trajectories.R")
source("shared/measurements.R")
exposures <- c("k4","ring","ring_extra","atac","ac","ac12","k27","k27_12")
variants <- c("main","TMM","q30","strict","repeat","focal","mid","loose","upper","reads","k4extra")
age_directions <- c("gain20","loss20","early30","adult30","stable","all")
panel_signals <- c("k4","ring","both","k4_alone","ring_alone","neither","atac","all_three","ac","ac_loss","k27")
panel_scores <- c("screen","total_adult","total_P12","total_normal","total_interaction","mc_adult","hmc_adult")
region_table <- function(chr,keys="base",include_depth=FALSE) {
  x <- read_500(chr)
  fields <- c("chrom","start","n","nref","visible","masked_cg","n5","clean","wide",
    grep("^s(30|50)_|_(tested|gain|loss)$|^(mc|hmc|total|pooled)[0-9]+$",names(x),value=TRUE),"gc")
  if (include_depth) fields <- c(fields,paste0("cov",0:15))
  x <- x[x$clean & x$wide & x$n>=5L,fields]
  annotation <- readRDS(file.path("45_acquisition/annotations",paste0(chr,".rds")))
  i <- match(x$start,annotation$start)
  stopifnot(!anyDuplicated(annotation$start),!anyNA(i),all(annotation$chrom[i]==x$chrom))
  x <- cbind(x,annotation[i,setdiff(names(annotation),c("chrom","start"))])
  for (key in keys) {
    signal <- readRDS(file.path("45_acquisition/profiles",key,paste0(chr,".rds")))
    stopifnot(nrow(signal)==nrow(x),all(signal$chrom==x$chrom),all(signal$start==x$start))
    x <- cbind(x,signal[setdiff(names(signal),c("chrom","start"))])
  }
  stopifnot(!anyDuplicated(names(x)))
  x$distal <- x$any_tss>2000 & x$island>2000 & x$island_unmasked>2000
  rownames(x) <- NULL
  x
}

# A main increase requires ≥10 unique fragments across the primary
# libraries and a log2 signal ratio above 0.5. Distinguish a stricter
# separation test from recurrence in different collection groups.
increase <- function(x,key,method="main") {
  depth <- x[[paste0(key,"_pool")]]
  z <- x[[paste0(key,"_d")]]
  main <- depth>=10 & z>.5
  if (method=="main") return(main)
  if (method %in% c("TMM","q30")) return(depth>=10 & x[[paste0(key,"_",method)]]>.5)
  if (method=="strict") return(main & x[[paste0(key,"_strict")]])
  if (method=="repeat") {
    if (key=="k4") return(main & x$k4_d0>0 & x$k4_d1>0)
    if (key=="ring") return(main & x$ring_extra_d>0)
    stop("No repeated collection definition for ",key)
  }
  if (method=="focal") return(main & z>float32(x[[paste0(key,"_df")]]+.25))
  if (method=="loose") return(z>0)
  if (method=="reads") return(depth>=30 & z>.5)
  if (method=="mid") return(depth>=10 & z>.25)
  if (method=="upper") return(depth>=10 & z>1)
  if (method=="k4extra") return(if (key=="k4") depth>=10 & x$k4_extra>.5 else main)
  stop("Unknown rule ",method)
}
joint_groups <- function(x,method="main") {
  k <- increase(x,"k4",method)
  r <- increase(x,"ring",method)
  sets <- list(all=rep(TRUE,nrow(x)),k4=k,ring=r,both=k & r,k4_alone=k & !r,
               ring_alone=r & !k,neither=!k & !r)
  stopifnot(all(sets$both + sets$k4_alone + sets$ring_alone + sets$neither == 1L))
  if (method=="main") {
    a <- increase(x,"atac")
    sets <- c(sets,list(atac=a,k4_atac=k & a,all_three=k & r & a,k4_no_atac=k & !a,
       ring_no_atac=r & !a,atac_alone=a & !k & !r,early_ac=increase(x,"ac12"),
       k27=increase(x,"k27"),ac=increase(x,"ac"),ac_loss=x$ac_d< -.5 & x$ac_pool>=10))
  }
  sets
}
alternative_groups <- function(x) {
  rules <- setNames(lapply(variants,function(k) joint_groups(x,k)),variants)
  restrict <- list(no_ring=!x$ring_tested,no_ub_ring=!x$ring_tested & !x$ub_tested,
     no_differential_gain=!x$ub_gain & !x$ring_gain,ring_gain=x$ring_gain,ub_gain=x$ub_gain,
     distal=x$distal,distal_no_ring=x$distal & !x$ring_tested,island=x$island<=500,
     near_tss=x$any_tss<=500,visible=x$visible==500,hidden=x$visible<250,
     detected=x$k4_pool>=10 & x$ring_pool>=10,atac_up=rules$main$atac,atac_other=!rules$main$atac)
  for (key in names(restrict))
    rules[[key]] <- lapply(rules$main[1:7],function(x) x & restrict[[key]])
  rules
}
developmental_groups <- function(x,scores,e,a) {
  state <- x[[paste0("s30_",e,a)]]
  list(gain20=scores$screen>=20,loss20=scores$screen<= -20,early30=state==1L,adult30=state==2L,
       stable=abs(scores$screen)<=5,all=rep(TRUE,nrow(x)))
}
