# 29_marker_signals/marker_measurements.R
# Ordered input matrices for the fixed-site and re-estimated comparisons.
source("29_marker_signals/proxy_tracks.R")
source("29_sides/side_selection.R")
source("29_coding/library_contrasts.R")
marker_modes <- c("map30","unique","mono","short","long")
marker_cases <- c("ac","me1","normal","ub")
marker_profiles <- function() readRDS(file.path(marker_root,"summit_profiles.rds"))
marker_inputs <- function(mark) readRDS(file.path(marker_root,paste0("counts_",mark,".rds")))
marker_folder <- function(mark) if (mark=="ub") file.path(marker_root,"extension") else marker_root
marker_sides <- function(mark,d) {
  root <- if (mark=="ub") file.path(study_tables,"extension") else study_tables
  prefix <- file.path(root,paste0("side_",mark))
  x <- fread(paste0(prefix,"_counts.tsv.gz"))
  s <- fread(paste0(prefix,"_depth.tsv"))
  library <- fread(file.path(root,paste0("coding_",mark,"_libraries.tsv")))
  stopifnot(identical(s$key,library$key),identical(s$sha256,library$sha256),
       identical(x$landmark,d$landmark),identical(x$chrom,d$chrom),all(x$center==d$center))
  list(counts=x,meta=s)
}
flank_cpm <- function(panel,mode,band) {
  s <- panel$meta
  use <- function(label) {
    keys <- paste(mode,band,label,s$key,sep="_")
    signal <- as.matrix(panel$counts[,..keys])
    rate <- sweep(signal*1e6,2L,s[[mode]],"/")
    dimnames(rate) <- list(panel$counts$landmark,s$key)
    rate
  }
  list(left=use("left"),right=use("right"))
}
fixed_center_groups <- function(d) {
  timing <- fread("29_timing/tables/timing_weights.tsv.gz")
  rules <- c("base","RNA","balance_A","balance_B","balance_all")
  groups <- list()
  for (label in rules) {
    w <- timing[population=="primary" & rule==label]
    i <- match(d$landmark,w$landmark)
    stopifnot(!anyNA(i),!anyDuplicated(i))
    groups[[paste0("timing_",label)]] <- as.matrix(w[i,.(upper,lower)])
  }
  combined <- fread("29_joint/tables/joint_weights_all.tsv.gz")[test=="combined" & mode=="loc"]
  i <- match(combined$landmark,d$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  w <- matrix(0,nrow(d),2L)
  w[i,] <- as.matrix(combined[,.(w_high,w_low)])
  groups$joint_loc <- w
  new <- d$relative_new
  groups$new <- cbind(new/sum(new),(!new)/sum(!new))
  groups
}

