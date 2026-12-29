# 29_regions/tile_sources.R
# Align the original 41 public mm10 measurements with the laboratory
# tracks. Retain the input shared by the first two me3 IPs at each age.
source("29_reference/chip_sources.R")
source("29_polycomb/landmark_signals.R")
source("29_polycomb/landmark_tables.R")
source("29_polycomb/anchor_regions.R")
source("29_joint/relative_acquisition.R")
source("29_polycomb/flank_tiles.R")
source("shared/decimal_input.R")
regional_root <- "29_regions/tables"
ages <- c("P7","P12","P21")
pairs <- fread(file.path(public_root,"matlik_pairs.tsv"))
matlik <- fread(file.path(public_root,"matlik_manifest.tsv"),colClasses=list(character="reps"))
matlik[,mark:="H3K27me3"]
laas <- fread(file.path(public_root,"laas_manifest.tsv"))
laas_order <- c("H3K36me3","H3K36me2","H3K9me3","H3K27ac")
laas <- laas[order(match(mark,laas_order),age,role)]
deposits <- rbind(matlik,laas,fill=TRUE,use.names=TRUE)
rebuilt <- fread(file.path(public_root,"chip_tiles.tsv"))[original==TRUE,gsm]
stopifnot(nrow(deposits)==41L,!anyDuplicated(deposits$gsm))
# The full tile manifest is a more useful ordered key than the
# arbitrary names of the downloaded files.
public_values <- function(chr,ids=deposits$gsm) {
  n <- ceiling(bp[[chr]]/1000)
  vapply(ids,chip_tiles,numeric(n),chr=chr,rebuilt=rebuilt)
}
harmonic_pairs <- function() {
  other <- laas[role=="IP"]
  input <- laas[role=="input"]
  stopifnot(!anyDuplicated(input,by=c("age","mark")))
  i <- input[other,on=c("age","mark"),which=TRUE]
  stopifnot(!anyNA(i))
  me3 <- copy(pairs)
  me3[,mark:="H3K27me3"]
  extra <- other[,.(ip=gsm,input_gsm=input$gsm[i],stage=age,rep=1L,mark)]
  rbind(me3,extra)
}
public_pairs <- harmonic_pairs()
public_signals <- unique(as.vector(rbind(public_pairs$ip,public_pairs$input_gsm)))
lab_marks <- list(adult=c("me3","k36me2","ac","ub","ring","atac"),P12=c("me3","ac","ub"))
lab_columns <- function(age,mark) c(track_key(age,mark,"ctrl"),track_key(age,mark,"mut"))
lab_tracks <- unlist(lapply(names(lab_marks),function(age)
  lapply(lab_marks[[age]],function(mark)lab_columns(age,mark))),use.names=FALSE)
stopifnot(!anyDuplicated(lab_tracks),setequal(public_signals,deposits$gsm))
ranges <- data.table(region=c("zero","center","inner","near","outer","distant","far"),
         low=c(0L,-2L,1L,3L,11L,51L,101L),high=c(0L,2L,2L,10L,50L,100L,200L))
sides_for <- function(region) if (region %in% c("zero","center")) "both" else c("left","right")
# Return the first and first-excluded tile offsets. The two halves
# of any flank exclude the summit tile.
tile_offsets <- function(zone,side) {
  x <- ranges[region==zone]
  if (!nrow(x) || !side %in% sides_for(zone)) stop("Unknown region or side ",zone," ",side)
  if (side=="left") return(c(-x$high,-x$low+1L))
  c(x$low,x$high+1L)
}
