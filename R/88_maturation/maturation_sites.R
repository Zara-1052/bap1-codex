# 88_maturation/maturation_sites.R
source("shared/measurements.R")
source("shared/precision.R")
mature_root <- "88_maturation"
mature_tables <- file.path(mature_root,"tables")
mature_sites <- file.path(mature_root,"sites")
mature_work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
mature_cells <- c("Granule","Purkinje","Golgi","MLI","MLI_Cdh22","Bergmann","Oligo",
                  "Astro","Endo","OPC","PLI","VLMC")
mature_chrom <- paste0("chr",1:19)
bands <- list(core=c(0L,250L),mid=c(1000L,2000L),outer=c(3000L,12500L))
dna_columns <- paste0("T",0:15)
load_mature <- function(name) readRDS(file.path(mature_tables,paste0(name,".rds")))
read_mature <- function(name) read.delim(file.path(mature_tables,paste0(name,".tsv")),check.names=FALSE)

# A position can support several overlapping windows. Collect it only
# once in this union. Count it independently in each downstream mean.
near_any <- function(pos,centers) {
  x <- sort(centers)
  findInterval(pos,x-12500L)>findInterval(pos,x+12500L)
}
at_sites <- function(modified,total) {
  stopifnot(all(modified>=0),all(total>=modified))
  result <- 100*modified/total
  result[total==0] <- NA_real_
  result
}

# Average percentages across all qualifying sites in two half-open
# arms, giving each site one vote. Reproduce the genomic-order double
# prefix sum and the single-precision storage boundary at each mean.
window_profiles <- function(pos,values,panel,keep,tag) {
  position <- pos[keep]
  y <- values[keep,,drop=FALSE]
  stopifnot(nrow(y)==length(position),!is.unsorted(position,strictly=TRUE),all(is.finite(y)))
  prefix <- matrix(0,nrow(y)+1L,ncol(y),dimnames=list(NULL,colnames(y)))
  if (nrow(y)>0) for (j in seq_len(ncol(y)))
      prefix[-1,j] <- stats::filter(y[,j],1,method="recursive")
  out <- data.frame(row=panel$row,coverage=tag)
  for (zone in names(bands)) {
    inner <- bands[[zone]][1]
    outer <- bands[[zone]][2]
    bound <- function(dx) findInterval(panel$center+dx,position,left.open=TRUE)+1L
    a <- bound(-outer)
    b <- bound(-inner)
    c <- bound(inner)
    d <- bound(outer)
    n <- b-a+d-c
    summed <- prefix[b,,drop=FALSE]-prefix[a,,drop=FALSE]+prefix[d,,drop=FALSE]-prefix[c,,drop=FALSE]
    value <- float32(summed/ifelse(n>0,n,NA_real_))
    out[[paste0(zone,"_n")]] <- n
    out[paste0(zone,"_",colnames(y))] <- as.data.frame(value)
  }
  out
}
