# 87_activity_precision/date_measurements.R
# Keep biological measurements with their collection date. Each
# block has two columns, ordered control then mutant.
source("82_spatial_matches/response_design.R")
source("80_discordance/regional_design.R")
activity_root <- "87_activity_precision"
activity_tables <- file.path(activity_root,"tables")
activity_inputs <- file.path(activity_root,"measurements")
transfer_fits <- file.path(activity_root,"forecasts")
band_labels <- c("core","mid","outer")
primary_assays <- c(adult_ub="U",P12_ub="u",adult_ac="A",P12_ac="a",adult_atac="O")
activity_libraries <- function(labels=primary_assays) {
  m <- band_libraries()
  m <- m[m$main & m$arm %in% names(labels), ]
  m$label <- unname(labels[m$arm])
  m
}
read_activity <- function(name) readRDS(file.path(activity_inputs,paste0(name,".rds")))
# The logarithm precedes every average in this chapter. Multiplying
# one library by a fixed factor after adding its offset then adds a
# constant on the log scale, absorbed by an intercept.
log_measurements <- function(counts,meta) {
  x <- as.matrix(counts[meta$name])
  storage.mode(x) <- "double"
  scaled <- if (all(meta$kind=="count")) sweep((x+.5)*1e6,2L,meta$lib,"/") else {
    stopifnot(all(meta$kind=="track"))
    x+.05
  }
  z <- log_values(scaled)
  matrix(z,nrow=nrow(x),dimnames=list(NULL,meta$name))
}
joint_cell <- function(label,day,pair,y) {
  stopifnot(ncol(y)==2L)
  colnames(y) <- c("ctrl","mut")
  list(label=label,day=day,pair=as.character(pair),values=y)
}
block_id <- function(k) paste(k$label,k$day,k$pair,sep="_")
name_blocks <- function(blocks) setNames(blocks,vapply(blocks,block_id,""))
read_chromatin <- function(counts,meta) {
  blocks <- list()
  for (code in sort(unique(meta$arm),method="radix")) {
    m <- meta[meta$arm==code, ]
    signal <- log_measurements(counts,m)
    for (date in sort(unique(m$collection))) {
      ctrl <- which(m$collection==date & m$gt=="ctrl")
      mut <- which(m$collection==date & m$gt=="mut")
      stopifnot(length(ctrl)==length(mut),length(ctrl)>0)
      average <- function(ix) Reduce("+",lapply(ix,function(i) signal[,i]))/length(ix)
      blocks[[length(blocks)+1L]] <- joint_cell(m$label[1],date,"0",cbind(average(ctrl),average(mut)))
    }
  }
  name_blocks(blocks)
}
subset_blocks <- function(blocks,index) lapply(blocks,function(b) {
  b$values <- b$values[index,,drop=FALSE]
  b
})
# Average all usable neighbors within distance of the bin start,
# on the same chromosome. Omit the focal observation. For an isolated
# bin keep the original denominator of one and record count zero.
neighborhood <- function(x,d,distance=100000L) {
  result <- matrix(0,nrow(x),ncol(x))
  n <- integer(nrow(x))
  for (chr in autosomes) {
    i <- which(d$chrom==chr)
    p <- d$start[i]
    stopifnot(!is.unsorted(p,strictly=TRUE))
    a <- findInterval(p-distance,p,left.open=TRUE)
    b <- findInterval(p+distance,p)
    n[i] <- b-a-1L
    for (j in seq_len(ncol(x))) {
      values <- x[i,j]
      cumulative <- c(0,as.numeric(stats::filter(values,1,method="recursive")))
      result[i,j] <- (cumulative[b+1L]-cumulative[a+1L]-values)/pmax(1L,n[i])
    }
  }
  colnames(result) <- colnames(x)
  list(count=n,values=result)
}
# Build the activity design from the date cells. For the matched-pair
# sensitivity, only the RNA observations retain a pair identifier.
date_design <- function(blocks,midpoint=TRUE,rna_pairs=FALSE) {
  keys <- dplyr::bind_rows(lapply(blocks,function(b)
    data.frame(label=b$label,day=b$day,pair=if (rna_pairs && endsWith(b$label,"R")) b$pair else "0")))
  id <- paste(keys$label,keys$day,keys$pair)
  runs <- split(seq_along(blocks),factor(id,levels=unique(id)))
  samples <- keys[!duplicated(id), ]
  values <- lapply(runs,function(index) {
    a <- Reduce("+",lapply(blocks[index],"[[","values"))/length(index)
    cbind(change=a[,2]-a[,1],level=if (midpoint) (a[,2]+a[,1])/2 else a[,1])
  })
  design <- do.call(cbind,values)
  key <- samples[rep(seq_len(nrow(samples)),each=2L), ]
  key$label <- paste0(key$label,c("","_L"))
  colnames(design) <- paste(key$label,key$day,key$pair,sep="_")
  stopifnot(!anyDuplicated(colnames(design)))
  list(key=key,matrix=design)
}
