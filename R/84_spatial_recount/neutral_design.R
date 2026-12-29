# 84_spatial_recount/neutral_design.R
# The review used the same control information as the main fit in
# a different order. Keep outcomes outside this design.
source("84_spatial_recount/scale_choices.R")
element_dna <- function(peaks) {
  data <- lapply(central_bands,function(z) {
    x <- panel_dna(z)
    y <- x[match(peaks$row,x$row), ]
    stopifnot(identical(y$row,peaks$row))
    y
  })
  setNames(data,central_bands)
}
# Prepare one control design per DNA calibration fold. Some excluded
# peaks have no reference CGs. Only selected rows reach the optimizer.
baseline_features <- function(peaks,dna,signal,fold) {
  out <- list(prom=as.numeric(peaks$prom),island=as.numeric(peaks$island),
              log_length=log_values(peaks$end-peaks$start,"e"),
              log_n_centers=log_values(peaks$n_atac+1,"e"),neighbors=log_values(peaks$active25+1,"e"))
  for (z in central_bands) {
    v <- dna[[z]]
    out[[paste0(z,"_density")]] <- log_values(v$nref+1,"e")
    out[[paste0(z,"_gc")]] <- (v$nC+v$nG)/v$width
    out[[paste0(z,"_readable")]] <- v$readable/v$width
    out[[paste0(z,"_frac")]] <- v$nCG/ifelse(v$nref>0,v$nref,NA_real_)
    for (age in c("early","adult")) {
      start <- if (age=="early") 0L else 8L
      for (mark in c("T","H")) {
        key <- paste(z,age,mark,sep="_")
        female <- v[[paste0(mark,start+fold)]]
        male <- v[[paste0(mark,start+2L+fold)]]
        out[[key]] <- (female+male)*.5
        if (mark=="T") out[[paste0(key,"_sq")]] <- out[[key]]^2
      }
    }
  }
  for (k in c("k27","ac","ub")) out[[paste0(k,"_p")]] <- signal[[paste("full","P12",k,"ctrl",sep="_")]]
  for (k in c("k4","k27","atac","k36me2")) for (z in c("core","outer"))
    out[[paste(k,z,sep="_")]] <- signal[[paste(z,"adult",k,"ctrl",sep="_")]]
  as.data.frame(out)
}
add_calibration <- function(x,signal,r) {
  for (k in c("ub","ac")) for (z in c("full","outer")) {
    day <- r[[paste0("cal_",k)]]
    x[[paste(k,z,sep="_")]] <- signal[[paste(z,k,day,"ctrl",sep="_")]]
  }
  x
}
# Grouping by these three fields is enough to recover the nominations.
# The calibration fold and test date cannot affect group selection.
nomination_frames <- function() {
  d <- readRDS(file.path(audit_tables,"classified.rds"))
  d <- d[d$group!="other", ]
  split(d[c("row","group")],paste(d$split,d$method,d$rule))
}
# A compact record of every number entering the model. Use row order
# (all features at the first peak, then all features at the second).
input_identity <- function(x,arms,fit) {
  bytes <- writeBin(as.vector(t(as.matrix(x))),raw(),size=8L,endian="little")
  data.frame(fit,n=nrow(x),fields=paste(names(x),collapse=" "),arms=paste(arms,collapse=" "),
             design=digest::digest(bytes,algo="sha256",serialize=FALSE))
}
