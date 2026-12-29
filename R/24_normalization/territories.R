# 24_normalization/territories.R
# Common coordinate calculations. Each 50 bp bin is zero based in
# exported coordinates and one based when indexing a vector in R.
source("shared/measurements.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("23_peak_coordinates/full_peak_definition.R")
marks <- c("H2AK119ub","H3K27ac","H3K27me3")
windows <- function(x,k) {
  padding <- (-length(x))%%k
  matrix(c(x,rep(0,padding)),nrow=k)
}
nearby <- function(x,bp) {
  radius <- as.integer(bp/50L)
  sums <- c(0L,cumsum(x))
  i <- seq_along(x)
  ends <- pmin(i+radius,length(x))
  starts <- pmax(i-radius,1L)
  sums[ends+1L]>sums[starts]
}
adult_limits <- function(chr) {
  d <- readRDS(file.path(overlay_root,"labels",paste0(chr,".rds")))
  list(class=as.integer(d$lab),overlay=as.integer(d$ovl),readable=d$lab!=7L)
}
esc_limits <- function(chr) {
  d <- readRDS(file.path("27_esc/tables/composition/nonvector/labels",paste0(chr,".rds")))
  list(class=as.integer(d$class),overlay=integer(length(d$class)),
       readable=bitwAnd(as.integer(d$mask),1L)==0L)
}

# Pandas wrote single-precision readability fractions before the R
# count models used the 0.5 cutoff. Use the same 10-value float32 mean
# to recover its exact behavior for bins close to that boundary.
mean_ten <- function(values) {
  np <- reticulate::import("numpy",convert=FALSE)
  x <- np$ascontiguousarray(t(windows(values,10L)),dtype="float32")
  as.numeric(reticulate::py_to_r(np$mean(x,axis=1L,dtype="float32")))
}

# Contributions to the TMM peak set. Adult classes are disjoint.
# In ESC combine overlapping or contiguous WT and KO peaks.
peak_panels <- function(repos,conway) {
  source <- c(H2AK119ub="PI/adult/K119ub",H3K27ac="fullpeak/K27ac",H3K27me3="fullpeak/K27me3")
  catalog <- list()
  for (mark in names(source)) {
    groups <- c("up","down","invariant")
    pieces <- setNames(lapply(groups,function(k) full_peak_bed(file.path(repos,"early-modality/data",
       paste0(source[[mark]],"_fullpeak_",k,".bed")))),groups)
    catalog[[paste0("adult_",mark)]] <- rbindlist(pieces,idcol="label")
  }
  for (kind in c("H2AK119ub","H3K27me3")) {
    names <- if (kind=="H2AK119ub") c("GSM4958805","GSM4958806") else c("GSM4958808","GSM4958809")
    peaks <- rbindlist(lapply(names,function(k) conway[[k]][,.(chrom,start,end)]))
    union <- peaks[,{
      ranges <- IRanges::reduce(IRanges::IRanges(start+1L,end),min.gapwidth=1L)
      list(start=IRanges::start(ranges)-1L,end=IRanges::end(ranges))
    },by=chrom]
    union[,label:="consensus"]
    catalog[[paste0("esc_",kind)]] <- union
  }
  # No usable ESC H3K36me2 peak set was available. Use the original
  # fixed H2AK119ub regions for this negative control and the inputs.
  catalog$esc_H3K36me2 <- copy(catalog$esc_H2AK119ub)
  catalog$esc_input <- copy(catalog$esc_H2AK119ub)
  lapply(catalog,function(x) {
    x[,ci:=match(chrom,mouse_autosomes)-1L]
    setorder(x,ci,start)
    stopifnot(!anyNA(x$ci),all(x$end>x$start),all(x[,all(start>=shift(end,fill=0L)),by=ci]$V1))
    x[,.(chrom,start,end,label,ci)]
  })
}
