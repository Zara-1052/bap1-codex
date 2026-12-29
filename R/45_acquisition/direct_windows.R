# 45_acquisition/direct_windows.R
# Read the mixed 200-byte records from 45q. Interleaved columns are
# total, mc and hmc within each of the 16 pools in the recorded order.
read_direct_windows <- function(chr,dir="45_acquisition/direct") {
  file <- file.path(dir,paste0(chr,".bin"))
  size <- file.size(file)
  stopifnot(size%%200==0)
  records <- matrix(readBin(file,raw(),n=size),nrow=200L)
  n <- ncol(records)
  labels <- matrix(readBin(as.raw(records[1:8, ]),integer(),n=2L*n,size=4L,endian="little"),ncol=2L,byrow=TRUE)
  values <- readBin(as.raw(records[-(1:8), ]),numeric(),n=48L*n,size=4L,endian="little")
  mat <- matrix(values,nrow=n,byrow=TRUE)
  colnames(mat) <- as.vector(outer(c("total","mc","hmc"),0:15,paste0))
  stopifnot(all(labels[,1]%%500L==0),all(diff(labels[,1])>0L),min(labels[,2])>=1L)
  list(start=labels[,1],n=labels[,2],rates=mat)
}
