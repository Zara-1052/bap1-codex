# 58_evoc/section_58o_independent_timing.R
# Is the timing result present without any sequence-based orientation?
# Unit: a gain dyad observed on both strands in every EM and evoC pool.
# Inputs: the two returned binary archives, 57b control labels, 45a pool IDs and 01 donor bridge.
# Outputs: tables/timing_check.tsv and timing_selection.rds. Independent of 58n's estimates.
# Working directory: research/R
# Rscript 58_evoc/section_58o_independent_timing.R

source("shared/precision.R")
evoc <- "../investigations/evoc_strands/input/evoc_strands.zip"
em <- "../investigations/em_strands/input/cg_strands.zip"
root <- "58_evoc/tables"
labels <- read.delim("57_em/tables/reference_labels.tsv.gz")
samples <- read.delim("45_acquisition/tables/libraries.tsv")$sample_id
other <- unique(read.delim("01_measurements/tables/deep_EM_evoC.tsv")$em_sample)
N <- nrow(labels)

# 1. Read the two independent byte formats directly. Recover
# integer EM calls from the reported hundredths of a percent.
evoc_calls <- function(id) {
  h <- unz(evoc,paste0(id,".bin"),open="rb")
  on.exit(close(h))
  raw <- readBin(h,"integer",n=10L*N,size=2L,signed=FALSE,endian="little")
  stopifnot(length(raw)==10L*N)
  a <- matrix(raw,nrow=10L)
  n <- a[c(3,8),]+a[c(4,9),]
  list(T=a[c(3,8),]/n,H=a[c(2,7),]/n,n=n)
}
em_calls <- function(id) {
  h <- unz(em,paste0(id,".bin"),open="rb")
  on.exit(close(h))
  raw <- readBin(h,"raw",n=N*12L)
  stopifnot(length(raw)==12L*N)
  a <- matrix(as.integer(raw),nrow=6L)
  n <- as.vector(c(1,256,65536,16777216)%*%a[1:4,])
  rate <- a[5,]+256*a[6,]
  m <- floor(n*rate/10000+.5)
  stopifnot(all(abs(m*10000-n*rate)<=n/2))
  list(n=matrix(n,2),T=matrix(m/n,2))
}
first <- setNames(lapply(samples,evoc_calls),samples)
second <- setNames(lapply(other,em_calls),other)
minimum <- function(calls) do.call(pmin,lapply(calls,function(x) pmin(x$n[1,],x$n[2,])))
eligible <- labels$wide & labels$tail==1 & minimum(first)>=2 & minimum(second)>=1

# 2. Select gains by control means, without strand predictors.
# Form the determinant as a difference of directly interpolated
# products. Correct the repeated-read covariance separately.
records <- selection <- list()
for (i in 1:2) for (j in 1:2) for (sex in c("F","M")) {
  early <- rowMeans(labels[paste0("total",i-1L+c(0,2))])
  late <- rowMeans(labels[paste0("total",j-1L+c(8,10))])
  take <- which(eligible & late-early>=20)
  selection[[paste0(i,j,sex)]] <- take
  e <- first[[paste0("evoC-Bap1-P12-ctrl-",sex,"-",3-i)]]
  adult <- first[[paste0("evoC-Bap1-ctrl-",sex,if (j==1) "-B2" else "")]]
  m <- first[[paste0("evoC-Bap1-mut-",sex,if (j==1) "-B2" else "")]]
  alt <- second[[paste0("mut_",sex,3-j)]]
  average <- function(x) colMeans(x$T[,take])
  gap <- function(x) x[1,take]-x[2,take]
  determinant <- function(level) {
    u <- level-average(e)
    v <- average(adult)-level
    basis <- function(mark) u*gap(adult[[mark]])+v*gap(e[[mark]])
    gap(m$T)*basis("H")-gap(m$H)*basis("T")
  }
  covariance <- function(mark) gap(m[[mark]]*(1-m$T)/(m$n-1))/2
  bias <- covariance("T")*(gap(adult$H)-gap(e$H))-covariance("H")*(gap(adult$T)-gap(e$T))
  baseline <- determinant(average(m))
  modes <- list(other=determinant(average(alt)),corrected=baseline-bias,raw=baseline)
  for (mode in names(modes)) records[[length(records)+1L]] <-
      data.frame(i,j,sex,mode,n=length(take),estimate=mean(modes[[mode]])*1e6)
}
result <- do.call(rbind,records)
print(aggregate(estimate~mode,result,mean))
saveRDS(selection,file.path(root,"timing_selection.rds"))
write_precise(result,file.path(root,"timing_check.tsv"))
cat(nrow(result),"independent estimates in",root,"\n")
