# 54_tissue/tissue_dyads.R
# Keep the measured CpGs in the same order as the 53g windows.
# The two P21 series have the same genotype order, but different GSMs.
source("53_sequence/public_measurements.R")
whole_ids <- paste0("GSM",5005415:5005422)
tissue_dyads <- function(chr,pop) {
  x <- source_indices(chr,pop)
  li <- li_dyads(chr,x$all)
  colnames(li$value) <- colnames(li$depth) <- li_samples
  sorted <- gu_dyads(chr,x$common)
  cortex <- readRDS(file.path("54_tissue/cortex",paste0(chr,".rds")))
  stopifnot(identical(colnames(cortex$milli),whole_ids),
            all(cortex$pos[x$common]==pop$grid[pop$sub]))
  whole <- cortex$milli[x$common, ,drop=FALSE]/10
  both <- x$exact & sorted$complete & complete.cases(whole)
  list(whole=whole,sorted=sorted$value,whole_ok=x$exact & complete.cases(whole),
       sorted_ok=x$exact & sorted$complete,both=both,li=li)
}

# The five screens use counts from a separate WGBS experiment.
# The last asks for high retention even in the knockout libraries.
li_profiles <- function(tissue) {
  a <- tissue$li$value
  n <- tissue$li$depth
  valid <- tissue$both & rowSums(n[,1:4]<5)==0 & rowSums(n[,5:12]<2)==0
  birth <- Reduce("+",lapply(5:10,function(i) a[,i]))/6
  late <- (a[,1]+a[,2])/2
  lower <- pmin(birth,late)
  upper <- pmax(birth,late)
  list(all=tissue$both,high=valid & lower>=90,mid=valid & lower>=40 & upper<80,
       low=valid & upper<10,consistent=valid & rowSums(a[,c(1,2,5:10)]<85)==0,
       constitutive=valid & rowSums(a<85)==0)
}
