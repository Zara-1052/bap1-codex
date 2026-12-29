# 68_sites/section_68ns04_boundary_arithmetic.R
# Can accumulation order change which windows look marginal at an age cutoff?
# Unit: one 500 bp window, separate for every control split near either cutoff.
# Inputs: 53g single-precision means and 68ns01 integer counts.
# Outputs: tables/boundary_arithmetic.tsv, including all recuts and unchanged decisions.
# Working directory: research/R
# Rscript 68_sites/section_68ns04_boundary_arithmetic.R

source("68_sites/linked_counts.R")
np <- reticulate::import("numpy",convert=FALSE)
pools <- dna_pools()
candidates <- list()
# 1. Each stored mean is within 1e-5 of its full-precision value (68ns01).
# A difference of means can move by up to twice that bound. Use a
# slightly wider search here, then reapply the exact inclusive cutoffs.
for (chr in autosomes) {
  table <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$windows
  totals <- as.matrix(table[paste0("total",0:15)])
  near <- list()
  for (key in age_screens) {
    p <- age_roles(as.integer(substr(key,1,1)),as.integer(substr(key,2,2)),pools)$screen
    change <- (totals[,p[3]]+totals[,p[4]])/2-(totals[,p[1]]+totals[,p[2]])/2
    j <- which(table$wide & pmin(abs(abs(change)-20),abs(abs(change)-5))<=3e-5)
    if (!length(j)) next
    group <- ifelse(abs(change[j])<10,"stable",ifelse(change[j]>0,"gain","loss"))
    near[[key]] <- data.frame(chrom=chr,tile=j,start=table$start[j],n=table$n[j],group,split=key,
                              stored=change[j])
  }
  x <- dplyr::bind_rows(near)
  if (!nrow(x)) next
  d <- linked_chrom(chr)
  slice <- which(d$region %in% x$tile)
  id <- d$region[slice]
  hit <- match(x$tile,unique(id))
  sizes <- rle(id)$lengths
  stopifnot(all(x$n==sizes[hit]),all(d$start[x$tile]==x$start))

  # 2. The first diagnostic in 68ns01 uses a sequential R sum.
  # Reconstruct the earlier accumulation with the same integer counts.
  # NumPy supplies only the floating-point reduction of consecutive
  # rows within each window, with the original storage order.
  total <- d$lab[slice,,"total"]
  depth <- total+d$lab[slice,,"C"]
  percent <- 100*total/depth
  sequential <- rowsum(percent,id,reorder=FALSE)/sizes
  first <- as.integer(c(0L,head(cumsum(sizes),-1L)))
  historical <- reticulate::py_to_r(np$add$reduceat(np$ascontiguousarray(percent),
                     np$asarray(as.list(first),dtype="int64"),axis=0L))/sizes
  delta <- function(m) {
    e <- as.integer(substr(x$split,1,1))
    a <- as.integer(substr(x$split,2,2))
    (m[cbind(hit,a+8)]+m[cbind(hit,a+10)])/2-(m[cbind(hit,e)]+m[cbind(hit,e+2)])/2
  }
  x$sequential <- delta(sequential)
  x$historical <- delta(historical)
  classify <- function(v) ifelse(x$group=="stable",abs(v)<=5,ifelse(x$group=="gain",v>=20,v<= -20))
  x$member <- classify(x$stored)
  stopifnot(all(x$member==d$masks[cbind(x$tile,match(paste(x$group,x$split,sep="_"),colnames(d$masks)))]))
  x$changed_sequential <- classify(x$sequential)!=x$member
  x$changed_historical <- classify(x$historical)!=x$member
  candidates[[chr]] <- x
  cat(chr,nrow(x),"near-cutoff assignments\n")
}
sensitivity <- dplyr::bind_rows(candidates)
print(with(sensitivity,table(changed_sequential,changed_historical)))
print(subset(sensitivity,changed_sequential!=changed_historical),digits=17)
write_precise(sensitivity,file.path(nano_site_tables,"boundary_arithmetic.tsv"))
cat("Saved cutoff sensitivity for",nrow(sensitivity),"assignments in",nano_site_tables,"\n")
