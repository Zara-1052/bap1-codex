# 75_shared_regions/region_changes.R
# Region IDs are indices into the tables in 71. A peak and a gene
# with the same id are unrelated. Join within the same type only.
source("75_shared_regions/comparable_dyads.R")
shared_profiles <- function(mode=NULL) {
  pieces <- lapply(chromosomes,function(chr) {
    x <- readRDS(file.path(common_dir,"regions",paste0(chr,".rds")))
    if (is.null(mode)) x else x[x$mode %in% mode, ]
  })
  dplyr::bind_rows(pieces)
}
# A profile is in percent, all differences are in percentage points.
# WT refers to a merged track even for a WT1-only raw comparison.
region_effects <- function(x) {
  d <- data.frame(x[c("id","chrom","window","n")],
         raw_m=x$obsTK_m-x$obsWT_m,raw_h=x$obsTK_h-x$obsWT_h,
         raw_s=x$obsTK_s-x$obsWT_s,raw_clip=x$obsTK_clip-x$obsWT_clip,
         pub_h=x$tk_h-x$wt_h,pub_m=x$tk_m-x$wt_m,
         ba_h=x$aK_h-x$aC_h,ba_m=x$aK_m-x$aC_m,
         dev_h=x$wt_h-x$p7_h,dev_m=x$wt_m-x$p7_m,
         baDev_h=x$aC_h-x$eC_h,baDev_m=x$aC_m-x$eC_m)
  d$raw_clip_bias <- d$raw_clip-d$raw_h
  d$published_minus_signed <- d$pub_h-d$raw_h
  d
}
# Select measured genes or anchors in the order of the region table.
# A paired anchor must have coverage in both windows. Keep the two
# denominators and the underlying zero-based row numbers.
paired_windows <- function(x,mask,gene=FALSE) {
  first <- if (gene) "gene" else "core"
  primary <- x[x$window==first & mask[x$id+1L] %in% TRUE, ]
  if (gene) return(list(gene=primary))
  other <- x[x$window=="flank", ]
  j <- match(primary$id,other$id)
  core <- primary[!is.na(j), ]
  flank <- other[j[!is.na(j)], ]
  stopifnot(identical(core$id,flank$id),identical(core$chrom,flank$chrom))
  list(core=core,flank=flank)
}

# A gene or element gets one vote. Retain all contributing regions
# when resampling chromosomes, with no interval below ten chromosomes.
region_draws <- function(values,chrom,draws) {
  block <- match(chrom,chromosomes)
  stopifnot(!anyNA(block),all(is.finite(values)))
  n <- tabulate(block,nbins=19L)
  total <- matrix(0,19L,ncol(values),dimnames=list(chromosomes,colnames(values)))
  partial <- rowsum(values,block)
  total[as.integer(rownames(partial)), ] <- partial
  den <- drop(draws %*% n)
  samples <- (draws %*% total)/ifelse(den>0,den,NA_real_)
  if (sum(n>0)<10L) samples[-1, ] <- NA_real_
  samples
}
region_intervals <- function(samples) {
  good <- colSums(!is.finite(samples))==0
  interval <- matrix(NA_real_,ncol(samples),2L)
  if (any(good)) interval[good, ] <- chromosome_limits(samples[-1,good,drop=FALSE])
  data.frame(term=colnames(samples),estimate=samples[1, ],lo=interval[,1],
             hi=interval[,2],row.names=NULL)
}

# Three comparisons on exactly the same genes. At each depth check
# the concordance of raw, deposited and Bap1 effects separately.
gene_associations <- function(genes,depths=c(1L,10L,25L)) {
  correlations <- list()
  for (cutoff in depths) {
    use <- genes[genes$n>=cutoff, ]
    if (nrow(use)<25L) next
    for (mark in c("h","m")) {
      raw <- use[[paste0("raw_",mark)]]
      lab <- use[[paste0("ba_",mark)]]
      track <- use[[paste0("pub_",mark)]]
      correlations[[paste(mark,cutoff)]] <- data.frame(minimum=cutoff,n=nrow(use),mark,
                   rho_raw_lab=cor(raw,lab,method="spearman"),rho_raw_pub=cor(raw,track,method="spearman"),
                   rho_pub_lab=cor(track,lab,method="spearman"))
    }
  }
  dplyr::bind_rows(correlations)
}
