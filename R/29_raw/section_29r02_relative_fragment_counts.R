# 29_raw/section_29r02_relative_fragment_counts.R
# Do normalized fragment counts support the contrasts seen in signal tracks?
# Unit    one matched high-to-low ratio in an individual library, then a paired change
# Inputs  29c11 individual midpoint and overlap counts and 29r01 summit weights
# Outputs 29_raw/tables/ fragment site counts, library ratios, paired and Welch estimates
# From research/R in mariner_env run
# Rscript 29_raw/section_29r02_relative_fragment_counts.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
d <- joint_sites()
weights <- readRDS(file.path(out,"raw_weights.rds"))
marks <- strsplit(Sys.getenv("BAP1_POLYCOMB_MARKS","early,ring,adult,me1,ac"),",",fixed=TRUE)[[1L]]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(all(marks %in% c("early","ring","adult","me1","ac","ub","k4")))
for (w in weights) stopifnot(identical(rownames(w),d$landmark))

# 29r02.1  Follow one comparison from the counts to the effect ----
# The first four columns of the P12 panel are controls. Each data
# column has its own high-quality autosomal denominator. Multiplying
# both arms by that same factor leaves their per-library ratio intact.
early <- fragment_panel("early",d)
m <- window_counts(early,"map30","local")
acquired <- weights$acquired
print(m$raw[1:4,])
high <- as.vector(crossprod(acquired[,1],m$cpm))
low <- as.vector(crossprod(acquired[,2],m$cpm))
relative <- log2(high/low)
print(data.table(sample=early$key$key,high,low,relative))
print(paired_or_welch(relative))

# 29r02.2  Compare library-number pairs or allow unequal variances ----
# Each alternative fragment rule has a corresponding depth. In
# RING1B the earlier pair is separate from the three primary pairs.
# For P12, report both two-pair batches as additional sensitivity tests.
effect_estimate <- function(logratio,upper,lower,keep) {
  v <- logratio[keep]
  n <- length(v)%/%2L
  before <- seq_len(n)
  after <- before+n
  hi <- log2(upper[keep])
  lo <- log2(lower[keep])
  paired <- paired_or_welch(v)
  welch <- paired_or_welch(v,paired=FALSE)
  data.table(n=n,estimate=paired$estimate,low=paired$low,high=paired$high,
       welch_low=welch$low,welch_high=welch$high,
       min_pair=min(v[after]-v[before]),max_pair=max(v[after]-v[before]),
       all_cross_min=min(v[after])-max(v[before]),all_cross_max=max(v[after])-min(v[before]),
       high_change=mean(hi[after])-mean(hi[before]),low_change=mean(lo[after])-mean(lo[before]))
}
cohorts <- function(mark,key) {
  keep <- list(primary=key$role=="primary")
  if (mark=="ring") {
    keep$earlier <- !keep$primary
    keep$all <- rep(TRUE,nrow(key))
  }
  if (mark=="early") {
    keep$batch1 <- key$rep<=2L
    keep$batch2 <- key$rep>=3L
  }
  for (i in keep) {
    n <- sum(i)%/%2L
    stopifnot(all(key$condition[i]==rep(c("ctrl","mut"),each=n)),
              identical(key$rep[i][1:n],key$rep[i][n+1:n]))
  }
  keep
}

# 29r02.3  Reweight both arms after the flank mask ----
# The 20,001 bp window must be free of both blacklists and assembly
# gaps before subtracting the center. Template overlaps cannot be
# subtracted this way, since one fragment might intersect both parts.
compare_mark <- function(mark) {
  if (mark=="k4") {
    # Preserve the full H3K4me3 roster and its counts. A fourth
    # mutant library was unavailable in this historical panel.
    partial <- fragment_panel(mark,d,paired=FALSE)
    print(partial$key[,.(key,condition,rep)])
    stopifnot(nrow(partial$key)==7L,sum(partial$key$condition=="ctrl")==4L)
    write_precise(partial$key[,.(key,condition,rep)],file.path(out,"unpaired_k4.tsv"))
    return(TRUE)
  }
  path <- if (mark=="ub") file.path(out,"extension") else out
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  panel <- fragment_panel(mark,d)
  key <- panel$key[,.(key,condition,rep,role)]
  keep <- cohorts(mark,key)
  readings <- results <- trace <- list()
  for (method in modes) {
    for (region in c("local","flank","core","near","body")) {
      if (region=="flank" && method=="overlap") next
      measured <- window_counts(panel,method,region)
      if (region=="local" && method %in% c("map30","unique")) {
        trace[[method]] <- data.table(landmark=rep(d$landmark,nrow(key)),mode=method,
           sample=rep(key$key,each=nrow(d)),raw=as.vector(measured$raw),CPM=as.vector(measured$cpm))
        setnames(trace[[method]],"sample","key")
      }
      eligible <- if (region=="flank") panel$wide_clean else rep(TRUE,nrow(d))
      for (name in names(weights)) {
        w <- weights[[name]]
        h <- normalise_weights(w[,1]*eligible)
        l <- normalise_weights(w[,2]*eligible)
        high <- as.vector(crossprod(h,measured$cpm))
        low <- as.vector(crossprod(l,measured$cpm))
        if (min(high,low)<=0) stop("No signal for ",mark," ",name," ",method," ",region)
        ratios <- log2(high/low)
        id <- data.table(group=name,mode=method,region=region)
        readings[[length(readings)+1L]] <- cbind(id,key,data.table(high_cpm=high,low_cpm=low,logratio=ratios))
        effect <- rbindlist(lapply(keep,function(i) effect_estimate(ratios,high,low,i)),idcol="cohort")
        results[[length(results)+1L]] <- cbind(id,effect,data.table(ess_high=1/sum(h^2),ess_low=1/sum(l^2),
                                                   n_high=sum(h>0),n_low=sum(l>0)))
      }
    }
  }
  estimates <- rbindlist(results)
  stopifnot(!anyDuplicated(estimates,by=c("group","mode","region","cohort")))
  print(estimates[mode=="map30" & region=="local" & cohort=="primary",.(group,n,estimate,low,high)])
  write_precise(estimates,file.path(path,paste0("fragment_effects_",mark,".tsv.gz")))
  write_precise(rbindlist(readings),file.path(path,paste0("fragment_readouts_",mark,".tsv.gz")))
  write_precise(rbindlist(trace),file.path(path,paste0("fragment_sites_",mark,".tsv.gz")))
  cat("Saved",nrow(estimates),"effects for",mark,"under",path,"\n")
  TRUE
}
completed <- parallel::mclapply(marks,compare_mark,mc.cores=workers)
bad <- which(!vapply(completed,isTRUE,TRUE))
if (length(bad)) stop(marks[bad[1]]," ",completed[[bad[1]]])
