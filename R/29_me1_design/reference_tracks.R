# 29_me1_design/reference_tracks.R
# Candidate H3K27me3 signals from a pair of generic BigWigs.
# Compare positions, amplitudes and native support against
# individual tracks and paired fragments on the same 50 bp grid.
source("29_marker_signals/proxy_tracks.R")
study_root <- "29_me1_design/tables"
reference_files <- function() {
  directory <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"sdsc/bigwigs")
  receipt <- fread("02_chromatin_signals/tables/reference_identity.tsv")
  use <- file.path(directory,paste0("H3K27me3",c("Ctrl","Mut"),".bw"))
  x <- receipt[match(use,path)]
  stopifnot(all(x$size==file.size(use)),all(x$sha256==fingerprint(use)))
  data.table(group=c("ctrl","mut"),path=use,sha=x$sha256)
}
candidate_grid <- function(path,chr) {
  # Expand continuous 50 bp runs and check six off-grid
  # means against the direct BigWig decoder, as in 02b.
  x <- read_bigwig(path,chr)
  length_bp <- bp[[chr]]
  stopifnot(attr(x,"chrom_length")==length_bp,all(x$start==c(0L,head(x$end,-1L))),
      all(x$start%%50L==0L),tail(x$end,1L)==length_bp,all(x$value>=0))
  signal <- rep(x$value,ceiling(x$end/50)-x$start%/%50L)
  stopifnot(length(signal)==ceiling(length_bp/50))
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(4518L+as.integer(sub("chr","",chr)))
  a <- as.integer(reticulate::py_to_r(rng$integers(3200000L,as.integer(length_bp-100000L),6L)))
  b <- a+vapply(a,function(i)as.integer(reticulate::py_to_r(rng$integers(501L,20089L))),1L)
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(bw$close())
  direct <- vapply(1:6,function(i)reticulate::py_to_r(bw$stats(chr,a[i],b[i],type="mean",exact=TRUE))[[1L]],0)
  observed <- signal_mean(signal,a,b)
  stopifnot(all(abs(direct-observed)<=2e-5+5e-6*abs(direct)))
  list(signal=signal,checks=data.table(chrom=chr,start=a,end=b,direct,observed))
}
# A measured bin exclusive to one preparation can distinguish
# its contribution even when several profiles are correlated.
single_library_support <- function(panel,target,meta,file,chr,method) {
  np <- reticulate::import("numpy",convert=FALSE)
  present <- panel>0
  total <- rowSums(present)
  available <- target>0
  log_target <- log1p(target)
  steps <- diff(log_target)
  rows <- list()
  for (i in seq_len(nrow(meta))) {
    x <- panel[,i]
    unique_to <- present[,i] & total==1L
    hit <- sum(available & unique_to)
    stopifnot(any(unique_to))
    if (method=="plot") {
      # The plotted intensity was stored and logged in
      # single precision. Integer fragment counts used double.
      z <- array_from_file(np$log1p(np$array(x,dtype="float32")))
      change <- float32(diff(z))
    } else {
      z <- log1p(x)
      change <- diff(z)
    }
    rows[[i]] <- cbind(file=file,chrom=chr,site_type=method,meta[i,.(group,key,track,age)],
         n=length(target),pos=sum(available),support=sum(present[,i]),covered=sum(available & present[,i]),
         absent_total=sum(available & total==0L),n_private=sum(unique_to),n_private_detected=hit,
         rate=hit/sum(unique_to),corr=cor(log_target,z),step=cor(steps,change))
  }
  rbindlist(rows)
}
# If a positive value lies outside all four tracks, no linear
# combination of those tracks can reproduce that observation.
track_mixture <- function(panel,target,meta,file,chr) {
  rows <- list()
  for (group_name in sort(unique(meta$group))) {
    ids <- which(meta$group==group_name)
    x <- panel[,ids]
    stopifnot(ncol(x)==4L)
    positive <- target>0
    seen <- rowSums(x>0)>0
    coefficients <- solve(crossprod(x),crossprod(x,target))
    fitted <- as.vector(x%*%coefficients)
    stats <- data.table(file,chrom=chr,group=group_name,n=length(target),positive=sum(positive),
         uncovered=sum(positive & !seen),extra=sum(!positive & seen),missing_fraction=sum(positive & !seen)/sum(positive),
         r2=1-sum((target-fitted)^2)/sum((target-mean(target))^2),first_step_r=cor(diff(fitted),diff(target)))
    rows[[group_name]] <- cbind(stats,as.data.table(as.list(setNames(as.vector(coefficients),meta$track[ids]))))
  }
  rbindlist(rows,fill=TRUE)
}
