# 82_spatial_matches/matched_dna.R
# Aggregate in three steps. Give peaks their assigned weight, keep
# the 19 deletion estimates together, and only then average repeated
# observations of the same physical DNA pools.
source("82_spatial_matches/matched_weights.R")
# One sparse matrix row per arm, rotation, calibration half and
# chromosome. Column j always refers to a row of the compact panel.
block_weights <- function(w,panel) {
  stopifnot(!anyDuplicated(panel$row),min(w$w)>=0,all(is.finite(w$w)))
  x <- data.table::as.data.table(w)
  x[,number:=.GRP,by=allocation_keys]
  key <- as.data.frame(x[!duplicated(number),c(allocation_keys,"number"),with=FALSE])
  j <- match(x$row,panel$row)
  stopifnot(identical(key$number,seq_len(nrow(key))),!anyNA(j))
  i <- 19L*(x$number-1L)+panel$chr_n[j]
  matrix <- Matrix::sparseMatrix(i=i,j=j,x=x$w,dims=c(19L*nrow(key),nrow(panel)))
  sums <- matrix(Matrix::rowSums(matrix),nrow=nrow(key),byrow=TRUE)
  full <- rowSums(sums)
  den <- cbind(full,full-sums)
  stopifnot(max(abs(full-1))<1e-7,min(den)>0)
  list(keys=key[allocation_keys],weights=matrix,denominator=den,sites=unique(j))
}
# Return a [group allocation, omission, measure] array. Omit all
# contributions from a chromosome without selecting or fitting again.
assigned_means <- function(blocks,y) {
  x <- as.matrix(y)
  storage.mode(x) <- "double"
  stopifnot(all(is.finite(x[blocks$sites, ])))
  weighted <- as.matrix(blocks$weights%*%x)
  n <- nrow(blocks$keys)
  dim(weighted) <- c(19L,n,ncol(x))
  estimate <- array(NA_real_,c(n,20L,ncol(x)),dimnames=list(NULL,c("full",autosomes),colnames(x)))
  for (j in seq_len(ncol(x))) {
    observed <- t(weighted[, ,j])
    full <- rowSums(observed)
    estimate[, ,j] <- cbind(full,full-observed)/blocks$denominator
  }
  stopifnot(all(is.finite(estimate)))
  estimate
}
# For CG quantities, each calibration half has a measurement in
# each of four age-specific pool pairs. CH is a pair of combined
# tracks. Repetition over these slots gives no between-pool interval.
dna_metrics <- function(y) {
  outcomes <- list()
  for (stage in c("adult","P12")) {
    base <- if (stage=="adult") 8L else 0L
    measured <- function(field,offset) {
      mark <- function(k) y[, ,paste0(k,offset+0:3),drop=FALSE]
      if (field!="share") return(mark(field))
      typed <- mark("M")+mark("H")
      stopifnot(min(typed)>0)
      100*mark("H")/typed
    }
    for (field in c("T","M","H","share")) {
      tag <- paste(stage,field,sep="_")
      control <- measured(field,base)
      outcomes[[tag]] <- measured(field,base+4L)-control
      outcomes[[paste0(tag,"_ctrl")]] <- control
    }
  }
  for (field in panel_contexts) {
    control <- y[, ,paste0(field,"_ctrl"),drop=FALSE]
    outcomes[[field]] <- y[, ,paste0(field,"_mut"),drop=FALSE]-control
    outcomes[[paste0(field,"_ctrl")]] <- control
  }
  outcomes
}
# The P12 held suffix comes from rot in the transferred study. The
# adult held batch comes from fold. Both groups use the same mapping.
keep_pairs <- function(key,stage,transferred) {
  fold <- key$fold
  if (transferred && stage=="P12") fold <- (fold%/%2L)*2L+key$rot
  vapply(0:3,function(j) {
    if (transferred) (fold%/%2L==j%/%2L & fold%%2L!=j%%2L) else j%%2L!=fold
  },logical(nrow(key)))
}
measure_panel <- function(panel,w,transferred,zones) {
  blocks <- block_weights(w,panel)
  key <- blocks$keys
  arms <- c(model_keys,"group")
  labels <- do.call(paste,key[arms])
  code <- match(labels,unique(labels))
  groups <- key[!duplicated(labels),arms]
  # Marker n and sample support are tracked by stable row and assay.
  fields <- c(unlist(lapply(c("T","H","M"),function(k) paste0(k,0:15))),
              unlist(lapply(panel_contexts,function(k) paste(k,c("ctrl","mut"),sep="_"))))
  retain <- list(P12=keep_pairs(key,"P12",transferred),adult=keep_pairs(key,"adult",transferred))
  profiles <- list()
  for (zone in zones) {
    d <- panel_dna(zone)
    stopifnot(identical(d$row,panel$row))
    levels <- assigned_means(blocks,d[fields])
    outcomes <- dna_metrics(levels)
    for (metric in names(outcomes)) {
      x <- outcomes[[metric]]
      combined <- dim(x)[3]==1L
      stage <- if (startsWith(metric,"P12_")) "P12" else "adult"
      y <- matrix(NA_real_,nrow(groups)*20L,4L,dimnames=list(NULL,measured_pairs))
      for (j in 1:4) {
        take <- if (combined) rep(TRUE,nrow(key)) else retain[[stage]][,j]
        size <- tabulate(code[take],nbins=nrow(groups))
        stopifnot(min(size)>0)
        value <- x[take, ,if (combined) 1L else j,drop=FALSE]
        average <- rowsum(matrix(value,nrow=sum(take)),code[take])/size
        y[,j] <- as.vector(t(average))
      }
      profiles[[paste(zone,metric)]] <- data.frame(groups[rep(seq_len(nrow(groups)),each=20L), ],
           zone,metric,omit=rep(0:19,nrow(groups)),y,row.names=NULL)
    }
  }
  dplyr::bind_rows(profiles)
}
