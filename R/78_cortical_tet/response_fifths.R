# 78_cortical_tet/response_fifths.R
# One masked probe can have a different rank after changing the
# reference set. Calculate the rank and all strata anew in each run.
source("78_cortical_tet/comparing_assays.R")

# All laboratory splits follow their sample order (female first,
# then male). Within age and genotype, fold 0 takes samples 1 and 3.
# For the later cortical test, use the verified chip assignments.
split_assays <- function(values,fold,assignment=NULL) {
  train <- test <- ids <- list()
  for (name in names(values)) {
    x <- values[[name]]
    number <- seq_len(ncol(x))
    half <- (number-1L)%%2L
    label <- sub("_.*","",name)
    if (!is.null(assignment) && length(number)==8L) {
      # Both dyes and both chemical treatments agree on inclusion.
      bs <- assignment$half[match(paste0(label,number,"_BS"),assignment$processed)]
      bace <- assignment$half[match(paste0(label,number,"_bACE"),assignment$processed)]
      stopifnot(identical(bs,bace))
      half <- bs
    }
    selected <- which(half!=fold)
    held <- which(half==fold)
    stopifnot(length(selected)>=2L,length(held)>=2L,!length(intersect(selected,held)))
    # Preserve the sample order in the small training means.
    train[[name]] <- Reduce(`+`,lapply(selected,function(j) x[,j]))/length(selected)
    test[[name]] <- x[,held,drop=FALSE]
    ids[[name]] <- data.frame(test_fold=fold,key=name,number,half,
                 use=ifelse(is.na(half),"exclude",ifelse(half==fold,"test","train")))
  }
  list(train=train,test=test,ids=dplyr::bind_rows(ids))
}
# Equal-frequency cut points are right-closed. A tied boundary
# stays in the lower class. Remove repeated break values explicitly.
probe_quantiles <- function(y,groups) {
  # The source converts probabilities to percentiles and back.
  # On the historical probe set a third lies on an observed value.
  # This extra rounding can place that value in the next bin.
  p <- seq(0,1,length.out=groups+1L)
  index <- (length(y)-1L)*((p*100)/100)
  ordered <- sort(y,method="radix")
  left <- ordered[floor(index)+1L]
  right <- ordered[ceiling(index)+1L]
  fraction <- index-floor(index)
  cuts <- ifelse(fraction<.5,left+fraction*(right-left),right-(1-fraction)*(right-left))
  used <- unique(cuts)
  stopifnot(all(is.finite(y)),length(used)>=2L)
  labels <- findInterval(y,used[-c(1L,length(used))],left.open=TRUE)
  list(code=labels,edges=data.frame(requested=groups,boundary=0:groups,value=cuts,
        tied=vapply(cuts,function(k) sum(y==k),integer(1)),repeated=duplicated(cuts)))
}

# Sort within the chosen subset by joint stratum, signed training
# response and original table order. Take the same number from the
# two ends, even with ties. Fewer than five observations give zero.
response_fifths <- function(signal,stratum,use) {
  i <- which(use)
  order_in_set <- i[order(stratum[i],signal[i],i,method="radix")]
  groups <- rle(stratum[order_in_set])
  n <- groups$lengths
  rank <- sequence(n)
  size <- rep(n,n)
  low <- order_in_set[rank<=size%/%5L]
  high <- order_in_set[rank>size-size%/%5L]
  stopifnot(length(low)==length(high),identical(stratum[low],stratum[high]),!length(intersect(low,high)))
  # Signed order preserves both membership and the order of summation.
  index <- integer(length(signal))
  index[low] <- -seq_along(low)
  index[high] <- seq_along(high)
  ties <- !duplicated(data.frame(stratum=stratum[order_in_set],signal=signal[order_in_set]))
  n_unique <- tabulate(rep(seq_along(n),n)[ties],nbins=length(n))
  list(low=low,high=high,index=index,
       counts=data.frame(stratum=groups$values,n,ties=n-n_unique,per_tail=n%/%5L))
}
# First compare low and high responses within each held-out sample.
# Then use these gradients as the individual values in a genotype
# comparison. This never averages over training animals.
held_out_gradient <- function(samples,selection,chip=FALSE) {
  values <- lapply(samples,function(x)
        sample_averages(x,selection$low)-sample_averages(x,selection$high))
  estimate_assays(values,chip_split=chip)
}
training_changes <- function(train) {
  list(KO=train$KO_h-train$WT_h,Hxd=train$Hxd_h-train$WT_h,AK=train$AK_h-train$AC_h)
}
