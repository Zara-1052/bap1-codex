# 59_cerebellar_dnmt/sparse_comparisons.R
# Keep four assignments by twenty versions of the genome together.
# Columns 1, 21, 41 and 61 always represent the full data.
source("59_cerebellar_dnmt/sparse_coefficients.R")
dnmt_full <- 1L+20L*(0:3)
# Use a metric only if it was estimable in each assignment. A failed
# screen cannot turn into a zero or drop out of a four-screen average.
four_screens <- function(data) {
  meta <- data$labels
  by_design <- split(seq_len(nrow(meta)),do.call(paste,meta[c("mode","group","sample")]))
  rows <- values <- list()
  for (key in names(by_design)) {
    i <- by_design[[key]]
    stopifnot(setequal(meta$screen[i],age_screens),length(i)==4L)
    entries <- data$values[i[match(age_screens,meta$screen[i])]]
    common <- Reduce(intersect,lapply(entries,names))
    if (!length(common)) next
    rows[[key]] <- data.frame(meta[rep(i[1],length(common)),c("mode","group","sample")],
                    metric=common,row.names=NULL)
    values[[key]] <- do.call(cbind,lapply(entries,function(x) do.call(rbind,unname(x[common]))))
  }
  list(keys=dplyr::bind_rows(rows),values=do.call(rbind,unname(values)))
}
# For separate library estimates require both controls and both
# deletions. For common strands or common windows average all four
# pairwise differences. These four comparisons reuse the same samples.
equal_libraries <- function(data) {
  keys <- data$keys
  strata <- split(seq_len(nrow(keys)),do.call(paste,keys[c("mode","group","metric")]))
  pairings <- pair_name(dnmt_pairs$control,dnmt_pairs$deletion)
  rows <- effects <- list()
  for (tag in names(strata)) {
    i <- strata[[tag]]
    common <- keys$mode[i[1]] %in% joint_rules
    samples <- if (common) pairings else dnmt_names[1:4]
    j <- i[match(samples,keys$sample[i])]
    if (anyNA(j)) next
    x <- data$values[j,,drop=FALSE]
    if (common) values <- rbind(difference=colMeans(x)) else {
      ctrl <- (x[1,]+x[2,])/2
      mut <- (x[3,]+x[4,])/2
      change <- (x[3,]+x[4,]-x[1,]-x[2,])/2
      stopifnot(max(abs(change-mut+ctrl))<1e-8)
      values <- rbind(control=ctrl,deletion=mut,difference=change)
    }
    info <- keys[rep(i[1],nrow(values)),]
    info$sample <- rownames(values)
    rows[[tag]] <- info
    effects[[tag]] <- values
  }
  list(keys=dplyr::bind_rows(keys,dplyr::bind_rows(rows)),values=rbind(data$values,do.call(rbind,unname(effects))))
}
# Subtraction precedes the chromosome uncertainty calculation. A
# comparison requires the same estimator and the same sample in both arms.
region_differences <- function(data) {
  keys <- data$keys
  status <- do.call(paste,keys[c("mode","sample","metric")])
  rows <- list(keys)
  values <- list(data$values)
  for (j in seq_len(nrow(dnmt_contrasts))) {
    groups <- dnmt_contrasts[j,]
    a <- which(keys$group==groups[1])
    b <- which(keys$group==groups[2])
    other <- b[match(status[a],status[b])]
    paired <- which(!is.na(other))
    if (!length(paired)) next
    tags <- keys[a[paired],]
    tags$group <- paste(groups,collapse="_minus_")
    rows[[j+1L]] <- tags
    values[[j+1L]] <- data$values[a[paired],,drop=FALSE]-data$values[other[paired],,drop=FALSE]
  }
  list(keys=dplyr::bind_rows(rows),values=do.call(rbind,values))
}
# Return results with one complete series per row. These summaries
# use genomic variation conditional on the four measured libraries.
sparse_intervals <- function(data) {
  keys <- data$keys
  x <- data$values
  stopifnot(nrow(x)==nrow(keys),ncol(x)==80L,all(is.finite(x)),!anyDuplicated(keys))
  full <- x[,dnmt_full,drop=FALSE]
  colnames(full) <- age_screens
  mean <- Reduce("+",lapply(dnmt_full,function(j) x[,j+0:19,drop=FALSE]))/4
  omitted <- mean[,-1]
  se <- sqrt(18/19*rowSums((omitted-rowMeans(omitted))^2))
  value <- mean[,1]
  width <- qt(.975,18)*se
  summary <- data.frame(keys,value,lo=value-width,hi=value+width,se,
         screen_min=apply(full,1,min),screen_max=apply(full,1,max),row.names=NULL)
  main <- !grepl("_minus_",keys$group)
  splits <- data.frame(keys[main,],full[main,],check.names=FALSE,row.names=NULL)
  list(summary=summary,splits=splits,values=data)
}
