# 29_coding/gene_influence.R
# Regroup within-gene block weights by stable ID and carry the
# measurement columns into gene-specific sums.
source("29_coding/block_tests.R")
source("29_coding/gene_regions.R")
orientation_weights <- function(stage=study_stage) {
  root <- if (stage=="initial") study_tables else file.path(study_tables,"extension")
  as.data.table(tsv_decimal(file.path(root,paste0("within_orientation_",stage,"_weights.tsv.gz"))))
}
# Map compact weights back to the complete coordinate grid. The
# primary rule is internal K36 selection, matching on sequence.
block_assignments <- function(d,source,rule="sequence",half="none",policy="map30",
                              region="internal",assay="k36") {
  selected <- source[mode==policy & area==region & driver==assay & match==rule & baseline==half]
  i <- match(selected$block,d$block)
  stopifnot(!anyNA(i),!anyDuplicated(i),identical(d$id[i],selected$id))
  w <- matrix(0,nrow(d),2L,dimnames=list(NULL,c("high","low")))
  w[i,] <- as.matrix(selected[,.(high,low)])
  stopifnot(max(abs(colSums(w)-1))<1e-8,min(w)>=0)
  w
}
# Returns gene keys and an aggregation function. For any matrix or
# array x with the block index first, sum_by(x) has the same trailing
# dimensions but one first-axis row per retained gene.
gene_terms <- function(d,w) {
  stopifnot(nrow(w)==nrow(d),ncol(w)==2L)
  take <- rowSums(w)>0
  genes <- unique(d[take,.(id,name,chrom,gene_bp,strand,in_701)])
  stopifnot(!anyDuplicated(genes$id),nrow(genes)>500L,setequal(genes$chrom,autos))
  index <- match(d$id,genes$id)
  use <- !is.na(index)
  stopifnot(sum(w[!use,,drop=FALSE])==0)
  sum_by <- function(x) {
    dimensions <- dim(x)
    if (is.null(dimensions)) dimensions <- length(x)
    stopifnot(dimensions[1L]==length(index))
    values <- matrix(as.numeric(x),nrow=length(index))
    summed <- rowsum(values[use,,drop=FALSE],index[use],reorder=TRUE)
    stopifnot(identical(as.integer(rownames(summed)),seq_len(nrow(genes))))
    if (length(dimensions)==1L) return(as.vector(summed))
    array(summed,c(nrow(genes),dimensions[-1L]))
  }
  mass <- sum_by(w)
  stopifnot(max(abs(mass[,1L]-mass[,2L]))<1e-12)
  genes[,mass:=mass[,1L]]
  genes[,n_high:=sum_by(w[,1L]>0)]
  genes[,n_low:=sum_by(w[,2L]>0)]
  stopifnot(min(genes$mass)>0,abs(sum(genes$mass)-1)<1e-8)
  list(genes=genes,sum_by=sum_by)
}
# Input signal is blocks by libraries. Output axes are gene, high or
# low side, and library. A gene can use different blocks across splits.
gene_arms <- function(signal,w,sum_by) {
  a <- sum_by(w[,1L]*signal)
  b <- sum_by(w[,2L]*signal)
  result <- array(0,c(nrow(a),2L,ncol(a)),dimnames=list(NULL,c("high","low"),colnames(signal)))
  result[,1L,] <- a
  result[,2L,] <- b
  result
}
# The continuous extension log(1+t)/t = 1 at zero avoids division
# by zero when the high and low library sums coincide.
gene_components <- function(arms) {
  a <- arms[,1L,]
  b <- arms[,2L,]
  upper <- colSums(a)
  lower <- colSums(b)
  stopifnot(all(upper>0),all(lower>0))
  relative <- (upper-lower)/lower
  slope <- ifelse(relative==0,1,log1p(relative)/relative)
  signed <- sweep(a-b,2L,slope/lower/log(2),"*")
  total <- log2(upper/lower)
  excluded <- log2(sweep(-a,2L,upper,"+")/sweep(-b,2L,lower,"+"))
  stopifnot(max(abs(colSums(signed)-total))<1e-10,all(is.finite(excluded)))
  list(signed=signed,deleted=excluded,total=total)
}

