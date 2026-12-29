# 54_tissue/context_transfer.R
# All indices inside R refer to one-based rows of this word table.
# The exported context_id is zero-based, as in the genotype and strand files.
source("54_tissue/tissue_dyads.R")
source("shared/precision.R")
control_words <- function(scores) {
  w <- scores$words
  rc <- scores$complement+1L
  stopifnot(all(w[rc]==chartr("ACGT","TGCA",stringi::stri_reverse(w))),all(substr(w,4,5)=="CG"))
  data.frame(id=seq_along(w),rc,word4=substr(w,3,6),word6=substr(w,2,7),word8=w,
     TM=scores$profiles["primary", ,"TM"],T2=scores$profiles["tet2", ,"TM"],
     strand=scores$profiles["forward", ,"TM"])
}

# A control missing from the plasmid has no estimated recovery.
# Do not impute it with the overall mean or with a shorter sequence.
control_recovery <- function(d,words,width,exclude,mask=FALSE) {
  use <- !d$genotype %in% exclude
  if (mask) use <- use & (d$dyad<216L | d$dyad>328L)
  key <- words[[paste0("word",width)]]
  counts <- rowsum(as.matrix(d[use,c("kept","opportunities")]),key[d$context[use]+1L])
  rate <- 100*counts[,"kept"]/counts[,"opportunities"]
  out <- unname(rate[match(key,rownames(counts))])
  stopifnot(identical(is.finite(out),is.finite(out[words$rc])))
  out
}

# Orient reciprocal 8-mers together. In the stricter comparison the
# six inner bases determine orientation, and symmetric inner words
# cannot orient a strand. Levels always keep their sign.
canonical_pair <- function(word,ids,n,response,rates,strand,inner=FALSE) {
  inv <- word$rc[ids]
  a <- word$word6[ids]
  b <- word$word6[inv]
  valid <- is.finite(rates[ids])
  if (inner && strand) valid <- valid & a!=b
  flip <- if (inner) a>b | (a==b & ids>inv) else ids>inv
  keep <- which(valid)
  canonical <- ifelse(flip[keep],inv[keep],ids[keep])
  sign <- ifelse(flip[keep] & strand,-1,1)
  total <- rowsum(cbind(weight=n[keep],response=n[keep]*response[keep]*sign),canonical)
  i <- as.integer(rownames(total))
  j <- word$rc[i]
  spike <- if (strand) rates[i]-rates[j] else (rates[i]+rates[j])/2
  data.frame(id=i,six=word$word6[i],eight=word$word8[i],weight=total[,1],spike,
             genome=total[,2]/total[,1],row.names=NULL)
}

# Compare weighted means of contexts. For the partial association,
# remove the same predictors from plasmid and genomic values first.
weighted_slope <- function(x,y,w,adjustment=NULL) {
  z <- cbind(x,y)
  stopifnot(all(is.finite(z)),min(w)>0)
  if (!is.null(adjustment)) z <- lm.wfit(adjustment,z,w)$residuals
  m <- crossprod(z,z*w)
  c(r=m[1,2]/sqrt(m[1,1]*m[2,2]),b=m[1,2]/m[1,1])
}
predict_context <- function(word,ids,n,response,rates,strand=FALSE) {
  d <- canonical_pair(word,ids,n,response,rates,strand)
  i <- d$id
  if (strand) {
    # An inversion changes the sign of both axes. Use no intercept.
    f <- word$strand[i]
    r <- word$strand[word$rc[i]]
    base <- NULL
    adjust <- cbind(f-r,f^2-r^2)
  } else {
    t <- word$TM[i]
    t2 <- word$T2[i]
    base <- matrix(1,nrow(d),1L)
    adjust <- cbind(1,t,t^2,t2,t2^2)
  }
  raw <- weighted_slope(d$spike,d$genome,d$weight,base)
  partial <- weighted_slope(d$spike,d$genome,d$weight,adjust)
  data.frame(n_all=sum(n),n=sum(d$weight),canon8=nrow(d),r=raw[1],b=raw[2],
             partial_r=partial[1],partial_b=partial[2],row.names=NULL)
}

# Use the earlier table's ten-digit publication boundary explicitly.
# Full-precision source tables remain in 54c and 54o.
as_published <- function(x) {
  ok <- is.finite(x)
  x[ok] <- as.numeric(sprintf("%.10g",x[ok]))
  x
}
review_grid <- function(printed=TRUE) {
  d <- data.table::fread("54_tissue/tables/gu_genomic_contexts.tsv.gz",data.table=FALSE,nThread=1L)
  samples <- c(whole_ids,gu_samples)
  if (printed) d[samples] <- lapply(d[samples],as_published)
  d
}
review_mouse <- function(printed=TRUE) {
  x <- data.table::fread("54_tissue/review/mouse.tsv.gz",data.table=FALSE,nThread=1L)
  if (printed) x[c("plus","minus")] <- lapply(x[c("plus","minus")],as_published)
  aggregate(cbind(n,plus,minus)~run+context_id,x,sum)
}
sorted_controls <- function(tag,word) {
  path <- if (tag=="heldout") "54_tissue/review/heldout.tsv.gz" else
    file.path("54_tissue/tables",paste0("gu_positive_",tag,".tsv.gz"))
  x <- data.table::fread(path,data.table=FALSE,nThread=1L)
  x <- x[x$material=="neurons", ]
  i <- x$context+1L
  stopifnot(length(unique(x$run))==8L,max(abs(x$TM-word$strand[i]))<1e-8,
         all(x$dyad_context==pmin(i,word$rc[i])-1L))
  x
}
