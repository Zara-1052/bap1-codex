# 29_within_rna/position_weights.R
# Every gene contributes a pair of measured locations. Distinguish the
# choice of the two locations from retention for an RNA comparison.
source("29_coding/gene_influence.R")
rna_labels <- c("sense","opposite","no_clip_or_insertion","overlap")
pair_files <- c(k36="within_orientation_initial_pairs.tsv.gz",me1="me1_within_initial_weights.tsv.gz")

# The 36 H3K36me2 assignments use one male and one female pair in
# each role. H3K27me1 alternates the selecting half and its complement.
# Reparse the numerical columns at the same TSV handoff as the study.
nominated_pairs <- function(d,driver,folder="29_coding/tables") {
  table <- as.data.table(tsv_decimal(file.path(folder,pair_files[[driver]])))
  if (driver=="k36") {
    x <- table[match=="sequence" & area=="internal"]
    stopifnot(uniqueN(x$split)==36L,all(x$driver=="k36"),all(x$mode=="map30"))
  } else {
    x <- table[mode=="map30" & area=="internal" & match=="position"]
    x[,split:=nomination]
    stopifnot(setequal(x$split,names(halves)))
  }
  x[,h:=base::match(high,d$block)]
  x[,l:=base::match(low,d$block)]
  stopifnot(!anyNA(x$h),!anyNA(x$l),all(x$h!=x$l),!anyDuplicated(x,by=c("split","id")))
  for (i in list(x$h,x$l)) stopifnot(identical(x$id,d$id[i]),all(d$internal[i] & d$expressed[i]))
  if (driver=="me1") for (part in names(halves)) {
    response <- d[[paste0("me1_effect_",part)]]
    check <- d[[paste0("me1_effect_",opposite[part])]]
    x[split==part,selected_gap:=response[h]-response[l]]
    x[split==part,held_gap:=check[h]-check[l]]
  }
  stopifnot(all(x$selected_gap>0),all(is.finite(x$held_gap)))
  x
}

# Exclude the whole pair if either position is too short or disallowed.
# Restore total weight one *within each assignment*, then give every
# assignment the same weight. A region can be high in one and low in
# another. Each gene must carry the same pooled mass on both sides.
supported_positions <- function(d,blocks,pairs,minimum,allowed=rep(TRUE,nrow(d)),
                                total_weight=sum) {
  valid <- blocks$intron_bp>=minimum & allowed
  retain <- valid[pairs$h] & valid[pairs$l]
  split_ids <- sort(unique(pairs$split))
  arms <- matrix(0,nrow(d),2L,dimnames=list(NULL,c("high","low")))
  retained <- vapply(split_ids,function(label)sum(pairs$weight[retain & pairs$split==label]),0)
  if (min(retained)<=.20) return(list(failure=data.table(minimum=min(retained),
                                       reason="less than 20 percent original mass")))
  info <- list()
  for (label in split_ids) {
    x <- pairs[retain & split==label]
    stopifnot(!anyDuplicated(x$id))
    total <- total_weight(x$weight)
    w <- x$weight/total
    h <- x$h
    l <- x$l
    arms[h,1L] <- arms[h,1L]+w/length(split_ids)
    arms[l,2L] <- arms[l,2L]+w/length(split_ids)
    info[[length(info)+1L]] <- data.table(split=as.character(label),n=length(w),
       effective=1/sum(w^2),retained=total,assigned=sum(w*x$selected_gap),
       held=sum(w*x$held_gap),signed_midpoint=sum(w*(d$midpoint[h]-d$midpoint[l])),
       signed_intron_length=sum(w*(blocks$intron_bp[h]-blocks$intron_bp[l])))
  }
  stopifnot(max(abs(colSums(arms)-1))<1e-9,!any(arms[!valid,,drop=FALSE]>0),
            max(abs(rowsum(arms[,1L]-arms[,2L],d$id)))<1e-12)
  list(w=arms,support=rbindlist(info),retained=retain)
}
compact_weights <- function(d,w) {
  active <- rowSums(w)>0
  cbind(d[active,.(id,block,chrom)],as.data.table(w[active,,drop=FALSE]))
}
position_balance <- function(d,w) {
  variables <- c("GC","CG","hidden","midpoint","bp")
  x <- crossprod(w,as.matrix(d[,..variables]))
  data.table(variable=variables,high=x[1L,],low=x[2L,])
}

# Reload the compact table on the original 25 kb grid. Block labels
# are zero-based with gaps. They cannot be used directly as R indices.
restore_positions <- function(d,weights) {
  index <- match(weights$block,d$block)
  stopifnot(!anyNA(index),!anyDuplicated(index),identical(d$id[index],weights$id))
  w <- matrix(0,nrow(d),2L,dimnames=list(NULL,c("high","low")))
  w[index,] <- as.matrix(weights[,.(high,low)])
  stopifnot(max(abs(colSums(w)-1))<1e-9)
  w
}
