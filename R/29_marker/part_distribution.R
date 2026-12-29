# 29_marker/part_distribution.R
# Compare the density distribution between eligible and omitted
# regions. Each interval has one vote after averaging libraries.
source("29_marker/whole_density.R")
source("29_marker/part_density.R")
source("27_esc/window_features.R")
responses <- c("gain","loss","other")

# Count newly hidden bases within each disjoint segment, then divide
# within a parent and part. A zero-width part has no visibility measure.
visibility_by_part <- function(d,pieces,hidden_dir) {
  pieces <- copy(pieces)
  for (chr in unique(pieces$chrom)) {
    mask <- readRDS(file.path(hidden_dir,paste0(chr,".rds")))
    pieces[chrom==chr,invisible_bp:=hidden_bases(mask,start,end)]
  }
  stopifnot(!anyNA(pieces$invisible_bp))
  totals <- dcast(pieces,id~area,value.var="invisible_bp",fun.aggregate=sum,fill=0)
  totals <- totals[match(d$id,id)]
  stopifnot(identical(totals$id,d$id),
            max(abs(rowSums(totals[,-1L])-d$gene_bp*d$hidden))<1e-6)
  result <- d[,.(id,chrom,M25_gene,class,gene_bp,eligible,both_unique,hidden)]
  for (area in c("promoter","terminal","interior")) {
    width <- d[[paste0(area,"_bp")]]
    n_hidden <- totals[[area]]
    stopifnot(all(n_hidden<=width))
    result[,(paste0(area,"_bp")):=width]
    fraction <- ifelse(width>0,n_hidden/width,NA_real_)
    result[,(paste0(area,"_hidden")):=fraction]
  }
  reconstructed <- with(result,rowSums(cbind(promoter_hidden*promoter_bp,terminal_hidden*terminal_bp,
                                    interior_hidden*interior_bp),na.rm=TRUE))
  stopifnot(max(abs(reconstructed-d$gene_bp*d$hidden))<1e-6)
  result
}

# The omitted group's contribution is its fraction of the sum of
# region-level densities. It is not a fraction of reads or genome size.
omitted_contribution <- function(d,tag,gt,y,percentile) {
  rbindlist(lapply(responses,function(label) {
    members <- d$class==label
    kept <- members & d$eligible
    missing <- members & !d$eligible
    full <- mean(y[members])
    inside <- mean(y[kept])
    outside <- mean(y[missing])
    fraction <- sum(kept)/sum(members)
    stopifnot(abs(full-fraction*inside-(1-fraction)*outside)<1e-10)
    data.table(mark=tag,gt=gt,tail=label,n=sum(members),eligible=sum(kept),full=full,
       restricted=inside,omitted=outside,fraction_omitted=(1-fraction)*outside/full,
       rank_all=mean(percentile[members]),rank_eligible=mean(percentile[kept]),
       rank_omitted=mean(percentile[missing]))
  }))
}
position_sets <- function(d) {
  list(all=rep(TRUE,nrow(d)),missing=!d$eligible,eligible=d$eligible,
    less_hidden=d$eligible & d$interior_hidden<=.5 & d$promoter_hidden<=.5,
    coding=d$eligible & d$both_unique)
}
density_distribution <- function(d,y,area) {
  stopifnot(all(is.finite(y)),min(y)>=0)
  p <- quantile(y,c(.1,.25,.5,.75,.9,.95,.99),type=7,names=FALSE)
  top <- max(1L,ceiling(length(y)*.05))
  hidden <- if (area=="whole") d$hidden else d[[paste0(area,"_hidden")]]
  size <- if (area=="whole") d$gene_bp else d[[paste0(area,"_bp")]]
  data.table(n=length(y),zero=sum(y==0),mean=mean(y),p10=p[1L],p25=p[2L],median=p[3L],
    p75=p[4L],p90=p[5L],p95=p[6L],p99=p[7L],largest=max(y),n_top=top,
    fraction_top=sum(tail(sort(y),top))/sum(y),mean_log=mean(log2(.025+y)),
    mean_hidden=mean(hidden),median_bp=median(size))
}

# For each draw recompute the unweighted mean using the resampled
# number of regions. The pooled cap and original class labels stay fixed.
density_ratio <- function(y,high,chrom,draws) {
  average <- function(flag) {
    totals <- chromosome_totals(y*flag,chrom,draws)
    size <- chromosome_totals(as.numeric(flag),chrom,draws)
    stopifnot(all(size>0),all(totals>0))
    totals/size
  }
  first <- mean(y[high])
  other <- mean(y[!high])
  bounds <- probability_limits(log2(average(high)/average(!high)))
  data.table(first=first,other=other,ratio=log2(first/other),lo=bounds[1L],hi=bounds[2L])
}

# Estimate within one population and position. Both response tails
# contribute to the pooled cap even in a single-tail comparison.
distribution_tests <- function(d,y,use,area,draws) {
  cutoff <- as.numeric(quantile(y[use],.95,type=7))
  stopifnot(cutoff>0)
  levels <- lapply(responses,function(label) {
    keep <- use & d$class==label
    cbind(tail=label,density_distribution(d[keep],y[keep],area))
  })
  contrasts <- list()
  for (label in c("gain","loss")) {
    rows <- use & d$class %in% c(label,"other")
    high <- d$class[rows]==label
    values <- y[rows]
    variants <- list(density=values,capped=pmin(values,cutoff))
    for (method in names(variants)) {
      estimate <- density_ratio(variants[[method]],high,d$chrom[rows],draws)
      contrasts[[length(contrasts)+1L]] <- cbind(tail=label,n_first=sum(high),
        n_other=sum(!high),method=method,cap95=cutoff,estimate)
    }
  }
  list(levels=rbindlist(levels),contrasts=rbindlist(contrasts))
}
