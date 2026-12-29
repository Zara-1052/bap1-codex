# 29_marker/whole_density.R
# Return densities per million eligible fragments per kb, in the exact
# order of the reported RefSeq regions. Each assay keeps its own scale.
source("29_marker/marker_rates.R")
source("29_coding/library_contrasts.R")

# Count before division, then rank the genotype mean density within
# that assay. Distinct assays can have different panel sizes.
whole_densities <- function(d,tag,coding="29_coding/tables") {
  folder <- if (tag=="ub") file.path(coding,"extension") else coding
  prefix <- file.path(folder,paste0("coding_",tag,"_"))
  meta <- fread(paste0(prefix,"libraries.tsv"))
  counts <- fread(paste0(prefix,"counts.tsv.gz"))[scope=="ref_raw"]
  counts <- counts[mode %in% c("map30","unique")]
  stopifnot(!anyDuplicated(meta$key),!anyDuplicated(counts,by=c("mode","id")))
  measured <- list()
  for (method in c("map30","unique")) {
    x <- counts[mode==method]
    stopifnot(nrow(x)==nrow(d))
    x <- x[match(d$id,id)]
    stopifnot(identical(x$id,d$id),identical(x$bp,d$gene_bp))
    observed <- as.matrix(x[,meta$key,with=FALSE])
    scaled <- sweep(observed*1e6,2L,meta[[method]],"/")
    density <- scaled*(1000/d$gene_bp)
    stopifnot(all(is.finite(density)),min(density)>=0)
    rownames(density) <- d$id
    measured[[method]] <- density
  }
  list(meta=meta,model=assay_model(meta),rates=measured)
}

# Use sequential double-precision addition over the small sample panel
# before resolving ties. A rank of 1 has percentile 50/n.
library_means <- function(x) {
  value <- x[,1L]
  if (ncol(x)>1L) for (j in 2:ncol(x)) value <- value+x[,j]
  value/ncol(x)
}
summarize_density <- function(d,profiles) {
  records <- list()
  for (tag in names(profiles)) {
    sample <- profiles[[tag]]$meta
    for (method in c("map30","unique")) for (gt in c("ctrl","mut")) {
      x <- profiles[[tag]]$rates[[method]][,sample$condition==gt,drop=FALSE]
      stopifnot(identical(rownames(x),d$id))
      density <- library_means(x)
      percentile <- 100*(rank(density,ties.method="average")-.5)/nrow(d)
      records[[length(records)+1L]] <- data.table(id=d$id,assay=tag,mode=method,group=gt,
          mean_density=density,percentile=percentile,zero_libraries=rowSums(x==0))
    }
  }
  rbindlist(records)
}

# Use MAPQ30 for the cross-assay rank events. Endpoint-collapsed
# measurements remain available separately for library contrasts.
add_density <- function(d,density,together=FALSE) {
  y <- copy(d)
  for (tag in unique(density$assay)) for (gt in c("ctrl","mut")) {
    z <- density[mode=="map30" & assay==tag & group==gt]
    stopifnot(identical(z$id,d$id))
    base <- paste(tag,gt,sep="_")
    y[,(paste0(base,"_density")):=z$mean_density]
    y[,(paste0(base,"_rank")):=z$percentile]
    y[,(paste0(base,"_undetected")):=z$mean_density==0]
    y[,(paste0(base,"_below25")):=z$percentile<25]
    y[,(paste0(base,"_above75")):=z$percentile>=75]
  }
  if (together) for (gt in c("ctrl","mut")) for (event in c("below25","above75","undetected")) {
    markers <- paste(c("adult","ac","ub"),gt,event,sep="_")
    joint <- rowSums(y[,markers,with=FALSE])==3L
    y[,(paste("three",gt,event,sep="_")):=joint]
  }
  y
}

# Compute one contrast within every sample, then ask if that
# contrast changes in mutants. Each chromosome sample repeats this
# calculation with the same model coefficients.
library_results <- function(chosen,profile,draws,method,scale,pseudo=.025) {
  signal <- profile$rates[[method]][chosen$index,,drop=FALSE]
  meta <- profile$meta
  stopifnot(identical(rownames(signal),chosen$x$id),identical(colnames(signal),meta$key))
  h <- chosen$w[,1L]
  l <- chosen$w[,2L]
  contrast <- population_contrast(signal,h,l,chosen$x$chrom,draws,scale,pseudo)
  v <- contrast$value
  draws_by_sample <- contrast$boot
  first <- as.numeric(crossprod(h,signal))
  other <- as.numeric(crossprod(l,signal))
  samples <- meta[,.(key,age,condition,sex,collection,rep)]
  samples[,first_level:=first]
  samples[,other_level:=other]
  samples[,contrast:=v]
  change <- assay_estimate(v,draws_by_sample,profile$model)
  interaction <- change[,.(comparison="mutant_minus_control",estimate,low,high,
                           chr_low,chr_high,weighted_first=NA_real_,weighted_other=NA_real_)]
  within <- rbindlist(lapply(c("ctrl","mut"),function(gt) {
    use <- meta$condition==gt
    value <- mean(v[use])
    half <- qt(.975,sum(use)-1L)*sd(v[use])/sqrt(sum(use))
    bounds <- probability_limits(rowMeans(draws_by_sample[,use,drop=FALSE]))
    data.table(comparison=gt,estimate=value,low=value-half,high=value+half,
        chr_low=bounds[1L],chr_high=bounds[2L],weighted_first=mean(first[use]),weighted_other=mean(other[use]))
  }))
  list(effects=rbind(interaction,within),libraries=samples)
}
abundance_contrasts <- function(d,profiles,weights,support,draws) {
  effects <- libraries <- list()
  for (i in seq_len(nrow(support))) {
    info <- support[i,..whole_keys]
    chosen <- comparison_rows(d,weights,info)
    for (tag in names(profiles)) for (method in c("map30","unique")) for (stat in c("ratio","meanlog")) {
      stamp <- cbind(info,mark=tag,mode=method,scale=stat)
      result <- library_results(chosen,profiles[[tag]],draws,method,stat)
      libraries[[length(libraries)+1L]] <- cbind(stamp,result$libraries)
      effects[[length(effects)+1L]] <- cbind(stamp,result$effects)
    }
  }
  list(effects=rbindlist(effects),libraries=rbindlist(libraries))
}
