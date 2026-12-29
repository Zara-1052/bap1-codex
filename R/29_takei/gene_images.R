# 29_takei/gene_images.R
# Map regional intensities to gene membership without counting a
# repeated image region as an independent replicate.
source("29_takei/image_regions.R")
source("29_polycomb/chromosome_draws.R")
gene_channels <- c(primary_channels,secondary_channels,"RNAPIISer2-P","RYBP","mH2A1")

# Standardize each cell type and channel separately across all
# autosomal regions. These genes need only imaging and coverage, so
# requiring complete laboratory measurements would change the cohort.
gene_profiles <- function(mode,ids) {
  x <- readRDS(file.path(takei_root,paste0(mode,".rds")))
  signals <- list()
  for (cell in ensembles) {
    y <- x[cell_type==cell & autosome==TRUE]
    z <- y[match(ids,bin_id)]
    stopifnot(identical(z$bin_id,ids))
    for (field in gene_channels) signals[[paste(cell,field,sep="_")]] <- spatial_z(z[[field]])
    signals[[paste0(cell,"_pol_vs_speckle")]] <-
         signals[[paste0(cell,"_RNAPIISer5-P")]]-signals[[paste0(cell,"_SF3A66")]]
  }
  for (field in c(primary_channels,"pol_vs_speckle")) {
    high <- signals[[paste0("Granule_",field)]]
    other <- signals[paste(ensembles[-1L],field,sep="_")]
    signals[[paste0("specific_",field)]] <- high-Reduce("+",other)/length(other)
    for (cell in c("Purkinje","Bergmann"))
      signals[[paste0(cell,"_minus_GC_",field)]] <- signals[[paste(cell,field,sep="_")]]-high
  }
  do.call(cbind,signals)
}

# The body matrix uses observed bp weights. Site and TSS comparisons
# use exactly one spatial measurement when their 25 kb probe exists.
gene_mapping <- function(coverage,location) {
  g <- coverage$genes
  if (location %in% c("body","body_complete"))
    return(list(keep=if (location=="body") g$valid else g$fraction==1,w=coverage$body))
  index <- g[[paste0(location,"_bin")]]
  keep <- g$panel_K36 & index>=0L
  matrix <- Matrix::sparseMatrix(i=which(keep),j=index[keep]+1L,x=1,
            dims=dim(coverage$body),dimnames=dimnames(coverage$body))
  list(keep=keep,w=matrix)
}

# Normalize each arm among measured genes. Back-project its weights
# onto image regions to check how much mass the two groups share.
compare_genes <- function(g,mapping,signal,images,assignment) {
  i <- match(assignment$gid,g$gid)
  stopifnot(!anyNA(i))
  use <- mapping$keep[i]
  selected <- i[use]
  high <- assignment$upper[use]
  low <- assignment$lower[use]
  support <- data.table(n_assigned=length(i),eligible=sum(use),upper_n=sum(high>0),
             lower_n=sum(low>0),upper_weight=sum(high),lower_weight=sum(low))
  stopifnot(min(sum(high),sum(low))>0)
  high <- high/sum(high)
  low <- low/sum(low)
  regional <- as.matrix(Matrix::crossprod(mapping$w[selected,,drop=FALSE],cbind(high,low)))
  stopifnot(max(abs(colSums(regional)-1))<1e-10)
  support[,ess_upper:=1/sum(high^2)]
  support[,ess_lower:=1/sum(low^2)]
  support[,effective_bins_upper:=1/sum(regional[,1L]^2)]
  support[,effective_bins_lower:=1/sum(regional[,2L]^2)]
  support[,common_bin_mass:=sum(pmin(regional[,1L],regional[,2L]))]

  # A chromosome sample missing all mass on either side contributes
  # no interval observation. At least 95% of draws must remain.
  y <- signal[selected,,drop=FALSE]
  x <- crossprod(cbind(high,low),y)
  stopifnot(max(abs(x-crossprod(regional,images)))<1e-10)
  chrom <- g$chrom[selected]
  draw <- chromosome_draws(chrom)
  totals <- chromosome_totals(cbind(high,low),chrom,draw)
  valid <- totals[,1L]>0 & totals[,2L]>0
  stopifnot(mean(valid)>=.95)
  a <- chromosome_totals(y*high,chrom,draw)[valid,,drop=FALSE]/totals[valid,1L]
  b <- chromosome_totals(y*low,chrom,draw)[valid,,drop=FALSE]/totals[valid,2L]
  intervals <- apply(a-b,2L,quantile,c(.025,.975),type=7,names=FALSE)
  estimated <- data.table(marker=colnames(y),high=x[1L,],low=x[2L,],effect=x[1L,]-x[2L,],
       chr_low=intervals[1L,],chr_high=intervals[2L,],nchrom=uniqueN(chrom),n_draw=sum(valid))
  by_gene <- data.table(gid=g$gid[selected],first=high,second=low)
  nonzero <- rowSums(regional)>0
  by_region <- data.table(bin_id=colnames(mapping$w)[nonzero],first=regional[nonzero,1L],
                          second=regional[nonzero,2L])
  list(estimate=estimated,support=support,weights=by_gene,regions=by_region)
}
