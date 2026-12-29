# 27_esc/esc_panels.R
# Reusable count matrices for the ESC transfer and its sensitivity
# analyses. Use the historical log2 primitive to preserve numerical ties
# among ratios of small integers. Selection, scaling and contrasts are in R.
source("shared/formats.R")
source("27_esc/window_features.R")
npy <- reticulate::import("numpy",convert=FALSE)
ratio_log2 <- function(x) {
  value <- as.numeric(reticulate::py_to_r(npy$log2(as.numeric(x))))
  if (!is.null(dim(x))) {
    dim(value) <- dim(x)
    dimnames(value) <- dimnames(x)
  }
  value
}

# For alternate endpoint or stratum subsets keep the calibration of
# the full library. Only the within-mouse distribution is reweighted.
spike_factors <- function(meta,mode="all") {
  p <- copy(meta)
  key <- c(all="autosomes",distinct="unique_endpoints",half_A="n_A",half_B="n_B")
  p[,depth:=get(key[[mode]])]
  p[,cpm_factor:=1e6/depth]
  p[,rx_factor:=1e6/fly_only/control_ratio*autosomes/depth]
  p[,dm_factor:=1e6/fly_only*autosomes/depth]
  stopifnot(all(is.finite(p$rx_factor)),all(p$depth>0L))
  p
}

# A panel keeps exactly the same windows and raw counts for each scale.
# The zero-based row label is assigned only after the mask exclusions.
esc_panel <- function(width=50L,mode="all",root="27_esc/tables",folder="full",phase="ev",
                      metadata=file.path(root,"calibration",paste0(phase,"_metadata.rds"))) {
  # The earlier 13-file plan changes which count columns are loaded,
  # while retaining the same per-library counts and genomic intervals.
  meta <- readRDS(metadata)
  meta <- spike_factors(meta,mode)
  grid <- readRDS(file.path(root,"regions/grid.rds"))
  windows <- readRDS(file.path(root,"regions",paste0(width,"kb.rds")))
  fine <- vapply(meta$gsm,function(gsm)
      readRDS(file.path(root,"counts",folder,paste0(gsm,".rds")))[,mode],integer(nrow(grid)))
  all <- coarse_signal(grid,fine,width)
  ok <- !windows$masked
  sites <- windows[ok]
  sites[,`:=`(row=.I-1L,gc_prop=gc/(width*1000),cg_log=log1p(cg))]
  counts <- all[ok,,drop=FALSE]
  stopifnot(nrow(sites)==nrow(counts),identical(colnames(counts),meta$gsm))
  storage.mode(counts) <- "double"
  log <- ratio_log2(sweep(counts+.5,2L,meta$cpm_factor,"*"))
  list(meta=meta,sites=sites,counts=counts,log=log,width=width,mode=mode,phase=phase,
       contrasts=fread(file.path(root,"sources/conway_pairs.tsv")))
}

# Order each mark by its within-condition replicate, never by GSM.
# Require matching indices before taking second minus first.
libraries_for <- function(panel,condition,assay) {
  rows <- which(panel$meta$cell==condition & panel$meta$mark==assay)
  rows[order(panel$meta$rep[rows])]
}
paired_rows <- function(panel,comparison,assay) {
  side <- panel$contrasts[contrast==comparison]
  stopifnot(nrow(side)==1L)
  a <- libraries_for(panel,side$first,assay)
  b <- libraries_for(panel,side$second,assay)
  if (!length(a) || !length(b)) return(NULL)
  if(!identical(panel$meta$rep[a],panel$meta$rep[b])) stop("Unpaired ",comparison," ",assay)
  data.table(first=a,second=b,rep=panel$meta$rep[a])
}
scaled_signal <- function(panel,columns,scale="raw",pseudo=0) {
  y <- panel$counts[,columns,drop=FALSE]+pseudo
  if (scale=="raw") return(y)
  factor <- panel$meta[[paste0(scale,"_factor")]][columns]
  if (any(!is.finite(factor) | factor<=0)) stop("Unsupported scale ",scale)
  sweep(y,2L,factor,"*")
}
esc_change <- function(panel,assay,comparison="EV",scale="cpm",pseudo=.5) {
  pair <- paired_rows(panel,comparison,assay)
  if (is.null(pair)) stop("No paired profiles for ",comparison," ",assay)
  a <- scaled_signal(panel,pair$first,scale,pseudo)
  b <- scaled_signal(panel,pair$second,scale,pseudo)
  stopifnot(all(a>0),all(b>0))
  ratio_log2(b/a)
}

# A chromosome omission tests the sensitivity to a genomic region.
# It does not provide independent biological replicates.
omission_bounds <- function(estimate,deleted) {
  n <- length(deleted)
  radius <- qt(.975,n-1L)*sqrt((n-1L)/n*sum((deleted-mean(deleted))^2))
  c(lower=estimate-radius,upper=estimate+radius)
}
