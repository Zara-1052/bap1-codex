# 29_takei/probe_coverage.R
# Which exact 1 kb measurements fall in regions probed by Takei?
source("29_sides/flank_panels.R")
source("27_esc/window_features.R")
takei_root <- "29_takei/tables"
transfer <- file.path(takei_root,"transfer")

# Use assay-specific orders for H3K27me3 and all six H3K36me2 pairs.
# Every laboratory panel is controls followed by mutants.
takei_tracks <- function() {
  marks <- list(P12=c("ub","ac","me3"),adult=c("ub","ac","me3","k36me2","k36me3","ring","atac","z"))
  panels <- list()
  for (age in names(marks)) for (antibody in marks[[age]]) {
    labels <- switch(antibody,k36me2=k36_ids,me3=age_tracks(age),lab_columns(age,antibody))
    n <- length(labels)%/%2L
    stopifnot(n>=3L,length(labels)==2L*n,all(grepl("_ctrl_",head(labels,n))),
              all(grepl("_mut_",tail(labels,n))))
    name <- if (age=="P12") paste0("early_",antibody) else antibody
    panels[[name]] <- labels
  }
  panels
}

# Start from individual targeted probes. Expand each nominal 25 kb
# interval into its 25 nonoverlapping tiles. The R row numbers are
# one-based. Tile positions and chromosomal starts are zero-based.
target_tiles <- function(bins,probes) {
  parent <- match(probes$bin_id,bins$bin_id)
  stopifnot(!anyNA(parent),all(probes$start%%25000==0L))
  first <- as.integer(probes$start%/%1000)
  tiles <- rep(first,each=25L)+rep(0:24,length(first))
  index <- rep(parent,each=25L)
  stopifnot(!anyDuplicated(tiles),all(tabulate(index,nrow(bins))==bins$n_loci*25L),
            all(tiles%/%200L==bins$start[index]%/%200000L))
  data.table(tile=tiles,bin=index,locus=rep(probes$locus,each=25L))
}

# Recompute full-reference GC and CpG counts at every retained position.
# CpG is assigned by its C, even when G is outside the current tile.
tile_composition <- function(chr,x,fasta,mask_dir) {
  seq <- Rsamtools::scanFa(fasta,param=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,bp[[chr]])))[[1L]]
  stopifnot(length(seq)==bp[[chr]],all(x$end-x$start==1000L))
  bases <- Biostrings::DNAStringSet(IRanges::Views(seq,start=x$start+1L,end=x$end))
  extended <- Biostrings::DNAStringSet(IRanges::Views(seq,start=x$start+1L,end=pmin(x$end+1L,length(seq))))
  gc <- as.integer(Biostrings::letterFrequency(bases,"GC"))
  cg <- Biostrings::vcountPattern("CG",extended,fixed=TRUE)
  if (any(cg!=x$nref)) {
    print(head(cbind(x,cg)[cg!=nref]))
    stop("CpG total differs from 03b")
  }
  mask <- readRDS(file.path(mask_dir,paste0(chr,".rds")))
  data.table(gc_bp=gc,cg=as.integer(cg),mask_bp=hidden_bases(mask,x$start,x$end))
}

# Compute equal-tile means by adding the original measurements in
# probe order. A region with no usable tile keeps explicit NA values.
probe_means <- function(values,bin,n) {
  total <- rowsum(values,bin,reorder=FALSE)
  measured <- matrix(NA_real_,length(n),ncol(values),dimnames=list(NULL,colnames(values)))
  rows <- as.integer(rownames(total))
  measured[rows,] <- total/n[rows]
  measured
}
