# 59_masking/mask_inputs.R
# Between experiments, retain the original locus class, zero-based
# row ID and summit coordinate. A peak in two experiments is two rows.
source("46_ring_dna/summit_dna.R")
source("46_ring_dna/pool_effects.R")
mask_root <- "59_masking"
mask_tables <- file.path(mask_root,"tables")
visibility_sets <- c("all","unmasked","flanks75","masked")
masked_loci <- function() readRDS(file.path(mask_tables,"locus_mask.rds"))
mask_sites <- function(chr) readRDS(file.path(mask_root,"visibility",paste0(chr,".rds")))
masked_regions <- function(chr) readRDS(file.path(mask_root,"grids",paste0(chr,".rds")))
mask_summits <- function(assay) {
  sites <- readRDS(file.path("40_spatial/panels",paste0(assay,"_metadata.rds")))
  data.frame(sites[c("chrom","center","row","selected","direction","n_core","n_flank")],
             source=assay,i=seq_len(nrow(sites))-1L)
}
# One row per retained summit. A genomic window has 2h+1 bases,
# with the summit itself the middle base of the interval.
window_visibility <- function(mask,centers,pos) {
  radii <- c(75L,200L,500L,2000L,5000L)
  start <- outer(centers,radii,"-")
  end <- outer(centers,radii,"+")+1L
  stopifnot(min(start)>0L,max(end)<mask$length,min(pos)>75L,max(pos)<mask$length-76L)
  # Count all requested intervals against the same prefix sums.
  # The wide CpG window includes both the C and G and 75 flanking
  # bases on each side, hence 152 positions, ending at p+77 exclusive.
  sums <- visibility_counts(mask,c(start,pos-75L),c(end,pos+77L))
  covered <- matrix(sums[seq_along(start)],nrow=length(centers),
                    dimnames=list(NULL,paste0("bases",radii)))
  wide <- tail(sums,length(pos))==152L
  visible <- visible_dyads(mask,pos)
  stopifnot(!any(wide & !visible),all(apply(covered,2,max)<=2L*radii+1L))
  list(windows=data.frame(summit_unmasked=as.integer(visible_base(mask,centers)),covered),
       dyads=data.frame(pos,all=TRUE,unmasked=visible,flanks75=wide,masked=!visible))
}
