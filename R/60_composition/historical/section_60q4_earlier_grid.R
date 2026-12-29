# 60_composition/historical/section_60q4_earlier_grid.R
# Historical code only. Could the earlier grid support the later DNA release?
# Unit    One common CpG in one pool, then a target panel or a 2.5 kb tile
# Inputs  01b–c sites and integer counts, 60f–h pool data and weights, 60q tiles
# Outputs 60_composition/historical/{absent_pools,earlier_targets,earlier_tiles}.tsv
# From research/R in mariner_env run   Rscript 60_composition/historical/section_60q4_earlier_grid.R

suppressPackageStartupMessages(library(Matrix))
source("60_composition/panel_scores.R")
out <- "60_composition/historical"
tables <- "60_composition/tables"
grid <- read.delim(file.path(tables,"atlas_grid.tsv"))
pools <- read.delim(file.path(tables,"lab_samples.tsv"))
support <- readRDS(file.path(tables,"late_export_available.rds"))
old_weights <- readRDS(file.path(tables,"weights_sum.rds"))
tiles <- readRDS(file.path(tables,"marker_tiles.rds"))
revised <- readRDS(file.path(tables,"tile_chemistry.rds"))$mod
targets <- read.delim(file.path(tables,"lab_targets_mod.tsv"))
stopifnot(identical(pools$label,pool_labels),identical(colnames(old_weights),targets$panel))

# 60q4.1  Apply the earlier fraction to the later release
# The first recorded analysis used summed percentages. The early code
# also contained an integer option. No log records that option running
# before the denominator check was revised. Keep the pools separate
# here to see what that earlier check would have encountered.
earlier <- matrix(NA_real_,length(support),8L,dimnames=list(NULL,pool_labels))
affected <- list()
for (i in seq_len(nrow(grid))) {
  chr <- grid$chrom[i]
  sites <- read_sites(chr)
  counts <- read_counts("adult",chr)
  slots <- grid$first[i]:grid$last[i]
  measured <- counts[sites$common,,]
  stopifnot(identical(dimnames(counts)[[2]],pools$sample_id),
            length(slots)==nrow(measured),all(measured>=0))
  modified <- measured[,,"num_modC"]
  depth <- modified+measured[,,"num_C"]
  percent <- float32(100*modified/depth)
  earlier[slots,] <- percent
  absent <- rowSums(depth==0)>0L
  stopifnot(identical(as.logical(absent),!support[slots]))
  if (any(absent)) {
    pos <- sites$pos[sites$common]
    affected[[chr]] <- do.call(rbind,lapply(1:8,function(p) {
      data.frame(chrom=chr,start=pos[absent],slot=slots[absent],
                 pool=pools$label[p],sample_id=pools$sample_id[p],
                 modified=modified[absent,p],depth=depth[absent,p],
                 earlier_pp=percent[absent,p],missing=depth[absent,p]==0L)
    }))
  }
}
examples <- do.call(rbind,affected)
print(subset(examples,slot==min(slot)))
readr::write_tsv(examples,file.path(out,"absent_pools.tsv"),num_threads=1)
valid <- is.finite(earlier)
passes <- all(valid) && min(earlier)==0 && max(earlier)<=100.101
cat("Full finite grid check",passes,"with",sum(!valid),"missing measurements on",
    sum(!support),"dyads. A failure stops the earlier code before it can save a matrix.\n")

# 60q4.2  Which targets would lose their pool-level estimates?
# Diagnose the downstream operations even if the preceding test fails.
# Applying the original sparse weights propagates a missing observation
# only to panels with positive mass at that dyad. The analysis in 60g
# removes those dyads in all pools before normalizing each locus.
levels <- as.matrix(Matrix::crossprod(old_weights,earlier))
contributions <- Matrix::crossprod(old_weights,1*(!valid))
stopifnot(all(is.na(levels)==(contributions>0)))
comparison <- do.call(rbind,lapply(1:8,function(p) {
  data.frame(panel=targets$panel,pool=pool_labels[p],earlier_pp=levels[,p],
             missing_weight=as.numeric(contributions[,p]),revised_pp=targets[[pool_labels[p]]])
}))
print(subset(comparison,missing_weight>0))
readr::write_tsv(comparison,file.path(out,"earlier_targets.tsv"),num_threads=1)
cat(sum(rowSums(!is.finite(levels))>0),"of",nrow(levels),"target contrasts would be undefined.\n")

# 60q4.3  Why does one missing value matter far beyond a single tile?
# The earlier tile mean subtracts cumulative sums at two endpoints
# on a genome-wide vector. Every endpoint beyond a gap remains missing.
# In 60q the cumulative sum skips missing values and a separate test
# excludes only tiles that overlap an actual gap in any pool.
np <- reticulate::import("numpy",convert=FALSE)
rows <- list()
after <- tiles$first+tiles$n
for (p in 1:8) {
  running <- c(0,array_from_file(np$cumsum(earlier[,p])))
  average <- (running[after+1L]-running[tiles$first+1L])/tiles$n
  gap <- match(FALSE,valid[,p])
  failure <- !is.finite(average)
  stopifnot(all(failure==(!is.na(gap) & after>=gap)))
  retained <- is.finite(revised[,p])
  both <- retained & !failure
  rows[[p]] <- data.frame(pool=pool_labels[p],first_missing_slot=gap,
    tiles=nrow(tiles),earlier_missing=sum(failure),revised_missing=sum(!retained),
    rescued=sum(retained & failure),excluded_with_other_pools=sum(!retained & !failure),
    joint_measured=sum(both),max_joint_abs_pp=max(abs(average[both]-revised[both,p])))
}
comparison_tiles <- do.call(rbind,rows)
print(comparison_tiles)
readr::write_tsv(comparison_tiles,file.path(out,"earlier_tiles.tsv"),num_threads=1)
cat("Saved the earlier grid diagnosis to",out,"\n")
