# 29_sides/section_29s11_window_transcripts.R
# Does adult nuclear RNA distinguish the summits with higher versus lower H3K36me2 responses?
# Unit    one 4,001 bp local interval in the 5,037-site panel, measured in 14 RNA libraries
# Inputs  29w01 window counts and library depths, 29h01–02 summit weights, 29s01 flank roster
# Outputs 29_sides/tables/ window_rna_between effects and measurements, plus paired_flank_rna.rds
# From research/R in mariner_env run
# Rscript 29_sides/section_29s11_window_transcripts.R

library(data.table)
setDTthreads(1L)
source("29_sides/rna_effects.R")
out <- side_root
folder <- "29_polycomb/tables/window_rna"
counts <- fread(file.path(folder,"window_rna_counts.tsv.gz"))
meta <- as.data.table(tsv_decimal(file.path(folder,"window_rna_metadata.tsv")))
centers <- timing_cohort()
sites <- side_key()

# 29s11.1  Apply the effective RNA library depths from the 25 kb analysis ----
# Check the exact genotype, age and sex order before using paired
# contrasts. Counts are fragments assigned to these windows, with a
# denominator from genome-wide measurement rather than this panel.
meta <- meta[match(rna_names,sample)]
stopifnot(identical(meta$sample,rna_names),all(meta$stage=="adult"),
  identical(meta$age_days[1:7],meta$age_days[8:14]),identical(meta$sex[1:7],meta$sex[8:14]))
scale <- 1e6/meta$effective
print(meta[,.(sample,sex,age_days,effective)])
window_cpm <- function(y,d) {
  stopifnot(!anyDuplicated(y$landmark),setequal(y$landmark,d$landmark))
  i <- match(d$landmark,y$landmark)
  stopifnot(all(d$chrom==y$chrom[i]),all(y$start[i]<y$end[i]))
  z <- sweep(as.matrix(y[i,..rna_names]),2L,scale,"*")
  rownames(z) <- d$landmark
  z
}
local <- counts[region=="local"]
stopifnot(identical(local$landmark,centers$landmark),all(local$start==centers$center-2000L),
          all(local$end==centers$center+2001L))
v <- window_cpm(local,centers)
flanks <- list()
for (band in bands) for (label in directions) {
  x <- counts[region==band & side==label]
  offset <- tile_offsets(band,label)
  tile <- sites$center[match(x$landmark,sites$landmark)]%/%1000L
  stopifnot(all(x$start==(tile+offset[1L])*1000L),all(x$end==(tile+offset[2L])*1000L))
  flanks[[band]][[label]] <- window_cpm(x,sites)
}
saveRDS(list(centers=v,flanks=flanks),file.path(out,"paired_flank_rna.rds"))
print(v[1:3,c(1L,8L)])

# 29s11.2  Use alternate summary scales and a held set of RNA pairs ----
# Rank each RNA library over the full 5,037 before restricting to
# weighted locations. Equal counts receive their average rank.
ranked <- apply(v,2L,rank,ties.method="average")/nrow(v)
comparisons <- timing_weights(centers)
results <- list()
for (panel in comparisons) {
  use <- rowSums(panel$weights)>0
  w <- panel$weights[use,]
  boot <- resample_sides(centers$chrom[use])
  for (measure in c("ratio","meanlog","pseudocount1","rank")) {
    y <- if (measure=="rank") ranked else v
    scale <- switch(measure,rank="difference",pseudocount1="meanlog",measure)
    pc <- if (measure=="pseudocount1") 1 else .25
    values <- between_contrast(y[use,],w,boot,scale,pc)
    key <- data.table(population=panel$population,rule=panel$rule,measure=measure,
       n=sum(use),positive_each=sum(rowSums(v[use,]>0)==ncol(v)))
    results[[length(results)+1L]] <- rna_table(key,values)
  }
}
effects <- rbindlist(lapply(results,"[[","effects"))
samples <- rbindlist(lapply(results,"[[","samples"))
print(effects[population=="primary" & rule=="base",
     .(measure,libraries,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"window_rna_between.tsv"))
write_precise(samples,file.path(out,"window_rna_between_libraries.tsv.gz"))
cat("Saved",nrow(effects),"regional RNA estimates in",out,"\n")
