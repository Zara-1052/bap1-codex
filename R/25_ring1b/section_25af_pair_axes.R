# 25_ring1b/section_25af_pair_axes.R
# Do the August mutants resemble the response in the April pair?
# Unit    One RING1B peak across all eight libraries or a subset of peaks.
# Inputs  25ae control strata and counts, 25w2 library totals and 46a summit annotations.
# Outputs 25_ring1b/tables/support/ response profiles, projections and disjoint-pair correlations.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25af_pair_axes.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/peak_responses.R")
root <- "25_ring1b/tables"
out <- file.path(root,"support")
peaks <- readRDS(file.path(out,"peak_effects.rds"))
depth <- fread(file.path(root,"fragment_depth.tsv"))
anchors <- as.data.table(readRDS("46_ring_dna/tables/anchors.rds"))
ids <- depth$ID
observed <- as.matrix(peaks[,..ids])
signal <- log_cpm(observed,setNames(depth$Reads,ids))
ub <- ub_at_ring(peaks$source_row,anchors)
print(table(ub,peaks$call))

# 25af.1  Look at a single August library relative to its peers ----
# Each library is compared with the mean log CPM of all six in the
# August batch, including itself. A positive correlation means that
# its deviations share the held-out April mutant-minus-control pattern.
bin <- peaks$conc_decile
other <- peaks$call=="other"
axis4 <- remove_shift(signal[,"mut4"]-signal[,"ctrl4"],bin,other)
mean6 <- rowMeans(signal[,first_six])
deviation <- remove_shift(signal[,"mut1"]-mean6,bin,other)
print(data.table(peak=peaks$key[1:4],deviation=deviation[1:4],axis4=axis4[1:4]))
cat("mut1 against p4",cor(deviation,axis4),"\n")

# 25af.2  Refit the medians after excluding chr8 and other contigs ----
# Preserve the original control deciles in both analyses. Compare
# against the third pair only for libraries outside that pairing.
# The minimum-count test requires 20 fragments in all six samples.
subsets <- list(all=rep(TRUE,nrow(peaks)),auto_no_chr8=peaks$Peak_Chr %in% paste0("chr",setdiff(1:19,8L)))
pair_names <- c(paste0("p",1:3," labelled (mut",1:3,"-ctrl",1:3,")"),
                "null ctrl (ctrl2-ctrl1)","null ctrl (ctrl3-ctrl1)","null ctrl (ctrl3-ctrl2)",
                "null mut (mut2-mut1)","mut3-mut1 (deleted minus undeleted)",
                "mut3-mut2 (deleted minus undeleted)","mut1-ctrl2 (cross)","mut2-ctrl1 (cross)")
profiles <- projections <- pair_cor <- effects <- list()
for (group in names(subsets)) {
  use <- subsets[[group]]
  change <- pair_changes(signal[use,],bin[use],other[use])
  adequate <- rowSums(observed[use,first_six]<20L)==0L
  residual <- vapply(first_six,function(id)
    remove_shift(signal[use,id]-mean6[use],bin[use],other[use]),numeric(sum(use)))
  projections[[group]] <- rbindlist(lapply(first_six,function(id) {
    d <- residual[,id]
    data.table(library=id,corr_with_p4_axis=cor(d,change[,"p4"]),
      corr_with_p4_axis_min20=cor(d[adequate],change[adequate,"p4"]),
      corr_with_p3_axis=if (endsWith(id,"3")) NA_real_ else cor(d,change[,"p3"]),n_min20=sum(adequate))
  }))
  comparisons <- change[,c(1:3,5:11,13)]
  noncalled <- other[use]
  pair_cor[[group]] <- data.table(contrast=pair_names,corr_with_p4=as.numeric(cor(comparisons,change[,"p4"])),
      corr_with_p4_nondiff_peaks=as.numeric(cor(comparisons[noncalled,],change[noncalled,"p4"])))

  # 25af.3  Ask whether independent H2AK119ub gains pick the same response ----
  # The RING1B summit is the index here. Exclude summits outside the
  # 46a panel from this mean. A set without a significant RING1B
  # change is a second comparison within each H2AK119ub direction.
  comparisons <- change[,1:8]
  grid <- CJ(contrast=colnames(comparisons),ub_summit=c("gain","loss","other"),
             ring_subset=c("all_peaks","ring_noncalled"),sorted=FALSE)
  effects[[group]] <- grid[,{
    keep <- ub[use]==ub_summit & (ring_subset=="all_peaks" | noncalled)
    list(n=sum(keep),mean_centered_lfc=mean(comparisons[keep,contrast]))
  },by=.(contrast,ub_summit,ring_subset)]
  profiles[[group]] <- list(peak=peaks$key[use],ub=ub[use],stratum=bin[use],adequate=adequate,
                            deviation=residual,change=change)
  print(projections[[group]])
  print(effects[[group]][ub_summit=="gain" & ring_subset=="all_peaks"])
}
saveRDS(profiles,file.path(out,"axis_profiles.rds"))
write_precise(rbindlist(projections,idcol="panel"),file.path(out,"projections.tsv"))
write_precise(rbindlist(pair_cor,idcol="panel"),file.path(out,"pair_tests.tsv"))
write_precise(rbindlist(effects,idcol="panel"),file.path(out,"ub_effects.tsv"))
cat("Saved projections and their component profiles in",out,"\n")
