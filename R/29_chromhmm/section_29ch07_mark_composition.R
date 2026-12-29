# 29_chromhmm/section_29ch07_mark_composition.R
# Which active and Polycomb marks occupy each state?
# Unit    one 200 bp bin and one complete peak on autosomes or X
# Inputs  29ch01 states, 29ch05 original calls and 29ch06 paired exclusions
# Outputs shared-bin counts and enrichment, peak assignments, distinct genomic bins
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch07_mark_composition.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("29_chromhmm/covered_bins.R")
dest <- file.path(out,"peaks")
rows <- fread(file.path(dest,"source_rows.tsv.gz"))[included==TRUE]
diffbind <- fread(file.path(dest,"diffbind.tsv.gz"))
pairs <- fread(file.path(dest,"paired_sets.tsv"))
selection <- fread(file.path(dest,"selection.tsv.gz"))
segments <- fread(file.path(out,"state_segments.tsv.gz"))[main==TRUE]
sizes <- fread(file.path(out,"chromosomes.tsv"))
coords <- c("chrom","start","end","source_row")

# 29ch07.1  Distinguish state coverage from peak membership ----
# Each state occupies a disjoint set of positions. A single peak
# can cross a boundary and touch more than one state. Count genomic
# bins once per set even when two peaks overlap each other.
labels <- unique(segments$state)
states <- split(segments,by="state",keep.by=FALSE)
state_bins <- lapply(states[labels],function(x) covered_bins(bin_bounds(x,sizes)))
comparisons <- combn(labels,2L,simplify=FALSE)
shared <- rbindlist(lapply(comparisons,function(names) {
  data.table(a=names[1],b=names[2],shared_bins=length(intersect(state_bins[[names[1]]],state_bins[[names[2]]])))
}))
print(shared)
stopifnot(all(shared$shared_bins==0L))
saveRDS(state_bins,file.path(out,"state_bins.rds"))
write_precise(shared,file.path(out,"state_pairwise_overlap.tsv"))

# 29ch07.2  How much of state 3 has control H3K4me3? ----
# Fractions from covered bins ask a different question from the
# fraction of peaks touching the state. The enrichment denominator
# uses the same 200 bp rule across autosomes and X.
k4 <- rows[peakset=="Bap1ad_ctrl_H3K4me3"]
bivalent <- state_bins[["S3_bivalent"]]
covered <- covered_bins(bin_bounds(k4,sizes))
joint <- intersect(covered,bivalent)
on_state <- length(joint)/length(bivalent)
whole_genome <- length(covered)/sum(sizes$bins)
cat("State 3 coverage",on_state,"genome",whole_genome,"enrichment",on_state/whole_genome,"\n")
worked <- cbind(k4,bin_bounds(k4,sizes))
worked[,shared_with_state3:=hit_count(worked,bivalent)]
print(head(worked[shared_with_state3>0]))
write_precise(worked,file.path(dest,"example_k4.tsv.gz"))

# 29ch07.3  Resolve the comparison panels by their original peak keys ----
# The full DiffBind table contributes three threshold classes and the
# complete set of tests. The age, strain and genotype panels use the
# exact non-overlap choices saved in section 06.
sets <- split(rows[,c("peakset",coords),with=FALSE],by="peakset",keep.by=FALSE)
for (name in unique(diffbind$peakset)) {
  all <- diffbind[peakset==name]
  for (category in c("up","down","below_cutoff"))
    sets[[paste(name,category,sep="_")]] <- all[class==category,..coords]
  sets[[paste0(name,"_all")]] <- all[,..coords]
}
for (i in seq_len(nrow(pairs))) {
  label <- pairs$selection[i]
  ids <- selection[selection==label & exclusive==TRUE,source_row]
  input <- sets[[pairs$query[i]]]
  chosen <- input[match(ids,source_row)]
  stopifnot(!anyNA(chosen$source_row),!anyDuplicated(chosen$source_row))
  sets[[label]] <- chosen
}
print(length(sets))
saveRDS(sets,file.path(dest,"coordinate_sets.rds"))

# 29ch07.4  Preserve the assignments behind every reported fraction ----
# Each per-peak table joins by source_row to the corresponding
# coordinate set. The stored sorted vector gives all occupied bins.
effects <- assignments <- filled <- list()
for (label in names(sets)) {
  x <- sets[[label]]
  result <- overlap_summary(x,state_bins,sizes)
  effects[[label]] <- result$summary
  assignments[[label]] <- cbind(x[,.(source_row)],result$hits)
  filled[[label]] <- result$marked
}
measured <- rbindlist(effects,idcol="peakset")
strain <- pairs[basis=="WT versus control",selection]
overlap <- measured[!peakset %in% strain]
origin <- measured[peakset %in% strain]
print(overlap[peakset %in% c("Bap1ad_ctrl_H3K4me3","Bap1ad_ctrl_H3K27me3",
      "WT_lateonly_H3K4me1","WT_earlyonly_H3K4me1"),.(peakset,state,peaks_hit,n_peaks,p_state,fold)])
print(origin[grepl("H3K27ac",peakset),.(peakset,state,fold,frac_peaks_hit)])
write_precise(overlap,file.path(dest,"state_mark_overlap.tsv"))
write_precise(origin,file.path(dest,"source_wt_vs_bap1ctrl.tsv"))
saveRDS(assignments,file.path(dest,"state_hits.rds"))
saveRDS(filled,file.path(dest,"occupied_bins.rds"))
cat("Saved every peak assignment and covered bin in",dest,"\n")
