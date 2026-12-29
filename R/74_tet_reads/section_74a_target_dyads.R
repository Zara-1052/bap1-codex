# 74_tet_reads/section_74a_target_dyads.R
# Which genomic positions can test a raw TKO effect and its spatial specificity?
# Unit: a reference dyad in a union of mm10 intervals within one panel.
# Inputs: 71c and d positions, 72d trajectories, 73a windows and 73d–e gene sets.
# Outputs: 74_tet_reads/tables/windows.rds, dyad_support.tsv and dyads/chr*.rds
# Working directory: research/R
# Rscript 74_tet_reads/section_74a_target_dyads.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/common_positions.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
dir.create(direct_tables,showWarnings=FALSE,recursive=TRUE)
dir.create(file.path(direct_root,"dyads"),showWarnings=FALSE)
elements <- pc_elements()
genes <- gene_panel()
more <- c("pc_late_p7_0_distal","pc_early_distal","gc_late","gc_early","frank_early",
          "frank_late","frank_late_pc_early","frank_early_pc_late","gc_late_pc_early",
          "gc_early_pc_late","atac_loss","atac_gain")
target_genes <- c("Gpr63","Calb1","Grid2")
history <- c("active_both_convert","active_pc_clear","active_pc_h_low",
             "active_pc_h_high","active_ba_h_low","active_ba_h_high")

# 1. Extend the prefix panels before looking up any observed
# molecules. Use the first DNA fold for selection, the groups
# called test_1 in 72d. The named examples include whole gene bodies.
added <- anchor_windows(elements,element_groups(elements),more)
examples <- setNames(lapply(target_genes,function(name) genes$segment=="body" & genes$name %in% name),
                     target_genes)
individual <- body_windows(genes,examples)
print(individual)
trajectories <- body_windows(genes,selected_genes()$test_1,history)
print(count(trajectories,group))

# 2. The broad tails and matched pairs test a question suggested by
# the processed tracks. Use full coordinates after an exact gene-ID
# check. Do not intersect the new dyads with measured lab profiles.
cohorts <- list(tails=transfer_panel(),paired=transfer_pairs())
responses <- list()
for (name in names(cohorts)) {
  panel <- cohorts[[name]]
  loc <- genes[panel$id+1L, ]
  stopifnot(!anyDuplicated(panel$id),all(panel$chrom==loc$chrom),
            all(panel$start==loc$start),all(panel$end==loc$end),all(panel$name==loc$name))
  for (tail in c("strong_loss","weak_loss")) {
    responses[[paste(name,tail,sep="_")]] <- genes$id %in% panel$id[panel$tail==tail]
  }
}
tails <- body_windows(genes,responses)
regions <- bind_rows(prefix_windows(),added,individual,trajectories,tails)
print(count(tails,group))
saveRDS(regions,file.path(direct_tables,"windows.rds"))

# 3. Count each dyad once in a group, before checking a single
# library. A core and flank can share an anchor but cannot share a
# dyad. Inspect the assigned coordinates for one late-site example.
support <- list()
local_windows <- split(regions,regions$chrom)
for (chr in chromosomes) {
  pos <- pc_support(chr)$pos
  membership <- class_positions(pos,local_windows[[chr]])
  if (chr=="chr1") {
    core <- membership[["pc_late core"]]$index
    flank <- membership[["pc_late flank"]]$index
    stopifnot(!any(core %in% flank))
    print(head(data.frame(dyad=core,plus_C=pos[core],minus_G=pos[core]+1L)))
  }
  support[[chr]] <- bind_rows(lapply(membership,function(x)
          data.frame(chrom=chr,group=x$group,window=x$window,n=length(x$index),prior_core=x$removed)))
  saveRDS(membership,file.path(direct_root,"dyads",paste0(chr,".rds")))
  cat(chr,length(pos),"reference dyads in",length(membership),"sets\n")
}
sizes <- bind_rows(support)
print(filter(sizes,group=="pc_late") %>% group_by(window) %>% summarise(across(c(n,prior_core),sum)))
write_precise(sizes,file.path(direct_tables,"dyad_support.tsv"))
cat(n_distinct(sizes$group),"group definitions saved under",direct_root,"\n")
