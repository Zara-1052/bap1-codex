# 73_prefix_comparisons/section_73a_read_assignment.R
# Which raw calls come from the same class of regulatory or coding regions?
# Unit: one Q20 cytosine event in a 7-million-read R1 prefix.
# Inputs: 69i event streams, 71c anchors, 72d gene panels.
# Outputs: 73_prefix_comparisons/tables/windows.rds, assignment.tsv,
# and one *_members.rds with event row indices for each assay.
# Working directory: research/R
# Rscript 73_prefix_comparisons/section_73a_read_assignment.R

suppressPackageStartupMessages(library(dplyr))
source("73_prefix_comparisons/read_windows.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
dir.create(prefix_tables,recursive=TRUE,showWarnings=FALSE)
elements <- pc_elements()
genes <- gene_panel()
anchors <- c("gc_late_pc_late","gc_late_pc_neither","frank_late_pc_late","atac_loss_pc_late",
           "pc_late","pc_both","pc_early","pc_late_distal","pc_late_isolated",
           "pc_late_p7_0","pc_late_p7_2","pc_both_p7_2_distal")
gene_sets <- c("long","long_both","shorter_both","long_gc","long_neither","DMV",
               "Hox","pc_expressed","Brd","Etv")

# 1. The profile analysis needed a matched measurement in both
# windows. Here use all anchors in a class. Gene sets still depend
# on joint coverage and on the RNA and length rules in 72d.
near_peak <- anchor_windows(elements,element_groups(elements),anchors)
in_gene <- body_windows(genes,selected_genes()$primary,gene_sets)
windows <- bind_rows(near_peak,in_gene)
stopifnot(all(windows$end>windows$start),all(windows$chrom %in% chromosomes))
print(count(windows,group,window))
saveRDS(windows,file.path(prefix_tables,"windows.rds"))

# 2. A raw event can belong to two biological groups, even when
# the windows coincide exactly. Keep the event once within a group.
# Trace the first TKO OxBS call in a late Purkinje center on chr1.
first <- prefix_index("tkOx",windows)
key <- "chr1 pc_late core"
ids <- first$events[[key]]
events <- prefix_data("tkOx")
example <- events[ids[1],c("chr","pos","strand","y","first","read","offset","strict")]
print(example)
print(filter(near_peak,chrom=="chr1",group=="pc_late",start<=example$pos,end>example$pos))
saveRDS(first,file.path(prefix_tables,"tkOx_members.rds"))

# 3. Preserve the empty chromosome and window combinations. Later
# resampling gives these chromosomes zero events, never a zero rate.
summaries <- list(tkOx=first$lookup)
for (assay in prefix_labels[-1]) {
  index <- prefix_index(assay,windows)
  summaries[[assay]] <- index$lookup
  saveRDS(index,file.path(prefix_tables,paste0(assay,"_members.rds")))
}
assignments <- bind_rows(summaries)
print(assignments %>% filter(group=="pc_late") %>% group_by(assay,window) %>%
              summarise(across(c(n,repeated,prior_core),sum),.groups="drop"))
write_precise(assignments,file.path(prefix_tables,"assignment.tsv"))
cat(sum(assignments$n),"assignments saved in",prefix_tables,"\n")
