# 78_cortical_tet/section_78e_region_means.R
# Are group-wide cortical Tet1 changes similar to the Bap1 changes at the same CpGs?
# Unit: a sample's mean percentage over unique array probes in a region class.
# Inputs: 78b shared probes, 71c regions and 72d gene sets.
# Outputs: 78_cortical_tet/{documented,historical}/{cortex_groups,group_methods}.tsv.gz,
# region_masks.rds and group_support.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/section_78e_region_means.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/comparing_assays.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
genes <- gene_panel()
sets <- selected_genes()$primary
elements <- pc_elements()
panels <- element_groups(elements)
selected <- c("atac_loss","atac_gain","gc_late","gc_early","frank_late","frank_early",
              "pc_late","pc_both","pc_early")
minimum <- 30L
versions <- c("documented","historical")

# 1. Use one copy of each target within a class. A probe overlapping
# both a core and a flank counts in the core only. The all-sites
# panel includes probes outside genes. The panel called all follows
# the eligible protein-coding gene definition in 72d.
region_masks <- function(probes) {
  included <- list(all_sites=rep(TRUE,nrow(probes)))
  for (name in names(sets)) {
    ids <- which(sets[[name]])
    if (length(ids)) included[[name]] <- probe_overlap(probes,genes[ids, ])
  }
  for (name in selected) {
    anchors <- elements[panels[[name]], ]
    around <- function(left,right) data.frame(chrom=anchors$chrom,
               start=anchors$center+left,end=anchors$center+right)
    center <- probe_overlap(probes,around(-200L,201L))
    flanks <- probe_overlap(probes,rbind(around(-2000L,-500L),around(501L,2001L)))
    included[[paste0(name,"_core")]] <- center
    included[[paste0(name,"_flank")]] <- flanks & !center
  }
  included
}

# 2. In one group follow both cortical assays and the four lab
# groups before taking mutant minus control. Keep individual sample
# values for the t intervals. Every array contributes in this analysis.
for (version in versions) {
  directory <- array_path(version)
  probes <- array_probes(version)
  signals <- assay_percentages(probes)
  use <- region_masks(probes)
  sizes <- data.frame(group=names(use),n=vapply(use,sum,0.0),row.names=NULL) %>%
          mutate(reported=n>=minimum)
  print(sizes)
  print(head(probes[use$long_both,c("Probe_ID","chrom","start","WT1_BS","WT1_bACE","lib8_h")]))
  normal <- sample_averages(signals$WT_h,use$long_both)
  mutant <- sample_averages(signals$Hxd_h,use$long_both)
  print(data.frame(WT=normal,HxD=mutant))
  print(assay_interval(mutant,normal,"Welch"))
  write_precise(sizes,file.path(directory,"group_support.tsv"))
  saveRDS(use,file.path(directory,"region_masks.rds"))

  # 3. The sample is the unit for the interval. The 16 lab pools
  # are distinct from the eight cortical mice per genotype. Keep
  # the four P12 pools per group and adjust for sex in the full set.
  estimates <- list()
  for (name in sizes$group[sizes$reported]) {
    average <- lapply(signals,sample_averages,indices=use[[name]])
    results <- estimate_assays(average,full_p12=TRUE)
    estimates[[name]] <- data.frame(group=name,n=sum(use[[name]]),results)
  }
  effects <- bind_rows(estimates)
  print(filter(effects,group %in% c("all_sites","all","long_both"),mark=="h") %>%
            select(group,n,assay,ctrl,mut,effect,lo,hi,method))
  write_precise(select(effects,group,n,assay,mark,n_mut,n_ctrl,method,se,df),
                file.path(directory,"group_methods.tsv.gz"))
  write_precise(select(effects,-method,-se,-df,-n_mut,-n_ctrl),
                file.path(directory,"cortex_groups.tsv.gz"))
  cat(nrow(effects),"regional contrasts in",directory,"\n")
}
