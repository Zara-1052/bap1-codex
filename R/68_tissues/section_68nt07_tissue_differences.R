# 68_tissues/section_68nt07_tissue_differences.R
# Do the two assays disagree most where their tissues have different trajectories?
# Unit: a signed H slope or assay contrast, by position comparison and tissue label.
# Inputs: 68nt06 products and support at each tissue definition.
# Outputs: tables/cortex.tsv.gz, cortex_support.tsv, cortex_contrasts.tsv and paired_slopes.rds.
# Working directory: research/R
# Rscript 68_tissues/section_68nt07_tissue_differences.R

suppressPackageStartupMessages(library(dplyr))
source("68_tissues/cortical_estimates.R")
models <- readRDS(file.path(tissue_tables,"cortex_moments.rds"))
index <- models$index
measurements <- comparisons <- saved <- list()
data.table::setDTthreads(1L)
support <- index %>% group_by(version,kind,group,split) %>%
  summarise(across(c(eligible_tiles,selected_tiles,tiles,dyads),sum),.groups="drop")
write_precise(support,file.path(tissue_tables,"cortex_support.tsv"))

# 1. Calculate all screens independently. Where a chromosome has no
# observations it contributes zero to pooled sums. The per-chromosome
# support retains the distinction from a measured slope of zero.
for (version in c("neuron","all_ACE")) for (kind in c("dyad","strand")) {
  i <- which(index$version==version & index$kind==kind)
  by_group <- split(i,index$group[i])
  estimates <- list()
  for (group in names(by_group)) {
    rows <- by_group[[group]]
    sets <- split(rows,index$split[rows])
    stopifnot(identical(names(sets),age_screens) || identical(names(sets),"00"))
    values <- lapply(sets,omitted_tissues,index=index,products=models$products,kind=kind)
    estimates[[group]] <- values
    measurements[[length(measurements)+1L]] <- tissue_report(values,version,kind,group)
  }

  # 2. Compare loss with stability under each label. Now ask whether
  # the *same observed assay* responds differently to changing the
  # selection from cerebellar to cortical loss.
  contrasts <- list()
  for (prefix in c("Li","Cb","Li_split")) {
    loss <- estimates[[paste0(prefix,"_loss")]]
    if (is.null(loss)) next
    stable <- estimates[[paste0(prefix,"_stable")]]
    contrasts[[paste0(prefix,"_loss_minus_stable")]] <- tissue_gap(loss,stable)
  }
  contrasts$Li_loss_minus_Cb_loss <- tissue_gap(estimates$Li_loss,estimates$Cb_loss)
  contrasts$Li_loss_vs_stable_minus_Cb_loss_vs_stable <-
    tissue_gap(contrasts$Li_loss_minus_stable,contrasts$Cb_loss_minus_stable)
  for (label in names(contrasts)) {
    comparisons[[length(comparisons)+1L]] <- tissue_report(contrasts[[label]],version,kind,label)
  }
  saved[[paste(version,kind,sep="_")]] <- list(estimates=estimates,contrasts=contrasts)
}
report <- bind_rows(measurements)
contrasts <- bind_rows(comparisons)
print(report %>% filter(version=="neuron",estimate=="common_TM",measure %in% c("ACE_H","nanopore_H"),
                group %in% c("Li_loss","Li_loss_lt40","Li_loss_Cb_stable","Li_stable_Cb_loss")) %>%
   select(kind,group,measure,value,lo,hi))
print(contrasts %>% filter(version=="neuron",estimate=="common_TM",
       group=="Li_loss_vs_stable_minus_Cb_loss_vs_stable",measure=="ACE_minus_nanopore_H"))
write_precise(report,file.path(tissue_tables,"cortex.tsv.gz"))
write_precise(contrasts,file.path(tissue_tables,"cortex_contrasts.tsv"))
saveRDS(saved,file.path(tissue_tables,"paired_slopes.rds"))
cat("Saved",nrow(report),"tissue estimates and",nrow(contrasts),"contrasts in",tissue_tables,"\n")
