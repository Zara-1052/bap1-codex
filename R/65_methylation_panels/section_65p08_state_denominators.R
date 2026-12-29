# 65_methylation_panels/section_65p08_state_denominators.R
# How common is a gain or loss among all tested gene bodies and actual promoters?
# Unit    One minimum-q gene, unique 1 kb promoter or unique 400 bp TSS region.
# Inputs  65p04 dual-coordinate assignments, DMR calls and q values.
# Outputs 65_methylation_panels/tables/ section10.tsv, states_all.tsv,
#         states_bed.tsv, reclassified.tsv, cpg_quintiles.tsv and cpg_groups.rds.
# From research/R run   Rscript 65_methylation_panels/section_65p08_state_denominators.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/state_tables.R")
source("65_methylation_panels/autosome_resampling.R")
calls <- read_panel_file("dmr_states.rds")
genes <- calls$gene_mc
promoters <- state_population(calls,"prom","mc")
focus <- c("Active_Promoter","Repressed_Promoter","Unmarked")

# 1. Begin with the laboratory display. The denominator here is the
# number of significant gene-body calls in each state, before asking
# what fraction of all tested gene bodies had a significant call.
selected <- genes %>% filter(significant) %>%
  mutate(direction=if_else(mod_difference>0,"Hypermethylated","Hypomethylated"),
         change=100*mod_difference)
lab <- selected %>% group_by(chromatin_state,direction) %>%
  summarise(count=n(),mean_mc_change=mean(change),median_mc_change=median(change),.groups="drop") %>%
  tidyr::pivot_wider(names_from=direction,values_from=c(count,mean_mc_change,median_mc_change))
print(lab,width=Inf)
write_precise(lab,file.path(panel_dir,"section10.tsv"))

# 2. Use every assayed unit as the denominator, including units with
# a small or undetected change. At promoters the unit changes too.
print(state_statistics(genes,"gene","mc")[1:2,])
print(state_statistics(promoters,"prom","mc")[1:2,])
all_tables <- function(bed) {
  bind_rows(lapply(names(units),function(unit) {
    bind_rows(lapply(marks,function(mark) {
      d <- state_population(calls,unit,mark,bed)
      state_statistics(d,unit,mark)
    }))
  }))
}
all_tested <- all_tables(FALSE)
restored <- all_tables(TRUE)
changed <- bind_rows(calls,.id="region") %>% filter(chromatin_state!=state_bed)
print(changed)
write_precise(all_tested,file.path(panel_dir,"states_all.tsv"))
write_precise(restored,file.path(panel_dir,"states_bed.tsv"))
write_precise(changed,file.path(panel_dir,"reclassified.tsv"))

# 3. The number of tested CpGs influences the power to call a change.
# Set breakpoints among all tested gene bodies, then describe three
# states within each group. Ties equal to a boundary stay together.
quintile <- quantile_group(genes$num_contexts,5L)
genes$cpg_quintile <- paste0("Q",quintile$id)
by_size <- genes %>% filter(chromatin_state %in% focus) %>%
  group_by(cpg_quintile,chromatin_state) %>%
  summarise(cpg_range=paste(min(num_contexts),max(num_contexts),sep="-"),n=n(),
     pct_sig_up=100*mean(significant & mod_difference>0),
     pct_sig_down=100*mean(significant & mod_difference<0),
     mean_diff_pp=100*mean(mod_difference),pct_positive=100*mean(mod_difference>0),
     median_ctrl_mC_pct=100*median(mean_mod_group1),.groups="drop")
print(quintile$boundary)
print(by_size,width=Inf)
write_precise(by_size,file.path(panel_dir,"cpg_quintiles.tsv"))
saveRDS(quintile,file.path(panel_dir,"cpg_groups.rds"))
cat("Saved the seven-state summaries and CpG groups in",panel_dir,"\n")
