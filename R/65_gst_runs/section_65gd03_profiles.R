# 65_gst_runs/section_65gd03_profiles.R
# Does switching to the full peak list change the gene profiles or the set of measured genes?
# Unit    Each of the 23,150 original H2AK119ub gene symbols, before imposing any GST gate.
# Inputs  65gd02 peak summaries, 65p01 paired DNA intervals, 66t1 H2AK119ub,
#         66t3 DNA and histone annotations.
# Outputs 65_gst_runs/tables/gene_releases/{profiles.tsv,master.rds,profile_changes.tsv,
#         february_differences.tsv,display_membership.tsv.gz}.
# From research/R run
# Rscript 65_gst_runs/section_65gd03_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/gene_releases.R")
assignments <- release_table("assignments.rds")
dna <- read_panel_file("cg_coordination_unique_symbols.tsv.gz")
ub <- read_gst("gene_ub.tsv.gz",file.path(assay_tables,"legacy86"))
marks <- read_gst("marks.tsv.gz",file.path(assay_tables,"legacy86"))
profile_marks <- c("gb_log2fc","k119ub_fold","mc_diff","hmc_diff","k27ac_fold","k27me3_fold")
definitions <- c("GST_nearest_direction","GST_any_direction")
example <- "Patj"

# 1. The H2AK119ub table defines which rows exist in a profile.
# The test indicators remain separate. A missing assignment cannot
# become a below-threshold test through a left join.
ub <- ub %>% mutate(gene=symbol,.before=1) %>%
    rename(K119ub_gene_chr=chr,K119ub_gene_start=start,K119ub_gene_end=end)
histone <- marks %>% select(gene,chromatin_state,k27ac_fold,k27ac_fdr,k27me3_fold,
                             k27me3_fdr,k119ub_fold,k119ub_fdr)
join_measurements <- function(gst) {
  full <- ub %>%
    left_join(gst,by="gene",relationship="one-to-one") %>%
    left_join(dna,by="gene",relationship="one-to-one") %>%
    left_join(histone,by="gene",relationship="one-to-one") %>%
    mutate(GST_tested=!is.na(mecp2_nearest_fdr),CG_tested=!is.na(mc_q) & !is.na(hmc_q),
       GST_nearest_direction=coalesce(GST_nearest_direction,"no_assigned_peak"),
       GST_any_direction=coalesce(GST_any_direction,"no_assigned_peak"))
  stopifnot(identical(full$gene,ub$gene),!anyDuplicated(full$gene))
  full
}
feb <- join_measurements(assignments$H1)
print(feb %>% filter(gene==example) %>%
      select(gene,source_row,GST_nearest_direction,GST_any_direction,gb_log2fc,mc_diff,hmc_diff))
print(with(feb,table(CG_tested,GST_tested)))

# 2. The quantitative BigWig profile requires measurable control and
# mutant signal. Other marks use all finite measurements in that group.
# Fractions are retained for DNA and log2 changes for chromatin.
profile <- function(frame,label,definition,mark) {
  status <- frame[[definition]]
  x <- frame[[mark]]
  if (mark=="gb_log2fc") x[frame$gb_signal_class!="quantifiable"] <- NA_real_
  bind_rows(lapply(sort(unique(status)),function(group) {
    selection <- status==group
    y <- x[selection & is.finite(x)]
    data.frame(label,definition,GST_group=group,mark,n_all=sum(selection),n_measured=length(y),
         mean=if (length(y)) mean(y) else NA_real_,median=median(y),
         n_positive=sum(y>0),n_negative=sum(y<0))
  }))
}
print(profile(feb,"H1","GST_nearest_direction","gb_log2fc"))

# 3. H4 changes only the joint gene list in 65gd04. Its descriptive
# profiles still use every section 59 gene.
master <- lapply(assignments,join_measurements)
profiles <- membership <- list()
for (id in names(master)) {
  d <- master[[id]]
  membership[[id]] <- d %>% select(gene,GST_tested,CG_tested,source_row,all_of(definitions))
  for (definition in definitions) for (mark in profile_marks) {
    profiles[[paste(id,definition,mark)]] <- profile(d,id,definition,mark)
  }
}
result <- bind_rows(profiles)
direction <- filter(result,mark=="gb_log2fc",definition=="GST_nearest_direction")
print(direction)
write_precise(result,file.path(releases_dir,"profiles.tsv"))
write_precise(bind_rows(membership,.id="label"),file.path(releases_dir,"display_membership.tsv.gz"))
saveRDS(master,file.path(releases_dir,"master.rds"))

# 4. Annotation labels can change while the nearest gain count stays
# the same. Inspect differences on matching February gene names.
f <- master$H1
r <- master$H3
different <- function(x,y) is.na(x)!=is.na(y) | (!is.na(x) & !is.na(y) & x!=y)
differences <- data.frame(gene=f$gene,source=f$source_row,reannotated=r$source_row,
   nearest_changed=different(f$source_row,r$source_row),
   number_changed=different(f$mecp2_n_peaks,r$mecp2_n_peaks),
   nearest_label=f$GST_nearest_direction!=r$GST_nearest_direction,
   any_label=f$GST_any_direction!=r$GST_any_direction)
print(colSums(differences[4:7]))
write_precise(subset(differences,nearest_changed | number_changed | nearest_label | any_label),
                file.path(releases_dir,"february_differences.tsv"))
changes <- direction %>% group_by(GST_group) %>%
   mutate(mean_change=mean-mean[label=="H1"],measured_change=n_measured-n_measured[label=="H1"]) %>%
   ungroup()
write_precise(changes,file.path(releases_dir,"profile_changes.tsv"))
cat("Saved",nrow(result),"profiles and six full gene tables in",releases_dir,"\n")
