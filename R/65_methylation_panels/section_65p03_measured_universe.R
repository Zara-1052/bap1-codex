# 65_methylation_panels/section_65p03_measured_universe.R
# Are GST gains more frequent among genes with coordinated DNA changes?
# Unit    One K119ub gene symbol, counted once in an eligible comparison.
# Inputs  65p01–02, 66t1 and 66t3 gene measurements, 70h GO mappings.
# Outputs 65_methylation_panels/tables/ corrected tables for laboratory
#         sections 59, 60 and 74 plus the nearest-versus-any comparison.
# From research/R run   Rscript 65_methylation_panels/section_65p03_measured_universe.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
legacy <- file.path(assay_tables,"legacy86")
ub <- read.delim(file.path(legacy,"gene_ub.tsv.gz"))
histone <- as.data.frame(readRDS(file.path(legacy,"gene_marks.rds"))$genes)
dna <- read_panel_file("cg_coordination_unique_symbols.tsv.gz")
gst <- read_panel_file("mecp2_gene_level_all_assigned.tsv.gz")
neuronal <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)
example_gene <- "Plcb1"

# 1. Start with the K119ub gene universe. These coordinates differ
# from the genic DMR and the nearest GST peak. Neither the DNA call nor
# assignment of a peak is required for a gene to appear in this table.
ub <- ub %>% rename(K119ub_gene_chr=chr,K119ub_gene_start=start,K119ub_gene_end=end) %>%
  mutate(gene=symbol,.before=1)
histone <- histone %>% select(gene,chromatin_state,k27ac_fold,k27ac_fdr,k27me3_fold,
                              k27me3_fdr,k119ub_fold,k119ub_fdr)
missing_gst <- anti_join(ub,gst,by="gene")
missing_dna <- anti_join(ub,dna,by="gene")
outside_ub <- anti_join(gst,ub,by="gene")
master <- ub %>% left_join(gst,by="gene",relationship="one-to-one") %>%
  left_join(dna,by="gene",relationship="one-to-one") %>%
  left_join(histone,by="gene",relationship="one-to-one") %>%
  mutate(GST_tested=!is.na(mecp2_nearest_fdr),CG_tested=!is.na(mc_q) & !is.na(hmc_q),
         GST_nearest_direction=coalesce(GST_nearest_direction,"no_assigned_peak"),
         GST_any_direction=coalesce(GST_any_direction,"no_assigned_peak"))
stopifnot(nrow(master)==nrow(ub),!anyDuplicated(master$gene))
print(with(master,table(GST_tested,CG_tested)))
cat(nrow(missing_gst),"missing GST,",nrow(missing_dna),"missing unambiguous DNA,",
    nrow(outside_ub),"GST genes outside the K119ub table\n")
print(master %>% filter(gene==example_gene))
write_precise(master,file.path(panel_dir,"59_quadrant_master_corrected.tsv.gz"))

# 2. The available measurements differ by assay. Retain the separate
# missing-peak category. The gene-body ub fold requires measurable signal
# in both groups. DNA effects are fractions. Histone changes are log2.
profile_marks <- c("gb_log2fc","k119ub_fold","mc_diff","hmc_diff","k27ac_fold","k27me3_fold")
describe_gst <- function(definition) {
  bind_rows(lapply(split(master,master[[definition]]),function(d) {
    bind_rows(lapply(profile_marks,function(mark) {
      x <- d[[mark]]
      if (mark=="gb_log2fc") x <- x[d$gb_signal_class=="quantifiable"]
      x <- x[is.finite(x)]
      data.frame(definition,GST_group=d[[definition]][1],mark,n_all=nrow(d),n_measured=length(x),
        mean=if(length(x)) mean(x) else NA_real_,median=median(x),
        n_positive=sum(x>0),n_negative=sum(x<0))
    }))
  }))
}
profiles <- bind_rows(describe_gst("GST_nearest_direction"),describe_gst("GST_any_direction"))
print(profiles %>% filter(mark=="mc_diff"))
write_precise(profiles,file.path(panel_dir,"60_gst_profiles_corrected.tsv"))

# 3. Require both assays for the three sets. A significant nearest
# gain and any gain ask different questions when multiple peaks map to
# a gene. The GO-derived list was generated independently of either call.
joint <- master %>% filter(CG_tested,GST_tested) %>%
  mutate(is_neuronal=gene %in% neuronal,GST_nearest_gain=GST_nearest_direction=="gain",
         GST_any_gain=GST_any_direction %in% c("gain_only","both"))
overlap <- as.data.frame(with(joint,table(is_neuronal,cg_coordination,GST_nearest_gain)))
stopifnot(sum(overlap$Freq)==nrow(joint))
write_precise(joint,file.path(panel_dir,"74_measured_gene_universe_corrected.tsv.gz"))
write_precise(overlap,file.path(panel_dir,"74_exclusive_overlap_corrected.tsv"))

# 4. The original R correction used the conditional maximum-likelihood
# odds ratio from fisher.test. This differs slightly from the sample OR
# used in the later peak-level analysis. Each table keeps all four cells.
association <- function(a,b,comparison) {
  stopifnot(!anyNA(a),!anyNA(b))
  cells <- matrix(c(sum(a & b),sum(a & !b),sum(!a & b),sum(!a & !b)),nrow=2,byrow=TRUE)
  test <- fisher.test(cells)
  data.frame(population="GST and CG measured, unique paired symbol interval",comparison,
      a_and_b=cells[1,1],a_only=cells[1,2],b_only=cells[2,1],neither=cells[2,2],n=sum(cells),
      OR=unname(test$estimate),CI_lo=test$conf.int[1],CI_hi=test$conf.int[2],p_value=test$p.value)
}
nearest <- association(joint$GST_nearest_gain,joint$cg_coordination,"GST nearest gain x CG coordinated")
print(nearest)
tests <- bind_rows(nearest,
  association(joint$GST_any_gain,joint$cg_coordination,"Any GST gain x CG coordinated"),
  association(joint$is_neuronal,joint$cg_coordination,"Neuronal x CG coordinated"),
  association(joint$is_neuronal,joint$GST_nearest_gain,"Neuronal x GST nearest gain"))
print(tests %>% select(comparison,OR,CI_lo,CI_hi,p_value))
write_precise(tests,file.path(panel_dir,"74_pairwise_associations_corrected.tsv"))
cat("Saved",nrow(joint),"jointly measured genes and four comparisons in",panel_dir,"\n")
