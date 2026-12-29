# 13_cell_state/section_13c_eomes_followup.R
# Is the Eomes decrease representative of other unipolar brush cell markers?
# Unit    Gene effect per source or one comparison across seven adult mutants
# Inputs  10d-e fits, 11a workbooks, 12b deletion ratio, 13a marker scores
# Outputs 13_cell_state/tables/followup_ubc_regional_gene_effects.tsv and
#         within_mutant_marker_deletion_ratio.tsv
# From research/R in cleave run   Rscript 13_cell_state/section_13c_eomes_followup.R

suppressPackageStartupMessages(library(dplyr))
rna <- "10_rna/tables"
workbooks <- "11_workbooks/tables"
out <- "13_cell_state/tables"
groups <- list(
  ubc_lineage_and_subtype = c("Eomes","Lmx1a","Kirrel3","Grm1","Plcb4","Calb2","Plcb1","Hcrtr2","Trpc3","Gria2"),
  granule_regional = c("Rasgrf1","Gprin3","Galntl6","Chrm3","Nr4a2","Ebf1"),
  bergmann_regional = "Wif1")
sources <- c("adult","adult_te","adult_te_age_sex_adjusted","p12_tads","p12_early_modality",
             "salmon_p12_original_only_unadjusted","salmon_p12_original_only_adjusted",
             "salmon_p12_unadjusted","salmon_p12_adjusted","salmon_adult_unadjusted","salmon_adult_adjusted")

# 13c.1  Keep a separate row for every proposed marker, even if absent
# These groups were examined after seeing Eomes. No new discovery-level
# adjustment is inferred from this post hoc comparison.
rows <- list()
for (label in sources) {
  folder <- if (label %in% c("adult","p12_tads","p12_early_modality")) workbooks else rna
  table <- data.table::fread(file.path(folder,paste0(label,"_genes.tsv")),
                             data.table = FALSE,na.strings = "NA",nThread = 1)
  unique_names <- table %>% filter(!duplicated(gene_symbol),!duplicated(gene_symbol,fromLast = TRUE)) %>%
    select(gene_symbol,baseMean,log2FoldChange,lfcSE,pvalue,padj)
  for (panel in names(groups)) {
    rows[[length(rows)+1L]] <- data.frame(gene_symbol = groups[[panel]]) %>%
      left_join(unique_names,by = "gene_symbol",relationship = "one-to-one") %>%
      mutate(source = label, marker_group = panel)
  }
}
markers <- bind_rows(rows)
print(filter(markers,source == "salmon_adult_adjusted",marker_group == "ubc_lineage_and_subtype"))
readr::write_tsv(markers,file.path(out,"followup_ubc_regional_gene_effects.tsv"),num_threads = 1,na = "")

# 13c.2  Is residual floxed RNA associated with the marker scores?
# Restrict to the seven mutants. The denominator is retained-exon depth.
# Reproduce the two-sided t approximation for Spearman as in SciPy.
scores <- read.delim(file.path(out,"cell_marker_scores_per_sample.tsv"))
depth <- read.delim("12_splicing/tables/bap1_deletion_per_library.tsv")
mutants <- scores %>% filter(source == "adult_te",condition == "mut") %>%
  left_join(select(depth,sample,floxed_vs_other_depth),by = c("public_name" = "sample"),relationship = "many-to-one")
panels <- c("non_target_broad","granule_lineage","granule_mature",
            "non_target_minus_granule_lineage","non_target_minus_granule_mature","ubc")
results <- list()
for (name in panels) {
  m <- filter(mutants,panel == name)
  stopifnot(nrow(m) == 7L,!anyDuplicated(m$sample),!anyNA(m$floxed_vs_other_depth))
  for (method in c("pearson","spearman")) {
    test <- cor.test(m$score,m$floxed_vs_other_depth,method = method,exact = FALSE)
    results[[length(results)+1L]] <- data.frame(panel = name,n_mut = nrow(m),method = paste0(method,"r"),
                                               correlation = unname(test$estimate),pvalue = test$p.value)
  }
}
correlations <- bind_rows(results)
print(correlations)
readr::write_tsv(correlations,file.path(out,"within_mutant_marker_deletion_ratio.tsv"),num_threads = 1)
cat("Saved the exploratory follow-up tables to",out,"\n")
