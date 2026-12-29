# 86_chemical_balance/section_86f_different_pools.R
# Is CA methylation related to the amount or the composition of modified CG?
# Unit: one linked coding gene with finite values for the two measurements.
# Inputs: 86e aligned gene bodies.
# Outputs: 86_chemical_balance/tables/{gene_associations.tsv,
#          gene_deletions.tsv,paired_genes.tsv.gz}
# Working directory: research/R
# Rscript 86_chemical_balance/section_86f_different_pools.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/gene_pairs.R")
genes <- readRDS(file.path(chemistry_tables,"chemistry_link.rds"))
groups <- gene_cohorts(genes)
interval_groups <- c("all","isolated_long")
interval_predictors <- c("CA_d_raw","CAC","male","female","log2FoldChange")
data.table::setDTthreads(1L)

# 1. Use male CA and female total modified CG first. This excludes
# overlap of tissue donors between assays. The alternative raw CA mean
# includes both sexes, as do the other model-based CA measurements.
example <- paired_measurements(genes,"male","T")
print(head(example))
cat("Male CA versus female T, Spearman",cor(example$predictor,example$effect,method="spearman"),"\n")
write_precise(example,file.path(chemistry_tables,"paired_genes.tsv.gz"))
print(vapply(groups,sum,0L))

# 2. Compare the same two measurements in each chosen population.
# Sex and batch are switched in both directions. Removing an autosome
# changes which genes are ranked, so recompute ranks for each omission.
score <- function(d,cohort,source,term) {
  values <- paired_measurements(d,source,term)
  rho <- cor(values$predictor,values$effect,method="spearman")
  deleted <- NULL
  half <- NA_real_
  if (cohort %in% interval_groups && source %in% interval_predictors) {
    left <- vapply(autosomes,function(chr) {
      keep <- values$chrom!=chr
      cor(values$predictor[keep],values$effect[keep],method="spearman")
    },0)
    half <- 2.100922*sqrt(18*mean((left-mean(left))^2))
    deleted <- data.frame(genes=cohort,predictor=source,metric=term,as.list(left))
  }
  point <- data.frame(genes=cohort,predictor=source,CG_evaluation=assay_roles[[source]],metric=term,
                     n=nrow(values),rho,genome_lo=rho-half,genome_hi=rho+half)
  list(point=point,deletions=deleted)
}
records <- list()
for (label in names(groups)) {
  d <- genes[groups[[label]], ]
  for (predictor in names(assay_roles)) for (term in gene_terms) {
    id <- paste(label,predictor,term)
    records[[id]] <- score(d,label,predictor,term)
  }
}
results <- bind_rows(lapply(records,"[[","point"))
omissions <- bind_rows(lapply(records,"[[","deletions"))
print(results %>% filter(genes %in% interval_groups,predictor %in% c("male","female","CA_d_raw","CAC")) %>%
  select(genes,predictor,metric,n,rho) %>% tidyr::pivot_wider(names_from=metric,values_from=rho))
write_precise(results,file.path(chemistry_tables,"gene_associations.tsv"))
write_precise(omissions,file.path(chemistry_tables,"gene_deletions.tsv"))
cat(nrow(results),"rank associations and",nrow(omissions)*19L,"chromosome omissions in",chemistry_tables,"\n")
