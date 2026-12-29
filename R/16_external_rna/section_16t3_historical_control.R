# 16_external_rna/section_16t3_historical_control.R
# Historical diagnostic only. Why was the adjusted control comparison finite?
# Unit    A gene in the pooled FANS exon comparison
# Inputs  16t complete-case definition, 16f2 tracks, pre-fit archived RNA and
#         state measurements at the identical text import boundary
# Outputs 16_external_rna/tables/coverage_historical_control* and historical comparison
# From research/R in mariner_env run   Rscript 16_external_rna/section_16t3_historical_control.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/pooled_effects.R")
source("16_external_rna/gene_adjustment.R")
source("shared/formats.R")
out <- "16_external_rna/tables"
source_tables <- "../investigations/perturbation_rna/results"
source_rna <- "../investigations/rna/tables"
tracks <- "16_external_rna/imported"
pd <- reticulate::import("pandas",convert = FALSE)
np <- reticulate::import("numpy",convert = FALSE)
# The reported digits are correlations of solver error. Preserve the exact
# decimal parsing, transcendental functions and LAPACK arithmetic here only.
read_source <- function(dir,name) reticulate::py_to_r(pd$read_table(file.path(dir,name)))
log2_old <- function(x) as.numeric(reticulate::py_to_r(np$log2(x)))
log10_old <- function(x) as.numeric(reticulate::py_to_r(np$log10(x)))

# 16t3.1  Recover the exact input digits of this fit
# Both pooled pairs, the three Bap1 effect tables and the state columns
# have independent preceding comparisons. The numerical replay begins
# with their archived pre-fit measurements, never the earlier coefficients.
first <- read_signal("ctrl_1",dir = tracks)
second <- read_signal("ctrl_2",dir = tracks)
genes <- read.delim(file.path(out,"coverage_gene_annotation.tsv.gz"))
ctrl1 <- first$exon_union[match(genes$gene_id,first$gene_id)]
ctrl2 <- second$exon_union[match(genes$gene_id,second$gene_id)]
anchor <- genes$biotype == "protein_coding" & !genes$overlap_other_gene & ctrl1 >= 1 & ctrl2 >= 1
offset <- median(log2_old(ctrl2[anchor]/ctrl1[anchor]))
control_change <- log2_old((ctrl2+1)/(ctrl1+1))-offset
etv1 <- read_source(source_tables,"coverage_etv1_vs_ctrl_1.tsv.gz")
top <- read_source(source_tables,"coverage_top1_2b_vs_ctrl_2.tsv.gz")
stopifnot(identical(etv1$gene_id,genes$gene_id),identical(top$gene_id,genes$gene_id))
coverage <- data.frame(gid = genes$gene_id_unversioned,length = genes$end-genes$start,
  left = etv1$ctrl_exon_union,right = top$ctrl_exon_union,etv1 = etv1$lfc_exon_union_pc1_median_centered,
  top = top$lfc_exon_union_pc1_median_centered,control = control_change,biotype = genes$biotype)
normal <- read_source(source_tables,"sepp_gene_reference.tsv.gz")
state <- c(normal_terms,rev(specificity_terms))
bap1 <- read_source(source_tables,"bap1_effects.tsv.gz") %>% select(gid,stage,bap1,baseline)
salmon <- read_source(source_rna,"salmon_adult_adjusted_genes.tsv")
counts <- read_source(source_rna,"salmon_adult_adjusted_normalized_counts.tsv")
control_samples <- filter(read_source(source_rna,"public_rnaseq_biology.tsv"),
                          stage == "adult",condition == "ctrl")$accession
# pandas sums each column in encounter order for these seven libraries.
counts$baseline <- Reduce("+",counts[control_samples])/length(control_samples)
additional <- transmute(salmon,gid = gene_id_unversioned,stage = "adult_salmon",bap1 = log2FoldChange,
                        baseline = counts$baseline[match(gene_id,counts$gene_id)])
effects <- bind_rows(bap1,additional)

# 16t3.2  The control exon ratio is already a linear combination of columns
# in the adjustment. The tiny remainder is entirely numerical. Recreate the
# old finite correlations and contrast them with the corrected missing values.
diagnostic <- inputs <- list()
result <- read.delim(file.path(out,"coverage_bap1_direct_comparison.tsv"))
for (age in rna_ages) {
  d <- coverage %>%
    inner_join(filter(effects,stage == age),by = "gid",relationship = "one-to-one") %>%
    left_join(select(normal,gid,all_of(state)),by = "gid",relationship = "one-to-one") %>%
    filter(biotype == "protein_coding",baseline >= 10,is.finite(bap1),left >= 1,right >= 1,
           if_all(all_of(c("etv1","top","control",state)),is.finite))
  design <- cbind(const = 1,category_columns(quantile_band(log10_old(d$length)),"length"),
        category_columns(quantile_band(log2_old(d$baseline+1)),"baseline"),
        left = log2_old(d$left+1),right = log2_old(d$right+1),as.matrix(d[state]))
  outcomes <- as.matrix(d[c("bap1","etv1","top","control")])
  fit <- np$linalg$lstsq(design,outcomes,rcond = NULL)
  fitted <- reticulate::py_to_r(np$matmul(design,fit[[0L]]))
  residual <- outcomes-fitted
  direct <- d$control-(design[,"right"]-design[,"left"]-offset)
  stopifnot(max(abs(direct)) < 1e-12,max(abs(residual[,"control"])) < 1e-10)
  r <- cor(residual[,"bap1"],residual[,"control"])
  rho <- cor(residual[,"bap1"],residual[,"control"],method = "spearman")
  selected <- which(result$stage == age & result$measure == "exon_union" &
                    result$model == "partial_normal_and_specificity")
  stopifnot(length(selected) == 1L,is.na(result$control_diff_pearson[selected]))
  result$control_diff_pearson[selected] <- r
  result$control_diff_spearman[selected] <- rho
  diagnostic[[age]] <- data.frame(stage = age,n = nrow(d),max_abs_identity_error = max(abs(direct)),
    max_abs_control_residual = max(abs(residual[,"control"])),sd_residual = sd(residual[,"control"]),
    historical_pearson = r,historical_spearman = rho,corrected_pearson = NA_real_,corrected_spearman = NA_real_)
  inputs[[age]] <- list(gid = d$gid,x = design,y = outcomes,residual = residual)
}
print(bind_rows(diagnostic))
readr::write_tsv(bind_rows(diagnostic),file.path(out,"coverage_historical_control.tsv"))
readr::write_tsv(result,file.path(out,"coverage_bap1_direct_comparison_historical.tsv"))
saveRDS(inputs,file.path(out,"coverage_historical_control_inputs.rds"))
