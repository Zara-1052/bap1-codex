# 17_introns/section_17k_pooled_comparison.R
# Was the earlier association stronger with total intronic RNA than with exon RNA?
# Unit    One commonly measured gene, resampled by genomic block
# Inputs  17g Bap1 position estimates, 16t pooled FANS tracks and 15c normal covariates
# Outputs 16_external_rna/tables/coverage_bap1_intronic_*
# From research/R in mariner_env run   Rscript 17_introns/section_17k_pooled_comparison.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/tables"
lab <- read.delim("17_introns/tables/gradient_genes.tsv.gz",quote = "",na.strings = c("","NA"))
coverage <- data.table::fread(file.path(out,"coverage_common_fans_effects.tsv.gz"),data.table = FALSE,nThread = 1)
stream <- pcg64(67291L)
terms <- c("bap1_exon","intronic_total","intronic_ratio")
starts <- c("etv1_ctrl_exon_union","top1_2b_ctrl_exon_union")
panels <- c("etv1","top1_2b")
external <- c(unlist(lapply(c("intron_only","full_body","exon_union"),function(feature)
              paste0(panels,"_lfc_",feature,"_pc1_median_centered"))),paste0(panels,"_intronic_gradient_pc0"))
features <- c(normal_terms,"adult_GC_defined_specificity")

# 17k.1  Match identical genes across the three lab outcomes
# Pooled FANS intronic coverage includes broader regions than the
# disjoint 17a mask. Restrict before contrasting all three correlations.
data <- lab %>% rename(bap1_exon = log2FoldChange) %>%
  mutate(block = paste0(chrom,":",floor((start+end)/2/5000000))) %>%
  inner_join(select(coverage,gid,all_of(c(starts,external))),by = "gid",relationship = "one-to-one") %>%
  left_join(select(normal_genes(),gid,all_of(features)),by = "gid",relationship = "one-to-one")
groups <- list(parent_main = data$main,parent_secondary = data$main & data$panel == "other",
               all_long = data$long & is.finite(data$bap1_exon),moderate_length = data$middle)
write <- function(rows,label) {
  path <- file.path(out,paste0("coverage_bap1_intronic_",label))
  readr::write_tsv(rows,path,na = "",num_threads = 1)
  cat(path,nrow(rows),"rows\n")
}
write(data,"joined.tsv.gz")

# 17k.2  Partial correlations use continuous length and baseline terms
# In the paired difference the external predictor stays the same. Positive
# means stronger association with lab intronic abundance than with exons.
rows <- differences <- records <- list()
for (label in names(groups)) for (threshold in c(1,5)) {
  frame <- data[which(groups[[label]]), ] %>%
    filter(measured,if_all(all_of(starts),~.x >= threshold),if_all(all_of(c(external,terms,features)),is.finite))
  cat(label,threshold,nrow(frame),"complete genes\n")
  if (nrow(frame) < 10L) next
  design <- cbind(const = 1,length = log2(frame$length),bap1_baseline = log2(frame$baseMean+1),
                  etv1_baseline = log2(frame$etv1_ctrl_exon_union+1),top_baseline = log2(frame$top1_2b_ctrl_exon_union+1),
                  as.matrix(frame[features]))
  for (method in c("unadjusted","partial_normal_specificity")) {
    values <- if (method == "unadjusted") frame else adjust_changes(frame,c(terms,external),design)
    header <- data.frame(group = label,threshold,model = method,n = nrow(values))
    for (lab_measure in terms) for (external_measure in external) {
      a <- values[[lab_measure]]
      b <- values[[external_measure]]
      rows[[length(rows)+1L]] <- data.frame(header,Bap1_measure = lab_measure,external_measure,
                                  pearson = cor(a,b),spearman = cor(a,b,method = "spearman"))
    }
    for (panel in panels) {
      x <- values[[paste0(panel,"_lfc_intron_only_pc1_median_centered")]]
      a <- values$intronic_total
      b <- values$bap1_exon
      interval <- correlation_difference(values,x,a,b,stream)
      differences[[length(differences)+1L]] <- data.frame(header,panel,
        comparison = "bap1_intronic_minus_exon_correlation",difference = cor(x,a)-cor(x,b),
        ci_low = interval$interval[1],ci_high = interval$interval[2])
      records[[length(records)+1L]] <- data.frame(header,panel,interval$record)
    }
  }
}
write(bind_rows(rows),"correlations.tsv")
write(bind_rows(differences),"exon_difference.tsv")
write(bind_rows(records),"draws.tsv")
