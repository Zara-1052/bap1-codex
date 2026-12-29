# 11_workbooks/section_11e_visible_genes.R
# How sensitive are the historical contrasts to sex, age and release choice?
# Unit    One visible workbook label across animals, using inferred counts
# Inputs  11a integer grids and size factors, 11d proposed sex and age metadata
# Outputs 11_workbooks/tables/*released_subset_genes.tsv and *recovered_joint*
# From research/R in R_env run   Rscript 11_workbooks/section_11e_visible_genes.R

suppressPackageStartupMessages(library(DESeq2))
out <- "11_workbooks/tables"
early_releases <- c("p12_tads","p12_early_modality")
read_grid <- function(label) {
  read.delim(file.path(out, paste0(label,"_inferred_integer_counts.tsv")),
             row.names = 1, check.names = FALSE)
}
write_estimates <- function(result, label) {
  rows <- as.data.frame(result)
  rows$gene_symbol <- rownames(rows)
  rows$ci95_low_log2 <- rows$log2FoldChange - qnorm(.975) * rows$lfcSE
  rows$ci95_high_log2 <- rows$log2FoldChange + qnorm(.975) * rows$lfcSE
  write.table(rows, file.path(out, paste0(label,".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(label,nrow(rows),"rows\n")
  rows
}
inferred <- read.delim(file.path(out,"workbook_inferred_size_factors.tsv"))
sex <- read.delim(file.path(out,"workbook_sex_rna_checks.tsv"))

# 11e.1  Refit the early releases with their own inferred size factors
# The alternate release includes a different mutant, so do not borrow the
# deposited age from the nearest suffix. Use RNA-inferred sex in both fits.
# The genotype-only fit measures what the visible subset can recover.
for (release in early_releases) {
  grid <- read_grid(release)
  factors <- subset(inferred, contrast == release)
  scaling <- factors$inferred_size_factor[match(names(grid),factors$sample)]
  samples <- subset(sex, source == release)
  samples <- samples[match(names(grid),samples$workbook_sample), ]
  stopifnot(identical(samples$workbook_sample,names(grid)), !anyNA(scaling))
  samples$condition <- factor(ifelse(grepl("mut",names(grid)),"mut","ctrl"), c("ctrl","mut"))
  samples$sex <- factor(samples$rna_inferred_sex)
  samples$age <- factor(samples$metadata_age_days)
  rownames(samples) <- samples$workbook_sample
  designs <- list(genotype_only = ~condition, sex_adjusted = ~sex + condition)
  if (release == "p12_tads" && all(samples$sex_matches_proposed_metadata)) {
    designs$sex_age_provisional_match <- ~sex + age + condition
  }
  for (model in names(designs)) {
    input <- DESeqDataSetFromMatrix(grid, samples, designs[[model]])
    sizeFactors(input) <- scaling
    fitted <- DESeq(input)
    change <- results(fitted, contrast = c("condition","mut","ctrl"))
    label <- paste(release,model,"released_subset_genes",sep = "_")
    estimates <- write_estimates(change,label)
    if (model == "genotype_only") {
      original <- read.delim(file.path(out,paste0(release,"_genes.tsv")))
      old <- original$log2FoldChange[match(estimates$gene_symbol,original$gene_symbol)]
      cat("Correlation with released estimates",cor(old,estimates$log2FoldChange,use = "complete.obs"),
          "median absolute difference",median(abs(old - estimates$log2FoldChange),na.rm = TRUE),"\n")
    }
  }
}

# 11e.2  Fit a direct age interaction on shared labels only
# Here size factors are re-estimated across ages on a restricted family.
# Changes in processing may contribute to the interaction. The primary
# deposited cohort analysis in 10d uses the independently quantified genes.
adult <- read_grid("adult")
for (release in early_releases) {
  young <- read_grid(release)
  common <- intersect(rownames(adult),rownames(young))
  missing_in_adult <- setdiff(rownames(young),rownames(adult))
  missing_in_young <- setdiff(rownames(adult),rownames(young))
  cat(release,length(common),"common,",length(missing_in_adult),"only early,",
      length(missing_in_young),"only adult\n")
  a <- adult[common, ]
  y <- young[common, ]
  names(a) <- paste0("adult_",names(a))
  combined <- cbind(y,a)
  samples <- data.frame(
    stage = factor(c(rep("early",ncol(y)),rep("adult",ncol(a))),c("early","adult")),
    condition = factor(ifelse(grepl("mut",names(combined)), "mut","ctrl"), c("ctrl","mut")),
    row.names = names(combined))
  input <- DESeqDataSetFromMatrix(combined,samples,design = ~stage * condition)
  joint <- DESeq(input)
  print(resultsNames(joint))
  prefix <- paste0(release,"_recovered_joint_")
  early_change <- write_estimates(results(joint,name = "condition_mut_vs_ctrl"),
                                  paste0(prefix,"early_mut_vs_ctrl"))
  normal_age <- write_estimates(results(joint,name = "stage_adult_vs_early"),
                                paste0(prefix,"ctrl_adult_vs_early"))
  interaction <- write_estimates(results(joint,name = "stageadult.conditionmut"),
                                 paste0(prefix,"genotype_age_interaction"))
  adult_change <- write_estimates(results(joint, contrast = list(c("condition_mut_vs_ctrl",
                                                                   "stageadult.conditionmut"))),
                                  paste0(prefix,"adult_mut_vs_ctrl"))
  factors <- data.frame(sample = names(combined), samples, normalized_size_factor = sizeFactors(joint))
  write.table(factors, file.path(out, paste0(prefix,"library_factors.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
sessionInfo()
