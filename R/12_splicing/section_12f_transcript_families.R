# 12_splicing/section_12f_transcript_families.R
# Is the RNA response concentrated in a complete coding family?
# Unit    Dnmt3a or Tet3 transcript group in an individual Salmon library
# Inputs  10a sample and transcript IDs, retained 10c estimates, 12c annotation
# Outputs 12_splicing/tables/salmon_*isoform* and salmon_Tet3_ratio_models.tsv
# From research/R in cleave run   Rscript 12_splicing/section_12f_transcript_families.R

suppressPackageStartupMessages({library(tximport); library(DESeq2)})
input <- "12_splicing/tables"
rna <- "10_rna/tables"
retained <- "/data2/codex/work/retained/rna/public_salmon"
adult_quant <- Sys.getenv("RNA_ADULT_QUANT", retained)
out <- Sys.getenv("RNA_ISOFORM_DIR", input)
if (adult_quant != retained && out == input) stop("Choose a new destination for fresh quantifications")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
options(readr.num_threads = 1)
write_tsv <- function(x,name) {
  write.table(x,file.path(out,paste0(name,".tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
  cat(name,nrow(x),"rows\n")
}
samples <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
routes <- read.delim(file.path(rna,"public_rnaseq_samples.tsv"))
samples$condition <- factor(samples$condition,c("ctrl","mut"))
samples$stage <- factor(samples$stage,c("p12","adult"))
samples$age <- factor(samples$age_days)
samples$sex <- factor(samples$sex)
samples$stratum <- with(samples,interaction(age,sex,birth_date,collection_date,drop = TRUE))
rownames(samples) <- samples$accession
quant <- setNames(file.path(ifelse(samples$stage == "adult",adult_quant,retained),
                            samples$accession,"quant.sf"),samples$accession)

# 12f.1  Separate annotated families, keeping a residual category
# All other genes remain in the analysis for normalization, dispersion and
# genome-wide adjustment. The unannotated short Tet1 form has no own row.
tx <- read.delim(file.path(rna,"gencode_vM10_transcript_gene.tsv"))
dnmt <- read.delim(file.path(input,"dnmt3a_transcript_annotation.tsv"))
tet <- read.delim(file.path(input,"tet_isoform_annotation.tsv"))
dnmt_long <- dnmt$transcript_id[dnmt$long_full_length]
dnmt_short <- dnmt$transcript_id[dnmt$short_full_length]
tet_long <- tet$transcript_id[tet$gene == "Tet3" & tet$coding_aa == 1803]
tet_short <- tet$transcript_id[tet$gene == "Tet3" & tet$coding_aa == 1668]
stopifnot(length(dnmt_long) == 2, length(dnmt_short) == 2,length(tet_long) == 1,length(tet_short) == 1)
tx$feature <- tx$gene_id
tx$feature[tx$gene_symbol == "Dnmt3a"] <- "Dnmt3a_other_annotated"
tx$feature[tx$gene_symbol == "Tet3"] <- "Tet3_other_annotated"
tx$feature[tx$transcript_id %in% dnmt_long] <- "Dnmt3a_full_length_908aa"
tx$feature[tx$transcript_id %in% dnmt_short] <- "Dnmt3a_short_689aa"
tx$feature[tx$transcript_id %in% tet_long] <- "Tet3_full_length_1803aa"
tx$feature[tx$transcript_id %in% tet_short] <- "Tet3_short_1668aa"
family_map <- subset(tx, gene_symbol %in% c("Dnmt3a","Tet3"))
special <- unique(family_map$feature)
print(table(family_map$feature))
write_tsv(family_map,"salmon_isoform_transcript_groups")

# 12f.2  Aggregate all transcript assignments and refit the count model
# Hold the early import separate to preserve the original length imputations.
# Only the partial eight-library sensitivity uses the direct download route.
cohorts <- list(all = samples, p12 = samples[samples$stage == "p12", ],
                p12_original_only = samples[samples$accession %in%
                  routes$accession[routes$route == "public_original_fastq" & routes$stage == "p12"], ])
for (cohort in names(cohorts)) {
  m <- cohorts[[cohort]]
  imported <- tximport(quant[m$accession],type = "salmon",tx2gene = tx[c("transcript_id","feature")],
                       countsFromAbundance = "no")
  stopifnot(identical(colnames(imported$counts),m$accession))
  prefix <- paste0("salmon_",cohort,"_isoform_")
  for (quantity in c("counts","abundance","length")) {
    retained_ids <- intersect(special,rownames(imported[[quantity]]))
    rows <- imported[[quantity]][retained_ids, , drop = FALSE]
    write_tsv(data.frame(feature = retained_ids,rows,check.names = FALSE),paste0(prefix,"groups_",quantity))
  }
  estimates <- list()
  for (age_group in intersect(c("p12","adult"),as.character(m$stage))) {
    at_age <- droplevels(m[m$stage == age_group, ])
    stage_input <- imported
    for (quantity in c("counts","abundance","length")) {
      stage_input[[quantity]] <- imported[[quantity]][,at_age$accession,drop = FALSE]
    }
    designs <- list(unadjusted = ~condition,
                    adjusted = if (age_group == "p12") ~age + sex + condition else ~stratum + condition)
    for (label in names(designs)) {
      input_fit <- DESeqDataSetFromTximport(stage_input,at_age,designs[[label]])
      fit <- DESeq(input_fit[rowSums(counts(input_fit)) >= 10, ])
      response <- as.data.frame(results(fit,contrast = c("condition","mut","ctrl")))
      # Retain all six labels, even when an entire family fails the filter.
      family <- response[match(special,rownames(response)), ]
      family$feature <- special
      family$stage <- age_group
      family$model <- label
      family$ci95_low_log2 <- family$log2FoldChange - qnorm(.975) * family$lfcSE
      family$ci95_high_log2 <- family$log2FoldChange + qnorm(.975) * family$lfcSE
      estimates[[paste(age_group,label)]] <- family
    }
  }
  write_tsv(do.call(rbind,estimates),paste0(prefix,"group_results"))
}

# 12f.3  Compare Tet3 ratios within individual libraries
# TPM ratios remove the shared library scale. Estimated transcript allocation
# still depends on the model. Keep Dnmt3a short abundance visible because a
# ratio would depend strongly on the pseudocount when short RNA is absent.
abundance <- read.delim(file.path(out,"salmon_all_isoform_groups_abundance.tsv"),
                        row.names = 1,check.names = FALSE)
abundance <- as.matrix(abundance[,samples$accession])
samples$adult_mutant <- as.integer(samples$stage == "adult" & samples$condition == "mut")
samples$Dnmt3a_full_TPM <- abundance["Dnmt3a_full_length_908aa", ]
samples$Dnmt3a_short_TPM <- abundance["Dnmt3a_short_689aa", ]
samples$Tet3_full_TPM <- abundance["Tet3_full_length_1803aa", ]
samples$Tet3_short_TPM <- abundance["Tet3_short_1668aa", ]
samples$Tet3_log2_short_over_full <- with(samples,log2((Tet3_short_TPM+.01) / (Tet3_full_TPM+.01)))
write_tsv(samples,"salmon_isoform_abundance_per_library")
print(with(samples,table(stage,Dnmt3a_short_TPM == 0)))
early <- droplevels(subset(samples,stage == "p12"))
adult <- droplevels(subset(samples,stage == "adult"))
early_ratio <- lm(Tet3_log2_short_over_full ~ age + sex + condition, early)
adult_ratio <- lm(Tet3_log2_short_over_full ~ stratum + condition, adult)
change_in_response <- lm(Tet3_log2_short_over_full ~ stratum + condition + adult_mutant,samples)
ratio_estimate <- function(fit, term, label) {
  ci <- confint(fit,term)
  group <- fit$model$condition
  data.frame(contrast = label, log2_ratio_effect = unname(coef(fit)[term]),
             ci95_low = ci[1],ci95_high = ci[2],pvalue = summary(fit)$coefficients[term,4],
             n_ctrl = sum(group == "ctrl"),n_mut = sum(group == "mut"))
}
ratios <- rbind(ratio_estimate(early_ratio,"conditionmut","p12"),
                ratio_estimate(adult_ratio,"conditionmut","adult"),
                ratio_estimate(change_in_response,"adult_mutant","adult_minus_early_genotype_effect_on_ratio"))
print(ratios)
write_tsv(ratios,"salmon_Tet3_ratio_models")
sessionInfo()
