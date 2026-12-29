# 10_rna/section_10e_exon_counts.R
# Do integer exon counts support the adult RNA estimates from transcripts?
# Unit    Adult gene or transposable element across 7 control and 7 mutant animals
# Inputs  10a annotation and metadata, TEtranscripts counts, lab DESeq2 export
# Output  10_rna/tables/adult_te_* including independent refits and legacy values
# From research/R in R_env run   Rscript 10_rna/section_10e_exon_counts.R

suppressPackageStartupMessages(library(DESeq2))
source_dir <- "/data2/rs_256/rnaseq/mouse/TE_analysis/260530_results"
out <- "10_rna/tables"
min_total <- 10
write_tsv <- function(x, label) {
  write.table(x, file.path(out, paste0(label, ".tsv")), sep = "\t", row.names = FALSE,
              quote = FALSE, na = "NA")
  cat(sprintf("%s/%s.tsv   %d rows\n", out, label, nrow(x)))
}

# 10e.1  Reconstruct the input including repeats
# The TE features contribute to size factors, dispersion and multiple testing.
# Keep them in both fits before restricting the exported contrast to genes.
raw <- read.delim(file.path(source_dir, "TE_analysis.cntTable"), row.names = 1, check.names = FALSE)
sample_ids <- sub(".*(RNAseqLate(Ctrl|Mut)[0-9]+)_Aligned.*", "\\1", names(raw))
expected <- c(paste0("RNAseqLateMut",1:7), paste0("RNAseqLateCtrl",1:7))
stopifnot(identical(sample_ids, expected), !anyDuplicated(rownames(raw)),
          all(is.finite(as.matrix(raw))), min(raw) >= 0)
names(raw) <- sample_ids
eligible <- rowSums(raw) >= min_total
cat(nrow(raw), "features,", sum(eligible), "eligible,", sum(raw != round(raw)),
    "non-integer cells\n")
below_threshold <- raw[!eligible, ]
counts_to_fit <- round(raw[eligible, ])
samples <- read.delim(file.path(out, "public_rnaseq_biology.tsv"))
adult <- samples[match(sample_ids, samples$public_name), ]
stopifnot(identical(adult$public_name, sample_ids), all(adult$stage == "adult"),
          all(adult$condition == ifelse(grepl("Mut", sample_ids),"mut","ctrl")))
rownames(adult) <- sample_ids
adult$condition <- factor(adult$condition, c("ctrl","mut"))
adult$stratum <- with(adult, interaction(age_days, sex, collection_date, birth_date, drop = TRUE))
sizes <- table(adult$stratum, adult$condition)
print(sizes)
stopifnot(all(sizes[, 1] == sizes[, 2]))

# 10e.2  First estimate the original unadjusted mutant/control contrast
# The adult TE count matrix is a different measurement of the same animals
# used for Salmon. It offers a sensitivity test, not another biological cohort.
basic <- data.frame(condition = factor(ifelse(grepl("Mut", sample_ids), "Mut", "Ctrl")),
                    row.names = sample_ids)
fit_basic <- DESeqDataSetFromMatrix(counts_to_fit, basic, design = ~condition)
fit_basic <- DESeq(fit_basic)
all_features <- as.data.frame(results(fit_basic, contrast = c("condition","Mut","Ctrl")))
all_features$feature <- rownames(all_features)
write_tsv(all_features, "adult_te_refit_all_features")
normalized <- as.data.frame(counts(fit_basic, normalized = TRUE))
write_tsv(data.frame(sample = sample_ids, condition = basic$condition,
                     size_factor = sizeFactors(fit_basic)), "adult_te_size_factors")

# 10e.3  Adjust for known age, sex, birth and collection strata
# This is the adult estimate compared against the external perturbations.
# An absent coefficient indicates the count filter or another failed test.
fit_adjusted <- DESeqDataSetFromMatrix(counts_to_fit, adult, design = ~stratum + condition)
fit_adjusted <- DESeq(fit_adjusted)
results_adjusted <- as.data.frame(results(fit_adjusted, contrast = c("condition","mut","ctrl")))
annotation <- read.delim(file.path(out, "gencode_vM10_genes_bed_coordinates.tsv"))
no_count_record <- subset(annotation, !gene_id %in% rownames(raw))
with_record <- subset(annotation, gene_id %in% rownames(raw))
cat(nrow(with_record), "genes with records,", nrow(no_count_record), "without\n")
stats_fields <- c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
# Each row of the annotation has exactly one gene ID. Include untested rows.
attach_gene_results <- function(genes, estimates) {
  stopifnot(!anyDuplicated(genes$gene_id), !anyDuplicated(rownames(estimates)))
  selected <- estimates[match(genes$gene_id, rownames(estimates)), stats_fields]
  selected$ci95_low_log2 <- selected$log2FoldChange - qnorm(.975) * selected$lfcSE
  selected$ci95_high_log2 <- selected$log2FoldChange + qnorm(.975) * selected$lfcSE
  rownames(selected) <- rownames(genes)
  cbind(genes, selected)
}
adjusted_genes <- attach_gene_results(with_record, results_adjusted)
write_tsv(adjusted_genes, "adult_te_age_sex_adjusted_genes")
print(subset(adjusted_genes, gene_symbol %in% c("Bap1","Dnmt3a","Tet1","Tet2","Tet3"),
             select = c(gene_symbol, baseMean, log2FoldChange, lfcSE, padj)))

# 10e.4  Put the independent and lab fits on the historical count-table order
# Historical downstream summaries used the lab CSV for the unadjusted field
# and freshly normalized counts for each sample. Save that branch separately.
raw_genes <- raw[rownames(raw) %in% annotation$gene_id, ]
genes <- annotation[match(rownames(raw_genes), annotation$gene_id), ]
normalized_genes <- normalized[match(genes$gene_id, rownames(normalized)), ]
names(raw_genes) <- paste0("raw_", names(raw_genes))
names(normalized_genes) <- paste0("normalized_", names(normalized_genes))
rownames(raw_genes) <- rownames(normalized_genes) <- rownames(genes)
refit_genes <- attach_gene_results(genes, all_features)
write_tsv(refit_genes, "adult_te_refit_genes")
lab_release <- read.csv(file.path(source_dir,"TE_DESeq2_results.csv"))
stopifnot(!anyDuplicated(lab_release$feature), setequal(lab_release$feature, rownames(counts_to_fit)))
rownames(lab_release) <- lab_release$feature
lab_genes <- attach_gene_results(genes, lab_release)
adult_genes <- cbind(lab_genes, raw_genes, normalized_genes)
write_tsv(adult_genes, "adult_te_genes")

# The same proposed candidate panel is used for the original workbooks.
targets <- c("Bap1", "Tet1", "Tet2", "Tet3", "Dnmt1", "Dnmt3a", "Dnmt3b",
             "Dnmt3l", "Mecp2", "Slc23a1", "Slc23a2", "Slc2a1", "Slc2a3",
             "Tdg", "Uhrf1", "Gadd45a", "Gadd45b", "Gadd45g",
             "Idh1", "Idh2", "Idh3a", "Idh3b", "Idh3g", "Ogdh", "Ogdhl",
             "Asxl1", "Asxl2", "Asxl3", "Hcfc1", "Ogt", "Foxk1", "Foxk2",
             "Ring1", "Rnf2", "Ezh1", "Ezh2", "Eed", "Suz12",
             "Prune2", "Xkr4", "Atp2b4", "Syt1", "Iqsec3",
             "Gabra6", "Grin2c", "Cbln1", "Atoh1", "Pax6", "Neurod1",
             "Gfap", "Aqp4", "Pcp2", "Pvalb", "Mbp", "Aif1", "Ptprc")
write_tsv(data.frame(gene_symbol = targets), "candidate_gene_list")
write_tsv(subset(adult_genes, gene_symbol %in% targets), "adult_te_candidates")
write_tsv(subset(adjusted_genes, gene_symbol %in% targets), "adult_te_age_sex_adjusted_candidates")
sessionInfo()
