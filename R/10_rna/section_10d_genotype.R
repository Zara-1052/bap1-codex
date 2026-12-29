# 10_rna/section_10d_genotype.R
# Which genes respond to Bap1 loss, and does the response differ with age?
# Unit    GENCODE vM10 gene. Each sample contributes one RNA library.
# Inputs  10a tables and the 24 Salmon quantifications checked in 10c
# Output  salmon_* tables, import matrices, design matrices and gene estimates
# From research/R in cleave run   Rscript 10_rna/section_10d_genotype.R

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})
in_dir <- "10_rna/tables"
retained <- "/data2/codex/work/retained/rna/public_salmon"
# For the fresh 14-library branch put 10_rna/quantified here and direct the
# results to a new directory. The ten early estimates still come from retained.
adult_quant <- Sys.getenv("RNA_ADULT_QUANT", retained)
out <- Sys.getenv("RNA_MODEL_DIR", "10_rna/tables")
if (adult_quant != retained && out == in_dir) stop("Keep the new quantification in a separate folder")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
targets <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Slc2a3","Gclm")
minimum_fragments <- 10L
options(readr.num_threads = 1)
write_tsv <- function(x, label) {
  path <- file.path(out, paste0(label, ".tsv"))
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  cat(sprintf("  %s   %d rows\n", path, nrow(x)))
}
write_matrix <- function(x, label) {
  write_tsv(data.frame(gene_id = rownames(x), x, check.names = FALSE), label)
}

# 10d.1  Identify animals, reference levels and known biological strata
# Adult controls and mutants share age, sex and collection dates within strata.
# Across ages those strata do not overlap. They cannot identify a separate
# stage main effect while leaving all stratum intercepts free.
samples <- read.delim(file.path(in_dir, "public_rnaseq_biology.tsv"))
sources <- read.delim(file.path(in_dir, "public_rnaseq_samples.tsv"))
annotation <- read.delim(file.path(in_dir, "gencode_vM10_genes_bed_coordinates.tsv"))
transcripts <- read.delim(file.path(in_dir, "gencode_vM10_transcript_gene.tsv"))
stopifnot(!anyDuplicated(samples$accession), !anyDuplicated(transcripts$transcript_id),
          !anyDuplicated(annotation$gene_id), nrow(samples) == 24L)
rownames(samples) <- samples$accession
samples$condition <- factor(samples$condition, c("ctrl","mut"))
samples$stage <- factor(samples$stage, c("p12","adult"))
samples$sex <- factor(samples$sex)
samples$age <- factor(samples$age_days)
samples$stratum <- with(samples, interaction(age, sex, birth_date, collection_date, drop = TRUE))
samples$adult_mutant <- as.integer(samples$stage == "adult" & samples$condition == "mut")
print(with(samples, table(stratum, condition)))
early <- droplevels(subset(samples, stage == "p12"))
adult <- droplevels(subset(samples, stage == "adult"))
stopifnot(all(table(early$condition) == 5), all(table(adult$condition) == 7))

# 10d.2  Quantify genes using transcript assignment and effective length
# Each gene gets its estimated fragment sum. The abundance-weighted effective
# length supplies a gene-specific offset. Import early samples separately too,
# because imputation at zero abundance can depend on other libraries.
files <- setNames(file.path(ifelse(samples$stage == "adult", adult_quant, retained),
                           samples$accession, "quant.sf"), samples$accession)
if (!all(file.exists(files))) stop("Missing quantification ", files[!file.exists(files)][1])
index_ids <- data.table::fread(files[1], select = "Name", nThread = 1)$Name
for (f in files) {
  ids <- data.table::fread(f, select = "Name", nThread = 1)$Name
  if (!identical(ids, index_ids)) stop("Different transcript index ", f)
}
stopifnot(all(index_ids %in% transcripts$transcript_id))
unindexed <- subset(transcripts, !transcript_id %in% index_ids)
cat("Annotated transcripts outside the index", nrow(unindexed), "\n")
import_genes <- function(cohort, label) {
  tx <- tximport(files[cohort$accession], type = "salmon",
                 tx2gene = transcripts[c("transcript_id","gene_id")],
                 countsFromAbundance = "no")
  stopifnot(identical(dimnames(tx$counts), dimnames(tx$abundance)),
            identical(dimnames(tx$counts), dimnames(tx$length)),
            identical(colnames(tx$counts), cohort$accession))
  write_matrix(tx$counts, paste0(label, "_estimated_gene_fragments"))
  write_matrix(tx$abundance, paste0(label, "_gene_tpm"))
  write_matrix(tx$length, paste0(label, "_gene_effective_lengths"))
  tx
}
early_counts <- import_genes(early, "salmon_p12")
full_counts <- import_genes(samples, "salmon_all")

# 10d.3  Estimate a mutant/control log2 fold change within each age
# DESeqDataSetFromTximport rounds assigned fragments to integers. The
# minimum count is across ALL members of *this* fit. Excluded genes stay in
# the exported annotation, so untested genes remain distinguishable from
# genes with a measured null effect. Padj uses the DESeq2 default BH family
# after independent filtering. lfcSE is the Wald standard error.
fit_expression <- function(estimated, cohort, formula, label) {
  fit_input <- estimated
  for (quantity in c("counts", "abundance", "length")) {
    fit_input[[quantity]] <- estimated[[quantity]][, cohort$accession, drop = FALSE]
  }
  design_matrix <- model.matrix(formula, cohort)
  if (qr(design_matrix)$rank != ncol(design_matrix)) {
    print(design_matrix)
    stop("Rank deficient design for ", label)
  }
  cat("\n", label, deparse(formula), "\n")
  write_tsv(data.frame(accession = cohort$accession, design_matrix, check.names = FALSE),
            paste0(label, "_design"))
  all_genes <- DESeqDataSetFromTximport(fit_input, cohort, formula)
  keep <- rowSums(counts(all_genes)) >= minimum_fragments
  cat(sum(keep), "eligible,", sum(!keep), "below count filter\n")
  DESeq(all_genes[keep, ])
}
# Put filtered genes back in their original annotation order with missing estimates.
gene_results <- function(result, estimated, label) {
  fields <- as.data.frame(result)
  values <- fields[match(annotation$gene_id, rownames(fields)), ]
  rownames(values) <- rownames(annotation)
  values$ci95_low_log2 <- values$log2FoldChange - qnorm(.975) * values$lfcSE
  values$ci95_high_log2 <- values$log2FoldChange + qnorm(.975) * values$lfcSE
  values$gene_in_transcript_index <- annotation$gene_id %in% rownames(estimated$counts)
  values$in_model <- annotation$gene_id %in% rownames(fields)
  genes <- cbind(annotation, values)
  write_tsv(genes, label)
  print(genes[genes$gene_symbol %in% targets, c("gene_symbol","baseMean","log2FoldChange","lfcSE","padj")])
  genes
}
mutant_vs_control <- c("condition","mut","ctrl")
adult_fit <- fit_expression(full_counts, adult, ~stratum + condition, "salmon_adult_adjusted")
adult_genes <- gene_results(results(adult_fit, contrast = mutant_vs_control),
                            full_counts, "salmon_adult_adjusted_genes")
write_matrix(counts(adult_fit, normalized = TRUE), "salmon_adult_adjusted_normalized_counts")
# Inspect one gene from offset-adjusted counts to the plot below.
dnmt1 <- subset(adult_genes, gene_symbol == "Dnmt1")
print(counts(adult_fit, normalized = TRUE)[dnmt1$gene_id, ])

# Repeat the comparison in the early cohort, with a separate sex and day term.
early_fit <- fit_expression(early_counts, early, ~age + sex + condition, "salmon_p12_adjusted")
early_genes <- gene_results(results(early_fit, contrast = mutant_vs_control),
                            early_counts, "salmon_p12_adjusted_genes")
write_matrix(counts(early_fit, normalized = TRUE), "salmon_p12_adjusted_normalized_counts")
untested <- subset(early_genes, !in_model)

# 10d.4  Display the two age-specific estimates before testing an interaction
# Intervals here describe individual effects. Their overlap is not an
# interaction test. Directly estimate the difference of effects in 10d.5.
plot_rows <- rbind(transform(subset(early_genes, gene_symbol %in% targets), group = "P11–12"),
                   transform(subset(adult_genes, gene_symbol %in% targets), group = "P50–126"))
plot_rows$gene_symbol <- factor(plot_rows$gene_symbol, rev(targets))
write_tsv(plot_rows, "salmon_age_candidate_intervals")
suppressPackageStartupMessages(library(ggplot2))
dodge <- position_dodge(width = .48)
candidate_plot <- ggplot(plot_rows, aes(log2FoldChange, gene_symbol, colour = group)) +
  geom_vline(xintercept = 0, colour = "grey65") +
  geom_errorbar(aes(xmin = ci95_low_log2, xmax = ci95_high_log2),
                position = dodge, width = .2, orientation = "y") +
  geom_point(position = dodge, size = 2) +
  scale_colour_manual(values = c("#0F6F74","#B54B21")) +
  labs(title = "Nuclear RNA in early and adult cerebellum",
       subtitle = "Metadata-adjusted estimates with 95% Wald intervals",
       x = "log2(mutant / control)", y = NULL, colour = "Age") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), legend.position = "top")
figure_dir <- if (out == in_dir) "10_rna/figures" else file.path(out, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "10d_genotype.pdf"), candidate_plot, device = cairo_pdf,
       width = 7.4, height = 4.6)

# 10d.5  A direct interaction asks whether adult and early effects differ
# The indicator below is 1 only for adult mutants. Its coefficient therefore
# estimates adult minus early log2 change after allowing different baselines.
joint <- fit_expression(full_counts, samples, ~stratum + condition + adult_mutant,
                        "salmon_joint_adjusted")
print(resultsNames(joint))
interaction_genes <- gene_results(results(joint, name = "adult_mutant"),
                                  full_counts, "salmon_joint_adjusted_genotype_age_interaction")
joint_early <- gene_results(results(joint, name = "condition_mut_vs_ctrl"),
                            full_counts, "salmon_joint_adjusted_early_genotype")
joint_adult <- gene_results(results(joint, contrast = list(c("condition_mut_vs_ctrl","adult_mutant"))),
                            full_counts, "salmon_joint_adjusted_adult_genotype")

# The common-effect model omits the interaction. Read the interaction and its
# uncertainty alongside it before applying this summary to a particular gene.
shared_fit <- fit_expression(full_counts, samples, ~stratum + condition, "salmon_joint_common")
common_genes <- gene_results(results(shared_fit, name = "condition_mut_vs_ctrl"),
                             full_counts, "salmon_joint_adjusted_common_genotype")

# 10d.6  How much do known age and sex strata matter?
# A stage main effect now estimates adult minus early among controls.
basic_joint <- fit_expression(full_counts, samples, ~stage * condition, "salmon_joint_unadjusted")
write_matrix(counts(basic_joint, normalized = TRUE), "salmon_joint_unadjusted_normalized_counts")
print(resultsNames(basic_joint))
basic_interaction <- gene_results(results(basic_joint, name = "stageadult.conditionmut"),
                                  full_counts, "salmon_joint_unadjusted_genotype_age_interaction")
basic_early <- gene_results(results(basic_joint, name = "condition_mut_vs_ctrl"),
                            full_counts, "salmon_joint_unadjusted_early_genotype")
basic_adult <- gene_results(results(basic_joint, contrast = list(c("condition_mut_vs_ctrl",
                                                                   "stageadult.conditionmut"))),
                            full_counts, "salmon_joint_unadjusted_adult_genotype")
control_age <- gene_results(results(basic_joint, name = "stage_adult_vs_p12"),
                            full_counts, "salmon_joint_unadjusted_ctrl_adult_vs_early")

# 10d.7  Separate the partial early analyses from the full early estimate
# The first two fits below remove covariates, holding sample membership fixed.
# Compare p12_all_import with p12 to isolate the effect of length imputation.
age_comparison <- function(estimated, cohort, formula, label) {
  fitted <- fit_expression(estimated, cohort, formula, label)
  genes <- gene_results(results(fitted, contrast = mutant_vs_control), estimated, paste0(label, "_genes"))
  write_matrix(counts(fitted, normalized = TRUE), paste0(label, "_normalized_counts"))
  genes
}
adult_basic <- age_comparison(full_counts, adult, ~condition, "salmon_adult_unadjusted")
early_basic <- age_comparison(early_counts, early, ~condition, "salmon_p12_unadjusted")
early_full <- age_comparison(full_counts, early, ~age + sex + condition, "salmon_p12_all_import_adjusted")
early_full_basic <- age_comparison(full_counts, early, ~condition, "salmon_p12_all_import_unadjusted")

# The original eight-library run used submitted FASTQs only. A later nine-
# library snapshot excluded only the deepest run. Both change power.
early_routes <- subset(sources, stage == "p12")
submitted <- subset(early_routes, route == "public_original_fastq")
largest <- early_routes$accession[which.max(early_routes$read_count)]
original_only <- droplevels(subset(early, accession %in% submitted$accession))
no_largest <- droplevels(subset(early, accession != largest))
stopifnot(identical(as.integer(table(original_only$condition)), c(5L, 3L)),
          identical(as.integer(table(no_largest$condition)), c(5L, 4L)))
partial_cohorts <- list(p12_original_only = original_only, p12_no_largest = no_largest)
partial_results <- list()
for (comparison in names(partial_cohorts)) {
  cohort <- partial_cohorts[[comparison]]
  prefix <- paste0("salmon_", comparison)
  partial_counts <- import_genes(cohort, prefix)
  partial_results[[comparison]] <- list(
    adjusted = age_comparison(partial_counts, cohort, ~age + sex + condition, paste0(prefix, "_adjusted")),
    unadjusted = age_comparison(partial_counts, cohort, ~condition, paste0(prefix, "_unadjusted")))
}
sessionInfo()
