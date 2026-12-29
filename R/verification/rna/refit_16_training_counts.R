# From research/R in mariner_env run   Rscript verification/rna/refit_16_training_counts.R
# Did the 400-row artificial example exercise both treatment tests?
# Unit    A simulated gene in each of 12 artificial columns
# Inputs  Archived count matrix and membership in verification/rna/inputs/16_synthetic
# Outputs verification/rna/16_synthetic/ tables and edgeR fit
# This exercise checks the interface of the original fit_public.R. It has no biological interpretation.

suppressPackageStartupMessages(library(edgeR))
inputs <- "verification/rna/inputs/16_synthetic"
out <- "verification/rna/16_synthetic"
dir.create(out,showWarnings = FALSE)
members <- read.delim(file.path(inputs,"public_contrast_membership.tsv"))
measurements <- read.delim(file.path(inputs,"star_counts_primary.tsv.gz"),row.names = 1L,
                           check.names = FALSE)
stopifnot(all(members$contrast == "synthetic"),!anyDuplicated(members$run_accession),
          identical(members$run_accession,names(measurements)),!anyNA(measurements))
counts <- as.matrix(measurements)
print(counts[1:3, c(1,2,7,8)])

# 1. Treat each of the twelve columns as a separate library. As in 16k,
# recompute the library size after filtering. Keep the assignment explicit.
members$condition <- factor(members$condition,levels = c("control","perturbed"))
design <- model.matrix(~ condition,data = members)
print(design)
unfiltered <- DGEList(counts = counts,group = members$condition)
retain <- filterByExpr(unfiltered,design = design)
y <- unfiltered[retain,,keep.lib.sizes = FALSE]
y <- calcNormFactors(y,method = "TMM")
y <- estimateDisp(y,design,robust = TRUE)
print(table(retain))

# 2. Estimate each gene in the perturbed-minus-control direction with
# the same design and dispersions. Recalculate BH by test family.
term <- match("conditionperturbed",colnames(design))
fit_lrt <- glmFit(y,design)
fit_ql <- glmQLFit(y,design,robust = TRUE)
lrt <- topTags(glmLRT(fit_lrt,coef = term),n = Inf,sort.by = "none")$table
ql <- topTags(glmQLFTest(fit_ql,coef = term),n = Inf,sort.by = "none")$table
stopifnot(identical(rownames(lrt),rownames(ql)),identical(rownames(lrt),rownames(counts)[retain]))
expression <- cpm(y,normalized.lib.sizes = TRUE)
log_cpm <- cpm(y,normalized.lib.sizes = TRUE,log = TRUE,prior.count = 2)
control <- members$condition == "control"
effects <- data.frame(gene_id = rownames(lrt),lrt[c("logFC","logCPM","LR","PValue","FDR")],
  QL_logFC = ql$logFC,QL_F = ql$F,QL_PValue = ql$PValue,QL_FDR = ql$FDR,
  control_CPM = rowMeans(expression[,control]),perturbed_CPM = rowMeans(expression[,!control]),
  mean_logCPM_difference = rowMeans(log_cpm[,!control])-rowMeans(log_cpm[,control]),
  n_control = sum(control),n_perturbed = sum(!control))
members$raw_assigned_fragments <- colSums(counts)
members$filtered_assigned_fragments <- y$samples$lib.size
members$norm_factor <- y$samples$norm.factors
print(table(LRT = effects$FDR < .01,QL = effects$QL_FDR < .01))
readr::write_tsv(effects,file.path(out,"synthetic_effects.tsv.gz"))
readr::write_tsv(members,file.path(out,"synthetic_normalization.tsv"))
readr::write_tsv(data.frame(gene_id = rownames(log_cpm),log_cpm),file.path(out,"synthetic_logCPM.tsv.gz"))
saveRDS(list(dge = y,design = design,fit_lrt = fit_lrt,fit_ql = fit_ql),
        file.path(out,"synthetic_fit.rds"))
cat("Saved the artificial model and tables in",out,"\n")
