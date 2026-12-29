# From research/R in cleave run   Rscript verification/rna/check_10f_precision.R
# Reproduce the four in-memory DESeq2 vs archived text residuals. File-to-file
# comparisons alone cannot recover the residual below the TSV rounding grid.
suppressPackageStartupMessages({library(DESeq2); library(tximport)})
source("verification/rna/check_table.R")
input <- "10_rna/tables"
original <- "../investigations/rna/tables"
quant <- "/data2/codex/work/retained/rna/public_salmon"
m <- read.delim(file.path(input,"public_rnaseq_biology.tsv"))
m$condition <- factor(m$condition, levels = c("ctrl","mut"))
m$sex <- factor(m$sex)
m$age <- factor(m$age_days)
m$stratum <- interaction(m$age,m$sex,m$birth_date,m$collection_date,drop = TRUE)
rownames(m) <- m$accession
tx <- read.delim(file.path(input,"gencode_vM10_transcript_gene.tsv"))
files <- setNames(file.path(quant,m$accession,"quant.sf"),m$accession)
options(readr.num_threads = 1)
gene_import <- tximport(files,type = "salmon",tx2gene = tx[c("transcript_id","gene_id")],
                        countsFromAbundance = "no")
for (quantity in c(counts = "estimated_gene_fragments",length = "gene_effective_lengths")) {
  x <- if (quantity == "estimated_gene_fragments") gene_import$counts else gene_import$length
  y <- read.delim(file.path(original,paste0("salmon_all_",quantity,".tsv")),row.names = 1)
  stopifnot(identical(dimnames(x), dimnames(y)))
  err <- max(abs(x-as.matrix(y)))
  cat(quantity,err,"\n")
  stopifnot(err < 1e-6)
}
residuals <- list()
for (stage in c("early","adult")) for (model in c("adjusted","unadjusted")) {
  group <- droplevels(m[m$stage == if (stage == "early") "p12" else "adult", ])
  subset <- gene_import
  for (field in c("counts","abundance","length")) {
    subset[[field]] <- gene_import[[field]][,group$accession,drop = FALSE]
  }
  formula <- if (model == "unadjusted") ~condition else if (stage == "early") ~age + sex + condition else ~stratum + condition
  input_fit <- DESeqDataSetFromTximport(subset,group,formula)
  fit <- DESeq(input_fit[rowSums(counts(input_fit)) >= 10, ],quiet = TRUE)
  current <- as.data.frame(results(fit,contrast = c("condition","mut","ctrl")))
  tag <- if (stage == "early") "p12_all_import" else "adult"
  previous <- read.delim(file.path(original,paste0("salmon_",tag,"_",model,"_genes.tsv")))
  stopifnot(setequal(previous$gene_id[previous$in_model],rownames(current)))
  previous <- previous[match(rownames(current),previous$gene_id), ]
  fields <- c("baseMean","log2FoldChange","pvalue","padj")
  errors <- vapply(fields,function(field) {
    stopifnot(identical(is.na(current[[field]]), is.na(previous[[field]])))
    max(abs(current[[field]] - previous[[field]]),na.rm = TRUE)
  },numeric(1))
  residuals[[length(residuals)+1L]] <- data.frame(model,stage,field = fields,max_difference = errors)
}
file <- "verification/rna/full_refit.tsv"
write.table(do.call(rbind,residuals),file,sep = "\t",quote = FALSE,row.names = FALSE)
checks <- compare_sheet(file,"../reviews/final/rna/full_refit.tsv","full_refit",atol = 1e-14,rtol = 1e-12)
write_checks(checks,"verification/rna/10f_precision.tsv")
