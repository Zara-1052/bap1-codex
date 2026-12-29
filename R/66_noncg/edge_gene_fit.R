# 66_noncg/edge_gene_fit.R
# Fit protected counts with a region- and library-specific log coverage
# offset. The design is an argument so that changing the technical model
# does not accidentally change which genes enter its testing family.
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
source("shared/precision.R")
setDTthreads(1L)
setEdge <- as.character(packageVersion("edgeR"))
setLimma <- as.character(packageVersion("limma"))
cat("edgeR", setEdge, "limma", setLimma, "\n")
print(find.package(c("edgeR","limma","data.table","statmod")))
cat("Quasi-likelihood dispersion defaults in this version\n")
print(formals(edgeR:::glmQLFit.DGEList))
read_design <- function(out) {
    meta <- fread(file.path(out, "deep_meta.tsv"), integer64 = "double")
    meta[, genotype := factor(genotype, levels = c("ctrl","mut"))]
    meta[, sex := factor(sex, levels = c("F","M"))]
    meta[, suffix := factor(suffix, levels = 1:2)]
    meta[, `:=`(pUC_CH = puc19_ch_rate, pUC_CG = puc19_cpg_rate, log_mapped = log(total_mapped))]
    stopifnot(all(table(meta$genotype, meta$sex, meta$suffix) == 1L))
    meta
}
protected_counts <- function(assay, selected, sample_ids) {
    keep <- assay$n_ch_sites >= 100L & assay$total_coverage >= 2500L
    stopifnot(identical(as.logical(selected), as.logical(rowSums(keep) == ncol(keep))))
    m <- assay$meth_reads[selected, , drop = FALSE]
    n <- assay$total_coverage[selected, , drop = FALSE]
    stopifnot(identical(sample_ids, colnames(m)), identical(dimnames(m), dimnames(n)),
              !anyNA(m), !anyNA(n), all(m <= n), min(m) >= 0)
    list(protected = m, available = n, ids = rownames(m))
}
test_genotype <- function(data, design) {
    stopifnot(qr(design)$rank == ncol(design), nrow(design) > ncol(design))
    y <- DGEList(counts = data$protected)
    y$offset <- log(data$available)
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design)
    test <- glmQLFTest(fit, coef = "genotypemut")
    values <- test$table
    stopifnot(identical(rownames(values), data$ids), all(is.finite(values$PValue)),
              all(is.finite(values$logFC)))
    estimates <- data.table(gene_id = data$ids, edger_logFC = values$logFC, edger_logCPM = values$logCPM,
             edger_F = values$F, edger_pval = values$PValue, edger_fdr = p.adjust(values$PValue, method = "BH"))
    list(estimates = estimates, dispersion = y, design = design,
         used = fit$dispersion, df = test$df.total)
}
