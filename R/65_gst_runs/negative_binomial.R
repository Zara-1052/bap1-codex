# 65_gst_runs/negative_binomial.R
# Fit a matrix of regional counts using the supplied exposures. Preserve
# each q family, model matrix and excluded p values. The default two-step
# fit follows the low-memory DiffBind Wald path. The independent verifier
# used DESeq() with its own treatment of outlying counts.
gst_wald <- function(counts,metadata,formula,comparison,size_factor,
                     driver="wald",independent=TRUE,trend="local") {
  stopifnot(identical(colnames(counts),rownames(metadata)),all(is.finite(size_factor)),
            all(size_factor>0),length(size_factor)==ncol(counts),all(counts>=0))
  design <- model.matrix(formula,metadata)
  if (qr(design)$rank!=ncol(design)) {print(design);stop("Non-estimable contrast")}
  dds <- DESeq2::DESeqDataSetFromMatrix(counts,metadata,formula)
  DESeq2::sizeFactors(dds) <- as.numeric(size_factor)
  if (driver=="wald") {
    dds <- DESeq2::estimateDispersions(dds,fitType=trend,quiet=TRUE)
    dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  } else {
    stopifnot(driver=="DESeq")
    dds <- DESeq2::DESeq(dds,fitType=trend,quiet=TRUE)
  }
  result <- DESeq2::results(dds,contrast=comparison,independentFiltering=independent)
  values <- as.data.frame(result)
  rownames(values) <- NULL
  values$dispersion <- DESeq2::dispersions(dds)
  values$call <- ifelse(!is.na(values$padj) & values$padj<threshold,sign(values$log2FoldChange),0L)
  list(counts=values,design=design,comparison=comparison,samples=metadata,
       factors=setNames(size_factor,rownames(metadata)),filter=S4Vectors::metadata(result),
       method=driver,trend=trend,independent=independent)
}
