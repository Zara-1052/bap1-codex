# 64_atac/accessibility_models.R
# Common contrast used for the two ATAC recounts. The caller supplies
# the matrix, annotated design, size factors, and coefficient convention.
# No gene or interval is removed prior to DESeq2 fitting.
mean_one <- function(x) x/mean(x)
geometric_one <- function(x) x/exp(mean(log(x)))

fit_accessibility <- function(counts,meta,formula,factors,contrast=FALSE) {
  stopifnot(identical(colnames(counts),rownames(meta)),all(factors>0L),!anyNA(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts,meta,formula)
  DESeq2::sizeFactors(dds) <- factors
  dds <- DESeq2::estimateDispersions(dds,fitType="local",quiet=TRUE)
  dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  result <- if (contrast) DESeq2::results(dds,contrast=c("geno","mut","ctrl")) else
                             DESeq2::results(dds,name="genotype_mut_vs_ctrl")
  list(engine="DESeq2",values=as.data.frame(result),factors=DESeq2::sizeFactors(dds),
       dispersion=DESeq2::dispersions(dds),rows=rownames(dds),
       design=model.matrix(formula,data=meta),threshold=S4Vectors::metadata(result)$filterThreshold)
}
# Keep missing adjusted probabilities in each saved result. For the
# original call summaries the missing values counted as not significant.
accessibility_calls <- function(fit,lab) {
  r <- fit$values
  sig <- !is.na(r$padj) & r$padj<.05
  lab_sig <- lab$FDR<.05
  direction <- sign(r$log2FoldChange)
  same <- sig & lab_sig & direction==sign(lab$Fold)
  data.frame(N=nrow(r),sig=sum(sig),up=sum(sig & direction>0),
    down=sum(sig & direction<0),up_share=sum(sig & direction>0)/max(1L,sum(sig)),
    median_lfc=median(r$log2FoldChange,na.rm=TRUE),lab_sig=sum(lab_sig),
    both_sig_same_dir=sum(same),lab_only=sum(lab_sig & !sig),new_only=sum(sig & !lab_sig),
    lab_up_lost=sum(lab_sig & lab$Fold>0 & !sig),lab_down_lost=sum(lab_sig & lab$Fold<0 & !sig))
}
