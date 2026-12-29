# 65_histones/02_crossmark/mark_models.R
# Model one ordered count matrix from 65j. The fit retains the
# unrounded coefficients, uncertainty, raw and adjusted probabilities,
# fitted dispersion, design and offsets. Read from the numbered sections.
suppressPackageStartupMessages({library(DESeq2); library(edgeR)})
source("shared/precision.R")
data.table::setDTthreads(1L)

# Select one denominator and require exact agreement in sample order.
reference_sizes <- function(x,reference) {
  chosen <- x$offsets[x$offsets$reference==reference,]
  stopifnot(identical(colnames(x$y),chosen$sample),all(chosen$effective>0))
  chosen
}

# DESeq2 Wald contrast for mutant versus control. The independent
# reviewer used a geometric mean and the named genotype coefficient.
# Its earlier run disabled filtering. Keep that control separate.
wald_result <- function(x,reference,formula,review=FALSE,filter=TRUE) {
  z <- reference_sizes(x,reference)
  denominator <- if (review) exp(mean(log(z$effective))) else mean(z$effective)
  factors <- z$effective/denominator
  counts <- x$y
  if (review) rownames(counts) <- NULL
  model <- DESeqDataSetFromMatrix(counts,x$design,formula)
  sizeFactors(model) <- factors
  model <- estimateDispersions(model,fitType="local",quiet=TRUE)
  model <- nbinomWaldTest(model,quiet=TRUE)
  if (review) {
    test <- results(model,name="genotype_mut_vs_ctrl",independentFiltering=filter)
  } else {
    test <- results(model,contrast=c("genotype","mut","ctrl"))
  }
  # This is a descriptive ratio of genotype means after scaling.
  # It does not condition on date even when the Wald contrast does.
  mut <- x$design$genotype=="mut"
  normalized <- DESeq2::counts(model,normalized=TRUE)
  ratio <- log2((rowMeans(normalized[,mut])+.5)/(rowMeans(normalized[,!mut])+.5))
  list(engine="DESeq2",values=as.data.frame(test),design=model.matrix(formula,x$design),
       size=sizeFactors(model),dispersion=dispersions(model),
       threshold=S4Vectors::metadata(test)$filterThreshold,
       reference=reference,offset=z$norm_offset_vs_full[1],ratio=ratio)
}

# edgeR negative binomial GLM with a quasi-likelihood F test.
# TMM normalization factors remain separate from the library sizes.
ql_result <- function(x,reference,formula) {
  z <- reference_sizes(x,reference)
  matrix <- model.matrix(formula,x$design)
  lib <- DGEList(x$y,lib.size=z$size,norm.factors=z$factor)
  lib <- estimateDisp(lib,matrix)
  fit <- glmQLFit(lib,matrix,robust=TRUE)
  test <- glmQLFTest(fit,coef="genotypemut")
  values <- topTags(test,n=Inf,sort.by="none")$table
  list(engine="edgeR",values=values,design=matrix,size=test$samples,
       dispersion=test$dispersion,reference=reference,offset=z$norm_offset_vs_full[1])
}

# Failed or independently filtered tests contribute no call. Keep their
# original NA flags in the raw fit. The historical reports set q to 1
# when computing labels. The multiple-testing family is one whole panel.
calls <- function(fit) {
  d <- fit$values
  if (fit$engine=="DESeq2") {
    fold <- d$log2FoldChange
    q <- d$padj
  } else {
    fold <- d$logFC
    q <- d$FDR
  }
  q[is.na(q)] <- 1
  data.frame(logFC=fold,FDR=q,up=q<.05 & fold>0,down=q<.05 & fold<0)
}

summarize_panel <- function(x,fit,arm) {
  result <- calls(fit)
  lab <- x$lab
  stopifnot(nrow(lab)==nrow(result))
  data.frame(coordinate=x$coordinate,variant=x$quality,analysis=x$panel$analysis,
     claim=x$panel$claim,arm,n_tested=nrow(result),
     up=sum(result$up),down=sum(result$down),
     up_over_down=sum(result$up)/max(1,sum(result$down)),
     median_logFC=median(result$logFC),frac_logFC_pos=mean(result$logFC>0),
     norm_offset_vs_full=fit$offset,lab_up=sum(lab$up),lab_down=sum(lab$down),
     lab_up_recovered=sum(lab$up & result$up),lab_down_recovered=sum(lab$down & result$down),
     lab_sig_sign_flipped=sum(lab$significant & sign(result$logFC)!=sign(lab$Fold)),
     spearman_vs_lab_dConc=cor(result$logFC,lab$dConc,method="spearman"))
}
