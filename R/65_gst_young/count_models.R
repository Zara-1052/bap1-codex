# 65_gst_young/count_models.R
# Each comparison has a fixed set of libraries. Positive effects are
# mutant minus control. Adjust for sequencing run only where specified.
cohorts <- function(d) {
  adult <- d$stage=="adult"
  early <- d$stage %in% c("P12","P13")
  primary <- adult & d$batch %in% c("250724","250917")
  list(adult14=primary,adult14_run=primary,adult16_run=adult,
       a250917_5v5=adult & d$batch=="250917",a250724_2v2=adult & d$batch=="250724",
       P13_5v5=d$stage=="P13",P12_2v2=d$stage=="P12",young7v7_run=early)
}

# A zero-only row cannot identify a fold change. DiffBind's count
# screen removes those rows before dispersion estimation. Preserve
# the NA adjusted values as well as the source call convention.
lab_wald <- function(x,depth,condition,run=NULL,trend="local") {
  keep <- rowSums(x)>0
  counts <- x[keep,,drop=FALSE]
  meta <- data.frame(row.names=colnames(x),geno=factor(condition,levels=c("ctrl","mut")))
  if (!is.null(run)) meta$run <- factor(run)
  formula <- if (is.null(run)) ~geno else ~run+geno
  design <- model.matrix(formula,meta)
  if (qr(design)$rank<ncol(design)) {print(design);stop("Age design is rank deficient")}
  dds <- DESeq2::DESeqDataSetFromMatrix(counts,meta,formula)
  DESeq2::sizeFactors(dds) <- as.numeric(depth/mean(depth))
  dds <- DESeq2::estimateDispersions(dds,fitType=trend,quiet=TRUE)
  dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  res <- DESeq2::results(dds,name="geno_mut_vs_ctrl")
  fitted <- data.frame(rid=rownames(counts),baseMean=res$baseMean,lfc=res$log2FoldChange,
           stat=res$stat,pvalue=res$pvalue,padj=ifelse(is.na(res$padj),1,res$padj),
           filtered=is.na(res$padj),se=res$lfcSE,dispersion=DESeq2::dispersions(dds))
  list(table=fitted,design=design,keep=keep,size=DESeq2::sizeFactors(dds),
       filter=S4Vectors::metadata(res),trend=trend)
}

# The TMM normalization starts with the column totals over the
# regions, not the full BAM denominators used in the library fit.
# The expression filter depends on these sizes and the design.
region_ql <- function(x,depth,design,norm="lib",coefficients=NULL,contrasts=NULL) {
  stopifnot(identical(colnames(x),rownames(design)),norm %in% c("lib","TMM"))
  if (norm=="lib") {
    y <- edgeR::DGEList(x,lib.size=depth)
  } else {
    y <- edgeR::calcNormFactors(edgeR::DGEList(x),method="TMM")
  }
  use <- edgeR::filterByExpr(y,design=design)
  y <- y[use,,keep.lib.sizes=TRUE]
  y <- edgeR::estimateDisp(y,design)
  model <- edgeR::glmQLFit(y,design,robust=TRUE)
  tests <- list()
  for (nm in names(coefficients)) tests[[nm]] <- edgeR::glmQLFTest(model,coef=coefficients[[nm]])
  for (nm in names(contrasts)) tests[[nm]] <- edgeR::glmQLFTest(model,contrast=contrasts[[nm]])
  results <- lapply(tests,function(test) {
    t <- edgeR::topTags(test,n=Inf,sort.by="none")$table
    data.frame(rid=rownames(t),logFC=t$logFC,logCPM=t$logCPM,F=t$F,pvalue=t$PValue,FDR=t$FDR)
  })
  list(tables=results,common_disp=y$common.dispersion,n_tested=nrow(y),
     prior_df=mean(model$df.prior),design=design,coefficients=coefficients,contrasts=contrasts,
     keep=use,size=y$samples,dispersion=y$tagwise.dispersion,df=model$df.prior)
}
fit_dir <- function(set) file.path(young_tables,"fits",set)
age_fit <- function(set,design,method="DESeq2") {
  readRDS(file.path(fit_dir(set),paste0(design,"_",method,".rds")))
}
