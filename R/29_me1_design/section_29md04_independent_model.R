# 29_me1_design/section_29md04_independent_model.R
# Do DESeq2 and edgeR select the same effects when they analyze the same midpoint counts?
# Unit    a count-eligible coding gene or RefSeq union at two normalization and two design choices
# Inputs  29md01 saved counts and 29md02 edgeR log effects
# Outputs 29_me1_design/tables/ me1_*_deseq_genes, summary and scale tables
# From research/R in joint_state run
# Rscript 29_me1_design/section_29md04_independent_model.R

suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(BiocParallel))
library(data.table)
setDTthreads(1L)
register(SerialParam())
source("29_me1_design/collection_models.R")
out <- me1_root
regions <- c("coding","ref_raw")
print(sessionInfo())

# 29md04.1  Hold the measured genes and threshold fixed ----
# A separate DESeq2 fit answers a count-model sensitivity
# question. The historical DiffBind counting step is unknown.
for (region in regions) {
  set.seed(418033L)
  panel <- me1_input(region)
  meta <- as.data.frame(panel$meta)
  meta$group <- factor(meta$condition,levels=c("ctrl","mut"))
  meta$collection <- factor(meta$collection)
  meta$sex <- factor(meta$sex)
  rownames(meta) <- meta$key
  y <- panel$counts
  keep <- rowSums(y)>=15L
  depth <- meta$map30
  stopifnot(identical(colnames(y),meta$key),all(depth>0L))
  prefix <- file.path(out,paste0("me1_",region,"_"))
  edge <- as.data.table(read.delim(paste0(prefix,"estimates.tsv.gz"),check.names=FALSE))
  summary <- estimates <- normalization <- list()

  # 29md04.2  Compare full autosomal depth and median-ratio factors ----
  # Report the standard independent filter and Cook's cutoff.
  # Also test unfiltered P values with a common BH denominator,
  # counting every eligible span including the low-count omissions.
  for (norm in c("depth","median")) for (rule in c("group","main")) {
    design <- if (rule=="group") ~group else ~collection+sex+group
    label <- paste(region,norm,rule,sep="_")
    dds <- DESeqDataSetFromMatrix(y[keep,,drop=FALSE],colData=meta,design=design)
    if (norm=="depth") sizeFactors(dds) <- depth/exp(mean(log(depth))) else
        dds <- estimateSizeFactors(dds,type="ratio")
    scaling <- data.table(model=label,size_factor=sizeFactors(dds))
    scaling[,key:=meta$key]
    normalization[[label]] <- scaling
    dds <- DESeq(dds,parallel=FALSE,quiet=TRUE,minReplicatesForReplace=Inf)
    coefficient <- "group_mut_vs_ctrl"
    stopifnot(coefficient %in% resultsNames(dds))
    standard <- results(dds,name=coefficient,alpha=.05,parallel=FALSE)
    plain <- results(dds,name=coefficient,alpha=.05,cooksCutoff=FALSE,
                     independentFiltering=FALSE,parallel=FALSE)
    stopifnot(identical(rownames(standard),rownames(y)[keep]),all(is.finite(plain$pvalue)))
    cooks <- assays(dds)[["cooks"]]
    stopifnot(identical(dim(cooks),dim(dds)))
    test <- data.table(model=label,id=rownames(standard),baseMean=standard$baseMean,
               lfc=standard$log2FoldChange,se=standard$lfcSE,raw_p=plain$pvalue,
               plain_bh=p.adjust(plain$pvalue,"BH",n=nrow(y)),standard_p=standard$pvalue,
               standard_bh=standard$padj,max_cook=apply(cooks,1L,max))
    estimates[[label]] <- test

    # 29md04.3  Keep the depth-adjusted edgeR comparison unchanged ----
    reference <- edge[model==paste(region,"depth",rule,sep="_")][match(test$id,id)]
    stopifnot(identical(test$id,reference$id))
    selected <- reference$q<.05
    for (adjustment in c("plain_bh","standard_bh")) {
      q <- test[[adjustment]]
      flag <- !is.na(q) & q<.05
      summary[[length(summary)+1L]] <- data.table(model=label,adjustment,n=nrow(y),tested=sum(keep),
            n_q=sum(!is.na(q)),undefined_p=sum(is.na(standard$pvalue)),gain=sum(flag & test$lfc>0),
            loss=sum(flag & test$lfc<0),edge_depth_calls=sum(selected),both=sum(flag & selected),
            both_same=sum(flag & selected & reference$logFC*test$lfc>0),
            edge_pearson=cor(reference$logFC,test$lfc),edge_rank=cor(reference$logFC,test$lfc,method="spearman"),
            median=median(test$lfc),dispersion=median(dispersions(dds)))
    }
    cat(label,"tested",nrow(test),"\n")
  }
  table <- rbindlist(summary)
  print(table[,.(model,adjustment,gain,loss,both,both_same)])
  write_precise(table,paste0(prefix,"deseq_summary.tsv"))
  write_precise(rbindlist(estimates),paste0(prefix,"deseq_genes.tsv.gz"))
  write_precise(rbindlist(normalization),paste0(prefix,"deseq_scales.tsv"))
}
cat("Saved the two DESeq2 adjustment families in",out,"\n")
