# 65_gst_young/section_65gy20b_early_refit.R
# Do the original early counts and depths reproduce every reported value?
# Unit    Each tested P12 or P13 interval, including the non-autosomal rows.
# Inputs  65gy20 raw peak counts and sample identities, 65ga02 measured depths.
# Outputs 65_gst_young/tables/ release_{p12,p13}.rds and early_calls.tsv.
# From research/R in R_env run
# Rscript 65_gst_young/section_65gy20b_early_refit.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
metadata <- read_gst("object_libraries.tsv",young_tables)
summary <- list()

# 1. Preserve the laboratory sample order. Use BAM-derived depth,
# ignoring the saved model and posterior values. All tested peaks
# must include at least one raw count in at least one library.
for (age in c("p12","p13")) {
  data <- read_gst(paste0("object_",age,".rds"),young_tables)
  x <- data$raw
  d <- metadata[metadata$stage==age,]
  stopifnot(identical(colnames(x),d$id),identical(rownames(data$metadata),d$id),all(rowSums(x)>0))
  rownames(x) <- as.character(seq_len(nrow(x)))
  sf <- d$measured/mean(d$measured)
  design <- model.matrix(~Condition,data$metadata)
  print(data.frame(d[c("id","group","measured")],sf))
  print(design)

  # 2. Estimate dispersions, test the contrast and shrink the
  # displayed coefficient. The posterior mean cannot by itself
  # establish that an early genotype difference is exactly zero.
  dds <- DESeqDataSetFromMatrix(x,data$metadata,~Condition)
  sizeFactors(dds) <- sf
  dds <- estimateDispersions(dds,fitType="local",quiet=TRUE)
  dds <- nbinomWaldTest(dds,quiet=TRUE)
  contrast <- c("Condition","mut","ctrl")
  wald <- results(dds,contrast=contrast)
  set.seed(20261219L)
  posterior <- lfcShrink(dds,contrast=contrast,res=wald,type="ashr")

  # 3. The concentration is logged after averaging normalized
  # counts. Floor negative log values at zero. Set unavailable
  # p and q values to 1 only in the exported version.
  normalized <- sweep(x,2,sf,"/")
  concentration <- function(y) pmax(log2(rowMeans(y)),0)
  report <- data.frame(data$interval,width=data$interval$end-data$interval$start+1L,strand="*",
     Conc=concentration(normalized),Conc_mut=concentration(normalized[,d$group=="mut"]),
     Conc_ctrl=concentration(normalized[,d$group=="ctrl"]),Fold=posterior$log2FoldChange,
     p.value=ifelse(is.na(wald$pvalue),1,wald$pvalue),FDR=ifelse(is.na(wald$padj),1,wald$padj))
  report <- report[order(report$FDR,report$p.value),]
  summary[[age]] <- data.frame(stage=age,n=nrow(report),calls=sum(report$FDR<.05),
    calls_10=sum(report$FDR<.1),minimum_q=min(report$FDR),
    missing_q=sum(is.na(wald$padj)),missing_p=sum(is.na(wald$pvalue)))
  print(summary[[age]])
  print(head(report,2))
  saveRDS(list(report=report,design=design,exposure=sf,dispersion=dispersions(dds),
       wald=as.data.frame(wald),posterior=as.data.frame(posterior)),
       file.path(young_tables,paste0("release_",age,".rds")))
  rm(dds,wald,posterior,normalized)
  invisible(gc())
}
write_precise(do.call(rbind,summary),file.path(young_tables,"early_calls.tsv"))
cat("Saved complete P12 and P13 reports in",young_tables,"\n")
