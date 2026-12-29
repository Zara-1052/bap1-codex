# 65_histones/01_runs/section_65b2_mate_sensitivity.R
# Does simply halving counts explain the small number of P12 summit discoveries?
# Unit    One P12 H2AK119ub full interval after blacklist and count filtering.
# Inputs  65b fitted object and raw counts from the full interval pass, with library sizes.
# Outputs 65_histones/01_runs/early_ub/sensitivity/{calls.tsv,first_rows.tsv,model_*.rds}.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65b2_mate_sensitivity.R

suppressPackageStartupMessages({library(DESeq2);library(DiffBind);library(BiocParallel)})
source("shared/precision.R")
folder <- "65_histones/01_runs/early_ub/full"
out <- "65_histones/01_runs/early_ub/sensitivity"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
register(SerialParam())
data.table::setDTthreads(1L)
saved <- readRDS(file.path(folder,"fit.rds"))
peak <- read.delim(file.path(folder,"counts.tsv.gz"))
sizes <- read.delim(file.path(folder,"sizes.tsv"))
M <- as.matrix(peak[sizes$sample])
meta <- data.frame(row.names=sizes$sample,cond=factor(sizes$genotype,levels=c("ctrl","mut")))
stopifnot(identical(colnames(M),as.character(saved$object$class["ID",])),
          identical(sizes$genotype,as.character(saved$object$class["Condition",])))
print(head(M,3))
print(table(meta$cond))

# 1. The first two attempts treated a retrieved peak score as a
# count. That score is already normalized. Compare its first rows
# with raw Reads and keep this branch separate from the analysis.
normalized <- saved$object$binding[,4:ncol(saved$object$binding)]
stopifnot(identical(colnames(normalized),colnames(M)))
print(head(normalized,3))
write_precise(rbind(data.frame(source="raw",head(M,3)),
                    data.frame(source="score",head(normalized,3))),file.path(out,"first_rows.tsv"))

# 2. Reconstruct the published DESeq2 comparison on full-width
# peaks. Divide before rounding. A halved read count cannot
# identify which individual mates actually shared an interval.
# Keep the independent-filter on and off outputs from each fit.
fit_counts <- function(measurement,scale,method,source) {
  divided <- round(measurement/scale)
  dds <- DESeq2::DESeqDataSetFromMatrix(divided,meta,~cond)
  DESeq2::sizeFactors(dds) <- sizes$factor
  if (method=="default") {
    dds <- DESeq2::DESeq(dds,quiet=TRUE)
  } else {
    # DiffBind 3.16 requests a local trend.
    dds <- DESeq2::estimateDispersions(dds,fitType="local",quiet=TRUE)
    dds <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  }
  label <- paste(source,method,scale,sep="_")
  fit <- list(scale=DESeq2::sizeFactors(dds),dispersion=DESeq2::dispersions(dds),
     trend=attr(DESeq2::dispersionFunction(dds),"fitType"),
     design=model.matrix(~cond,meta),observations=dim(divided))
  rows <- list()
  for (screen in c(TRUE,FALSE)) {
    result <- DESeq2::results(dds,contrast=c("cond","mut","ctrl"),independentFiltering=screen)
    d <- as.data.frame(result)
    fit[[if (screen) "filtered" else "all"]] <- d
    hit <- !is.na(d$padj) & d$padj<.05
    rows[[as.character(screen)]] <- data.frame(source,method,trend=fit$trend,scale,screen,
       n=nrow(d),missing=sum(is.na(d$padj)),significant=sum(hit),
       up=sum(hit & d$log2FoldChange>0),down=sum(hit & d$log2FoldChange<0))
  }
  saveRDS(fit,file.path(out,paste0("model_",label,".rds")))
  answer <- do.call(rbind,rows)
  print(answer)
  answer
}
mates <- fit_counts(M,1,"default","Reads")
half <- fit_counts(M,2,"default","Reads")

# 3. Does the gap to DiffBind remain when the fitted dispersion
# trend and Wald procedure are matched? Use the same size factors
# and region order so only that implementation changes.
local <- fit_counts(M,1,"local","Reads")
local_half <- fit_counts(M,2,"local","Reads")

# 4. Recreate the normalization mistake for comparison. The
# first attempt did not retain its design. The second printed
# the alternating control and mutant labels used here.
erroneous <- fit_counts(normalized,1,"default","normalized")
erroneous_half <- fit_counts(normalized,2,"default","normalized")
summary <- rbind(mates,half,local,local_half,erroneous,erroneous_half)
write_precise(summary,file.path(out,"calls.tsv"))
cat("Original DiffBind calls",sum(saved$report$FDR<.05),"\n")
cat("Saved the matched, approximate and double-normalized tests in",out,"\n")
