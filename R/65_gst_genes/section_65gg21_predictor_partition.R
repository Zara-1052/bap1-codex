# 65_gst_genes/section_65gg21_predictor_partition.R
# Does balancing the two CG predictors affect the fraction attributed uniquely to chromatin?
# Unit    A tested GST window with the same nine measured predictors across models.
# Inputs  66q6 integrated coverage on canonical mm10 chromosomes.
# Outputs 65_gst_genes/tables/{section62_corrected_predictor_sets.tsv,
#         section62_partitions.tsv,section62_inputs.rds}.
# From research/R run
# Rscript 65_gst_genes/section_65gg21_predictor_partition.R

source("65_gst_genes/gene_inputs.R")
data <- as.data.frame(readRDS(file.path(assay_tables,"legacy_signals.rds")))
chromatin <- paste0(c("k27me3","k27ac","k119ub","atac","k4me3","k36me3","k27me1"),"_lfc")
cg <- c("cg_mc_lfc","cg_hmc_lfc")
keep <- complete.cases(data[c("prior_Fold",cg,chromatin)])
d <- data[keep,c("chr","start","end","prior_Fold",cg,chromatin)]
stopifnot(!anyDuplicated(d[c("chr","start","end")]))
print(table(keep))

# 1. This version uses the direct narrow interval measurements on
# standard chromosomes from 66q6. The laboratory regressions in 66s2
# differ slightly because their pseudocount calculation used more peaks.
terms <- list(legacy_mC_only=cg[1],corrected_both_CG=cg,chromatin_only=chromatin,full=c(cg,chromatin))
y <- d$prior_Fold
fit <- function(name) {
  columns <- terms[[name]]
  x <- cbind(intercept=1,as.matrix(d[columns]))
  model <- lm.fit(x,y)
  stopifnot(ncol(x)==model$rank)
  r2 <- 1-mean(model$residuals^2)/mean((y-mean(y))^2)
  data.frame(model=name,n=length(y),R2=r2,predictors=paste(columns,collapse=","))
}
results <- do.call(rbind,lapply(names(terms),fit))
print(results)
write_precise(results,file.path(gene_out,"section62_corrected_predictor_sets.tsv"))
saveRDS(d,file.path(gene_out,"section62_inputs.rds"))

# 2. In the historical partition, the standalone CG model included
# only 5mCG but the full model also contained 5hmCG. Balance the sets
# while retaining the outcome, genomic population and full model.
values <- setNames(results$R2,results$model)
partition <- function(label) {
  cg <- values[[label]]
  both <- values[["full"]]
  chrom <- values[["chromatin_only"]]
  data.frame(CG_baseline=label,CG_unique=both-chrom,chromatin_unique=both-cg,
             shared=cg+chrom-both,unexplained=1-both)
}
summary <- rbind(partition("legacy_mC_only"),partition("corrected_both_CG"))
stopifnot(all(abs(rowSums(summary[-1])-1)<1e-12))
print(summary)
write_precise(summary,file.path(gene_out,"section62_partitions.tsv"))
cat("Saved four in-sample models and two variance partitions in",gene_out,"\n")
