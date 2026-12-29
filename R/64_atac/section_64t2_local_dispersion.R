# 64_atac/section_64t2_local_dispersion.R
# At which step does a common size multiplier alter the number of discoveries?
# Unit    A full autosomal peak with a fixed vector of twelve proper-pair counts.
# Inputs  64d Q15 counts and 64g date-dependent denominator.
# Outputs 64_atac/changes/{dispersion_steps.tsv.gz,dispersion_differences.tsv,contrast_steps.tsv}.
# From research/R in R_env run   Rscript 64_atac/section_64t2_local_dispersion.R

suppressPackageStartupMessages(library(DESeq2))
source("shared/precision.R")
source("64_atac/accessibility_models.R")
out <- "64_atac/changes"
path <- "64_atac/tables"
counts <- read.delim(file.path(path,"counts_fullpeak_q15.tsv.gz"))
sizes <- read.delim(file.path(path,"libsizes.tsv"))
samples <- read.delim(file.path(path,"libraries.tsv"))
data.table::setDTthreads(1L)

# 1. Hold the date-dependent raw vector and every count fixed.
# Both sets of factors give exactly the same library ratios up
# to floating point precision. Therefore a normalized mean changes
# by a common multiplier, not a different factor per peak.
M <- as.matrix(counts[samples$library])
metadata <- data.frame(row.names=samples$library,genotype=factor(samples$genotype,levels=c("ctrl","mut")))
raw <- ifelse(samples$date==250310,sizes$reads_q15_all,sizes$reads_q15_proper_all)/2
stopifnot(identical(samples$library,sizes$library))
sf <- list(geometric=geometric_one(raw),arithmetic=mean_one(raw))
ratio <- sf$geometric/sf$arithmetic
print(range(ratio))
stopifnot(diff(range(ratio))<1e-12)

# 2. Extract the gene-wise dispersion estimate, local mean-dispersion
# trend, shrunken estimate and final dispersion as separate columns.
# DESeq2 uses the word gene for every feature, here an ATAC peak.
dispersion <- function(factors) {
  dataset <- DESeq2::DESeqDataSetFromMatrix(M,metadata,~genotype)
  DESeq2::sizeFactors(dataset) <- factors
  DESeq2::estimateDispersions(dataset,fitType="local",quiet=TRUE)
}
a <- dispersion(sf$geometric)
b <- dispersion(sf$arithmetic)
extract_steps <- function(dds) {
  d <- as.data.frame(S4Vectors::mcols(dds))
  d[c("baseMean","dispGeneEst","dispFit","dispMAP","dispersion","dispOutlier")]
}
first <- extract_steps(a)
second <- extract_steps(b)
write_precise(data.frame(rid=counts$rid,
                setNames(first,paste0("geometric_",names(first))),
                setNames(second,paste0("arithmetic_",names(second)))),
              file.path(out,"dispersion_steps.tsv.gz"))
# Remove the known mean multiplier only for the mean comparison.
second$baseMean <- second$baseMean/ratio[1]
trace <- lapply(names(first),function(field) {
  x <- first[[field]]
  y <- second[[field]]
  diff <- abs(x-y)
  valid <- is.finite(diff)
  changed <- valid & diff>1e-9*(1+abs(x))
  data.frame(step=field,finite=sum(valid),missing_changed=sum(xor(is.na(x),is.na(y))),
     changed=sum(changed),maximum=max(diff[valid]),peak=counts$rid[which.max(diff)])
})
trace <- do.call(rbind,trace)
print(trace)
write_precise(trace,file.path(out,"dispersion_differences.tsv"))

# 3. A third fit uses the new factors but reuses the exact final
# dispersions of the first. This diagnostic isolates the effect
# of refitting dispersion from reparameterizing the Wald test.
fixed <- b
DESeq2::dispersions(fixed) <- DESeq2::dispersions(a)
test <- function(dds) {
  fit <- DESeq2::nbinomWaldTest(dds,quiet=TRUE)
  x <- DESeq2::results(fit,name="genotype_mut_vs_ctrl")
  as.data.frame(x)
}
estimates <- list(geometric=test(a),arithmetic=test(b),fixed_dispersion=test(fixed))
called <- function(x) !is.na(x$padj) & x$padj<.05
original <- called(estimates$geometric)
stats <- do.call(rbind,lapply(names(estimates),function(name) {
  x <- estimates[[name]]
  s <- called(x)
  data.frame(model=name,significant=sum(s),gained=sum(s & !original),lost=sum(!s & original),
     positive=sum(s & x$log2FoldChange>0),
     max_lfc_difference=max(abs(x$log2FoldChange-estimates$geometric$log2FoldChange),na.rm=TRUE),
     max_p_difference=max(abs(x$pvalue-estimates$geometric$pvalue),na.rm=TRUE))
}))
print(stats)
saveRDS(estimates,file.path(out,"contrast_steps.rds"))
write_precise(stats,file.path(out,"contrast_steps.tsv"))
cat("Saved the local dispersion and fixed-dispersion diagnostic in",out,"\n")
