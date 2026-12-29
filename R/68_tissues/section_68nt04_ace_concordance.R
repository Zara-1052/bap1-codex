# 68_tissues/section_68nt04_ace_concordance.R
# Does an oriented H difference recur after exact local sequence adjustment?
# Unit: an ACE versus nanopore effect, correlation or covariance on shared sites.
# Inputs: 68nt03 per-chromosome moments and aligned sample order.
# Outputs: tables/ace_comparison.tsv.gz and ace_correlation.tsv.
# Working directory: research/R
# Rscript 68_tissues/section_68nt04_ace_concordance.R

suppressPackageStartupMessages(library(dplyr))
source("68_tissues/assay_slopes.R")
record <- readRDS(file.path(tissue_tables,"ace_moments.rds"))
index <- record$index
design <- unique(index[c("group","cutoff","method")])
pair_estimates <- correlations <- list()

# 1. Keep all chromosomes and all four age screens paired. An
# all-window analysis uses just one screen with no age grouping.
for (j in seq_len(nrow(design))) {
  row <- design[j,]
  subset <- which(index$group==row$group & index$method==row$method & index$cutoff==row$cutoff)
  screens <- split(subset,index$split[subset])
  stopifnot(identical(names(screens),"00") || identical(names(screens),age_screens))
  groups <- lapply(screens,function(i) {
    stopifnot(identical(index$chrom[i],autosomes))
    compare_assays(record$products[i],row$method)
  })
  sizes <- vapply(screens,function(i) colSums(index[i,c("tiles","dyads")]),c(tiles=0,dyads=0))
  row$tiles_min <- min(sizes[1,])
  row$tiles_max <- max(sizes[1,])
  row$dyads_min <- min(sizes[2,])
  row$dyads_max <- max(sizes[2,])

  # 2. Average screen-specific effects, then estimate jackknife
  # uncertainty over the 19 autosomes. For residual concordance,
  # repeat the calculation after removing the chromosome's covariance.
  summary <- summarize_screens(lapply(groups,"[[","values"))
  estimates <- groups[[1]]$estimates
  labels <- groups[[1]]$correlations
  n <- NROW(estimates)
  if (n) pair_estimates[[j]] <- data.frame(row[rep(1,n),],estimates,
                  summary[seq_len(n),],row.names=NULL)
  if (NROW(labels)) correlations[[j]] <- data.frame(row[rep(1,nrow(labels)),],
                  labels,summary[n+seq_len(nrow(labels)),],row.names=NULL)
}
report <- bind_rows(pair_estimates)
corr <- bind_rows(correlations)
print(report %>% filter(cutoff==5,group=="all",channel=="H",estimand %in% c("common_TM","strong_TM")) %>%
        select(method,sample,estimand,value,lo,hi))
print(filter(corr,cutoff==5,measure=="correlation",a=="mice"))
write_precise(report,file.path(tissue_tables,"ace_comparison.tsv.gz"))
write_precise(corr,file.path(tissue_tables,"ace_correlation.tsv"))
cat("Saved",nrow(report),"estimates and",nrow(corr),"correlation or covariance rows in",tissue_tables,"\n")
