# 68_tissues/section_68nt10_endpoint_bands.R
# Which end states have enough windows to compare within one age label?
# Unit: one ten-point endpoint band within a tissue, trajectory and site comparison.
# Inputs: 68nt08 five-point products.
# Outputs: tables/endpoint_bins.tsv.gz with an explicit too_sparse flag.
# Working directory: research/R
# Rscript 68_tissues/section_68nt10_endpoint_bands.R

suppressPackageStartupMessages(library(dplyr))
source("68_tissues/endpoint_effects.R")
input <- readRDS(file.path(tissue_tables,"endpoint_moments.rds"))
index <- input$index
minimum <- 50L
records <- list()

# 1. Merge adjacent five-point bands and repeat for every omission.
# This table asks about an individual trajectory, without matching
# its support to a second trajectory.
for (tissue in c("cortex","cerebellum")) for (arm in endpoint_arms) {
  sets <- lapply(age_screens,function(key) {
    i <- which(index$tissue==tissue & index$split==key)
    stopifnot(identical(index$chrom[i],autosomes))
    x <- lapply(input$values[i],combine_bands,arm=arm,width=10L)
    total <- Reduce("+",x)
    c(list(total),lapply(x,function(z) total-z))
  })
  for (band in 1:10) {
    blocks <- lapply(sets,function(s) do.call(rbind,lapply(s,function(x) x[band,])))
    support <- sapply(blocks,function(x) x[,1])
    # 2. Every screen and chromosome omission must retain at least
    # fifty windows. Sparse groups remain in the support table.
    for (kind in c("dyad","strand")) {
      info <- data.frame(tissue,arm,kind,lower=10L*(band-1L),n_min=min(support[1,]),n_max=max(support[1,]))
      if (min(support)<minimum) {
        records[[length(records)+1L]] <- data.frame(info,metric="too_sparse")
      } else {
        fits <- lapply(blocks,fit_rows,kind=kind)
        # Both designs display identical age-state fields in this
        # descriptive table. They refer to the whole tile in each row.
        records[[length(records)+1L]] <- data.frame(info[rep(1,19),],metric=colnames(fits[[1]]),
                           summarize_screens(fits),row.names=NULL)
      }
    }
  }
}
results <- bind_rows(records)
print(filter(results,metric=="too_sparse"))
write_precise(results,file.path(tissue_tables,"endpoint_bins.tsv.gz"))
cat("Saved",nrow(results),"endpoint records in",tissue_tables,"\n")
