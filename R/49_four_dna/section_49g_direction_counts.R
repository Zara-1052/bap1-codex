# 49_four_dna/section_49g_direction_counts.R
# Is a positive mean DNA response common among sites or driven by a tail?
# Unit: a site with positive weight in a specific histone arm.
# Inputs: 49b retained DNA and 49c DNA-balanced weights for both halves.
# Output: 49_four_dna/tables/distributions.tsv
# Working directory: research/R
# Rscript 49_four_dna/section_49g_direction_counts.R

suppressPackageStartupMessages(library(dplyr))
source("49_four_dna/paired_profiles.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
analyses <- c("main","genes","sides","remote","body")
data.table::setDTthreads(1L)

# 1. These are observed directions. Give each positive-weight locus
# one count before summarizing the distribution with the fitted mass.
# Values exactly at the 25%, 50% or 75% threshold use the first
# ordered value reaching that cumulative mass.
directions <- function(values,weights) {
  first <- ((values[,13]-values[,9])+(values[,15]-values[,11]))/2
  second <- ((values[,14]-values[,10])+(values[,16]-values[,12]))/2
  adult <- (first+second)/2
  rows <- list()
  for (j in 1:4) {
    mass <- (weights[[1]][,j]+weights[[2]][,j])/2
    i <- which(mass>0)
    z <- adult[i]
    w <- mass[i]/sum(mass[i])
    by_value <- order(z)
    cumulative <- cumsum(w[by_value])
    quantiles <- z[by_value[findInterval(c(.25,.50,.75),cumulative,left.open=TRUE)+1L]]
    # The batch-specific sign uses a fit learned on the other batch.
    held <- (weighted.mean(first>0,weights[[2]][,j])+weighted.mean(second>0,weights[[1]][,j]))/2
    rows[[j]] <- data.frame(arm=four_arms[j],sites=length(adult),nonzero=length(z),
      positive=sum(z>0),negative=sum(z<0),zero=sum(z==0),Q25=quantiles[1],median=quantiles[2],
      Q75=quantiles[3],weighted_positive_pooled=sum(w*(z>0)),weighted_positive_held_batch=held)
  }
  bind_rows(rows)
}

# 2. Compare the same genomic population across all of its regions.
rows <- list()
for (case in analyses) {
  cohort <- read_population(case)
  w <- test_weights(case,"dna",cohort$sites)
  for (band in names(cohort$dna)) for (form in four_labels) {
    values <- cohort$dna[[band]][[form]]
    rows[[length(rows)+1L]] <- data.frame(analysis=case,method="dna",band,form,directions(values,w))
  }
}
distribution <- bind_rows(rows)
stopifnot(all(with(distribution,positive+negative+zero==nonzero)))
print(filter(distribution,analysis=="remote",band=="distant_body",form=="M") %>%
       select(arm,nonzero,positive,negative,median,weighted_positive_held_batch))
write_precise(distribution,file.path(tables,"distributions.tsv"))
cat(nrow(distribution),"arm-specific distributions saved in",tables,"\n")
