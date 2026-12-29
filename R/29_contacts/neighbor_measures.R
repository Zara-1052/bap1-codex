# 29_contacts/neighbor_measures.R
# Read the left and right neighborhood signal for one focal chromosome.
# Inputs were measured only at clean bins. Retain gaps on the grid.
source("29_contacts/neighbor_directions.R")
neighbor_marks <- c("A0_diff","A1_diff","A0_wt","A1_wt","P_wt","P_diff","Kdiff")
focal <- readRDS(file.path(neighbor_directory,"neighbor_focal.rds"))
regional <- readRDS(file.path(neighbor_directory,"neighbor_25kb.rds"))
directions <- readRDS(file.path(neighbor_directory,"neighbor_choices.rds"))
grid <- fread(file.path(neighbor_directory,"neighbor_grid.tsv"))
neighbor_values <- function(chromosome,bin) {
  n <- grid[chrom==chromosome,bins]
  index <- neighbor_indices(bin,n)
  region <- regional[chrom==chromosome]
  levels <- lapply(neighbor_marks,function(signal) {
    value <- rep(NA_real_,n)
    value[region$start%/%25000L+1L] <- region[[signal]]
    list(left=matrix(value[index$left],nrow=length(bin)),
         right=matrix(value[index$right],nrow=length(bin)))
  })
  setNames(levels,neighbor_marks)
}
