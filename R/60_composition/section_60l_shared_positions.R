# 60_composition/section_60l_shared_positions.R
# Does the comparison survive when every reference class must cover the same dyads?
# Unit    A CpG observed in each specified class, averaged within matched loci
# Inputs  60d coordinates, 60e pooled counts, 60g target windows
# Outputs 60_composition/shared/<support>.rds with retained weights, cells and panel means
# From research/R in mariner_env run   Rscript 60_composition/section_60l_shared_positions.R

suppressPackageStartupMessages({library(Matrix);library(dplyr)})
source("60_composition/panel_scores.R")
out <- "60_composition/shared"
dir.create(out,showWarnings = FALSE,recursive = TRUE)
reference <- load_grid()
regions <- readRDS("60_composition/tables/target_windows.rds")
assays <- regions$assays[c("atac_gain","atac_loss","frank_Early","frank_Late")]
bins <- regions$bins[c("U1_P1","U1_P5","U5_P1","U5_P5")]
definitions <- list(all12 = cell_types,six = cell_types[1:6],six_half0 = cell_types[1:6],
                    six_half1 = cell_types[1:6],nine = cell_types[1:9])
# Optional one-definition rerun keeps the other selections unchanged.
tags <- strsplit(Sys.getenv("ATLAS_SUPPORT",paste(names(definitions),collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(tags %in% names(definitions)))

# 60l.1  Intersect measured positions across all specified reference classes
# A single read in the pooled class suffices. The separate six-class halves
# test whether this remains true in disjoint preparations. Retain the
# single-precision percentages used for the historical common-site analysis.
shared_positions <- function(names,half) {
  use <- rep(TRUE,length(reference))
  rates <- matrix(0,length(reference),length(names),dimnames = list(NULL,names))
  for (i in seq_along(names)) {
    counts <- get_counts(names[i],half)
    observed <- counts[,"cov"] > 0
    use <- use & observed
    rates[observed,i] <- float32(100*counts[observed,"met"]/counts[observed,"cov"])
    cat(names[i],sum(use),"dyads still shared\n")
  }
  rates[!use, ] <- 0
  list(available = use,rates = rates)
}

# 60l.2  Recompute locus denominators under each intersection
# A core and its paired flanks must each retain at least one dyad.
# This comparison uses the same sites in all classes and needs no
# laboratory calibration of missing reference values.
measure_shared <- function(tag) {
  names <- definitions[[tag]]
  half <- switch(tag,six_half0 = 0L,six_half1 = 1L,NULL)
  common <- shared_positions(names,half)
  panels <- pool_targets(reference,assays,bins,common$available)
  metadata <- bind_rows(lapply(panels,"[[","info"))
  w <- dyad_weights(panels,length(reference))
  levels <- as.matrix(Matrix::crossprod(w,common$rates))
  stopifnot(all(levels > 0 & levels < 100))
  measured <- bind_rows(lapply(names,function(name) {
    data.frame(metadata,support = tag,dyads = sum(common$available),type = name,observed = levels[,name],row.names = NULL)
  }))
  print(filter(measured,type == "Granule",startsWith(panel,"atac_")))
  list(reference = measured,weights = w,shared = common$available)
}
for (tag in tags) {
  result <- measure_shared(tag)
  saveRDS(result,file.path(out,paste0(tag,".rds")))
  cat("Saved",tag,sum(result$shared),"shared dyads and",length(result$weights@x),"panel weights to",out,"\n")
}
