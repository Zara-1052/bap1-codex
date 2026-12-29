# 45_acquisition/section_45c_trajectory_intervals.R
# Does the genotype-by-age difference persist across chromosomes and weight choices?
# Unit: a selected population evaluated on four held-out pool assignments.
# Inputs: 45b trajectory_totals.rds with chromosome sums.
# Outputs: 45_acquisition/tables/trajectory{,_splits}.tsv.gz and trajectory_primary.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45c_trajectory_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
totals <- readRDS(file.path(tables,"trajectory_totals.rds"))
measures <- names(totals)[10:ncol(totals)]
comparisons <- data.frame(first=c("gain20","gain20","loss20","early30","early30"),
                          other=c("loss20","stable","stable","adult30","both30"))
data.table::setDTthreads(2L)

# 1. A single chromosome can contribute more tiles than another. Add
# numerators and counts before division. Inspect the effect of omitting chr1.
example <- filter(totals,panel=="primary",group=="loss20",unit=="tiles",early==1,late==1)
fold <- fold_totals(example,measures,"tiles")
print(fold$mean[1:2,c("screen","total_normal","total_mut_age","total_interaction")])
print(fold$counts[1:2, ])

# 2. Track each assignment, including the actual number of tiles exceeding
# a five-point change. The denominator for stretches counts contiguous runs.
groups <- split(totals,paste(totals$panel,totals$group,totals$unit))
records <- estimates <- headers <- list()
for (key in names(groups)) {
  x <- groups[[key]]
  fields <- x[1,c("panel","group","unit")]
  folds <- split(x,paste(x$early,x$late))
  parts <- lapply(folds,fold_totals,measures=measures,unit=fields$unit)
  for (i in seq_along(parts)) {
    result <- parts[[i]]
    role <- folds[[i]][1,c("early","late")]
    row <- data.frame(fields,role,n_chrom=nrow(folds[[i]]),result$counts[1,,drop=FALSE],
                      result$mean[1,,drop=FALSE],row.names=NULL)
    if (fields$unit=="tiles") {
      events <- c("adult_down5","adult_up5","interaction_down5","interaction_up5")
      for (event in events) {
        n <- result$numerator[1,event]
        stopifnot(n==round(n))
        row[[paste0("n_",event)]] <- n
      }
    }
    records[[length(records)+1L]] <- row
  }
  if (length(parts)!=4) next
  estimates[[key]] <- lapply(parts,"[[","mean")
  counts <- do.call(rbind,lapply(parts,function(x) x$counts[1, ]))
  for (unit in tile_units) {
    fields[[paste0(unit,"_min")]] <- min(counts[,unit])
    fields[[paste0(unit,"_max")]] <- max(counts[,unit])
  }
  headers[[key]] <- fields
}
splits <- bind_rows(records)
write_precise(splits,file.path(tables,"trajectory_splits.tsv.gz"))

# 3. Compare two groups on the same chromosome omissions. The interval
# answers how results vary across genomic locations in the sampled tissue.
observations <- list()
for (key in names(estimates)) {
  h <- headers[[key]]
  h$other <- ""
  observations[[key]] <- data.frame(h,fold_interval(estimates[[key]]),row.names=NULL)
  for (other in comparisons$other[comparisons$first==h$group]) {
    paired <- paste(h$panel,other,h$unit)
    if (!paired %in% names(estimates)) next
    h$other <- other
    gap <- Map("-",estimates[[key]],estimates[[paired]])
    observations[[paste(key,other)]] <- data.frame(h,fold_interval(gap),row.names=NULL)
  }
}
effects <- bind_rows(observations)
main <- effects %>% filter(panel=="primary",unit=="tiles",other=="", group %in% c("all",age_groups),
                          measure %in% c("screen","total_normal","total_mut_age","total_P12","total_adult",
                                         "total_interaction","mc_adult","hmc_adult","adult_down5","adult_up5"))
print(filter(main,measure=="total_interaction"))
write_precise(effects,file.path(tables,"trajectory.tsv.gz"))
write_precise(main,file.path(tables,"trajectory_primary.tsv"))
cat(nrow(effects),"population estimates in",tables,"\n")
