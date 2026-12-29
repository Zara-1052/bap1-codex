# 59_cerebellar_dnmt/section_59dn03_sampling_adjustment.R
# What part of a single-strand slope could come from unequal coverage?
# Unit: one measured library or a same-side or same-window comparison.
# Inputs: 59dn02 contribution matrices, one per chromosome and selection.
# Outputs: 59_cerebellar_dnmt/tables/support.tsv.gz, fitting_limits.tsv,
# sparse_effects.rds and historical/first_effects.rds.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn03_sampling_adjustment.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/sparse_coefficients.R")
all_data <- setNames(lapply(autosomes,read_products_dnmt),autosomes)
history <- "59_cerebellar_dnmt/historical"
dir.create(history,showWarnings=FALSE)

# 1. Inspect observed and reference-centered slopes for one sparse
# library. Two different values of the global change are possible.
# Here use the mean difference from the normal profile at precisely
# the measured sides. The shifted adjustment was a later diagnostic.
observations <- function(name,i) lapply(all_data,function(d) d[[name]]$estimates[[i]])
index <- all_data[[1]][["He flox1"]]$labels
j <- with(index,which(group=="gain" & screen=="11"))
example <- combine_dnmt(observations("He flox1",j))
estimate <- sparse_coefficients(example,"He")
print(example$counts[1:3,])
print(head(data.frame(estimate$values[c("T","placed_T","T_minus_reference","A","A_sampling","A_centered","A21_centered")])))

# 2. For each design require at least 30 units after every omission
# for a mean and 100 dyads for regression. The minimum for an oriented
# subset applies after imposing its own sequence thresholds.
labels <- support <- limits <- current <- initial <- list()
for (name in names(all_data[[1]])) {
  ids <- all_data[[1]][[name]]$labels
  stopifnot(all(vapply(all_data,function(data) identical(data[[name]]$labels,ids),TRUE)))
  for (i in seq_len(nrow(ids))) {
    meta <- ids[i,]
    data <- combine_dnmt(observations(name,i))
    result <- sparse_coefficients(data,meta$mode)
    old <- if (meta$mode %in% c(adjusted_rules,"same_strand"))
        sparse_coefficients(data,meta$mode,FALSE) else result
    j <- length(labels)+1L
    labels[[j]] <- meta
    support[[j]] <- data.frame(meta,as.data.frame(result$support),row.names=NULL)
    limits[[j]] <- data.frame(meta,min_dyads=min(data$counts[,"dyads"]),min_windows=min(data$counts[,"windows"]),
         min_aligned=min(data$signed$aligned[,"count"]),min_opposed=min(data$signed$opposed[,"count"]),
         direct_mean="T" %in% names(result$values),fit="A" %in% names(result$values))
    current[[j]] <- result$values
    initial[[j]] <- old$values
  }
}
sizes <- bind_rows(support)
minima <- bind_rows(limits)
print(filter(minima,group=="gain",mode=="paired"))
write_precise(sizes,file.path(dnmt_tables,"support.tsv.gz"))
write_precise(minima,file.path(dnmt_tables,"fitting_limits.tsv"))
saveRDS(list(labels=bind_rows(labels),values=current),file.path(dnmt_tables,"sparse_effects.rds"))
saveRDS(list(labels=bind_rows(labels),values=initial),file.path(history,"first_effects.rds"))
cat(nrow(sizes),"screen-level supports in",dnmt_tables,"\n")
