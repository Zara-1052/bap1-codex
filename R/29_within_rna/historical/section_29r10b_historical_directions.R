# 29_within_rna/historical/section_29r10b_historical_directions.R
# Historical only. Which individual gene directions depend on binary rounding?
# Unit    Each eligible gene and assay definition in the two measurement panels.
# Inputs  29c15 profiles, 29r03 counts, 29r04 draws, 29r07 depth ratios,
#         29r10a independently rebuilt historical weights.
# Outputs 29_within_rna/historical/ gene differences, full effects and sample contrasts.
# From research/R in mariner_env run
# Rscript 29_within_rna/historical/section_29r10b_historical_directions.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
source("29_within_rna/detection_probabilities.R")
out <- "29_within_rna/historical"
tables <- "29_within_rna/tables"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- profiles$blocks
rna <- rna_input(d,tables)
draws <- as.matrix(fread(file.path(tables,"chromosome_draws.tsv.gz")))
weights <- readRDS(file.path(out,"primary_weights.rds"))
restricted <- readRDS(file.path(out,"sensitivity_weights.rds"))
depth <- fread(file.path(tables,"within_rna_leakage.tsv"))
binomial <- reticulate::import("scipy.stats",convert=FALSE)$binom
np <- reticulate::import("numpy",convert=FALSE)

# 29r10b.1  Use the original binomial upper-tail arithmetic ----
# For k required detections this is 100 × P(X > k-1) at the same
# observed count and retention probability as in 29r07. A result
# rounded to exactly 100 cannot distinguish two nearly certain events.
original_tail <- function(counts,retained,minimum) {
  value <- array_from_file(binomial$sf(as.integer(minimum-1L),counts,np$array(as.numeric(retained))))
  stopifnot(identical(dim(value),dim(counts)))
  dimnames(value) <- dimnames(counts)
  100*value
}
# Keep the original binary division, avoiding a second text handoff.
depth[,opposite_fraction:=colSums(rna$measurements$opposite)/
                              colSums(rna$measurements$sense+rna$measurements$opposite)]
depth[,mapped_fraction:=min(mapped)/mapped]
depth[,old_assigned_fraction:=min(old_assigned)/old_assigned]
metrics <- detection_metrics(rna,depth,original_tail)
saveRDS(metrics,file.path(out,"detection_inputs.rds"))

# 29r10b.2  Rerun the primary panel with the unrounded arm weights ----
# Individual signs use strict comparisons with zero in this historical
# version, including tiny residuals. 29r11 examines their interpretation.
primary <- primary_samples <- primary_genes <- selected <- list()
for (driver in c("k36","me1")) {
  panels <- assay_panels(profiles,rna,driver)
  for (limit in c(5000L,10000L,15000L)) {
    w <- weights[[paste(driver,limit)]]
    group <- gene_terms(d,w)
    for (tag in names(panels)) for (definition in names(panels[[tag]]$data)) {
      stamp <- data.table(driver=driver,minimum_bp=limit,source=tag,measure=definition)
      signal <- panels[[tag]]$data[[definition]]
      test <- position_effect(signal,if (definition=="ratio") "ratio" else "difference",
                              w,group,panels[[tag]]$sample,draws)
      entry <- test$effects
      if (tag %in% rna_labels) {
        zeros <- rowMeans(crossprod(w,1*(rna$measurements[[tag]]==0)))
        entry[,zero_upper:=zeros[1L]]
        entry[,zero_lower:=zeros[2L]]
        if (limit==10000L && definition=="meanlog")
          selected[[length(selected)+1L]] <- cbind(test$genes,stamp)
      }
      primary[[length(primary)+1L]] <- cbind(stamp,entry)
      primary_samples[[length(primary_samples)+1L]] <- cbind(test$samples,stamp)
      primary_genes[[length(primary_genes)+1L]] <- test$genes[,.(id,local_difference,mass)]
    }
  }
}
write_precise(rbindlist(primary,fill=TRUE),file.path(out,"within_rna_effects.tsv"))
write_precise(rbindlist(primary_samples),file.path(out,"within_rna_samples.tsv.gz"))
write_precise(rbindlist(selected),file.path(out,"within_rna_genes.tsv.gz"))
write_precise(rbindlist(primary_genes,idcol="index"),file.path(out,"gene_contributions.tsv.gz"))

# 29r10b.3  Repeat each exclusion using the original probability function ----
additional <- records <- contributions <- list()
for (set in names(restricted)) {
  labels <- strsplit(set," ",fixed=TRUE)[[1L]]
  w <- restricted[[set]]
  group <- gene_terms(d,w)
  for (strand in names(metrics)) for (label in names(metrics[[strand]])) {
    stamp <- data.table(driver=labels[1L],exclude=labels[2L],source=strand,measure=label)
    y <- metrics[[strand]][[label]]
    result <- position_effect(y,"difference",w,group,rna$samples,draws)
    values <- rowMeans(crossprod(w,y))
    additional[[length(additional)+1L]] <- cbind(stamp,result$effects,
                                 upper_mean=values[1L],lower_mean=values[2L])
    records[[length(records)+1L]] <- cbind(result$samples,stamp)
    contributions[[length(contributions)+1L]] <- result$genes[,.(id,local_difference,mass)]
  }
}
write_precise(rbindlist(additional),file.path(out,"within_rna_distribution.tsv"))
write_precise(rbindlist(records),file.path(out,"within_rna_restriction_samples.tsv.gz"))
write_precise(rbindlist(contributions,idcol="index"),file.path(out,"restriction_contributions.tsv.gz"))
cat("Saved",length(primary),"primary and",length(additional),"sensitivity estimates in",out,"\n")
