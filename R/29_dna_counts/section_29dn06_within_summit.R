# 29_dna_counts/section_29dn06_within_summit.R
# Does the higher H3K36me2 side gain more 5mCG and less 5hmCG than its partner?
# Unit    one ordered pair of flanks, measured in 16 DNA pools across age and batch
# Inputs  29dn03 measurements, 29dn04 paired support and fixed 29s orientations
# Outputs pooled outcomes and library, age, batch and chromosome intervals for each flank policy
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn06_within_summit.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_dna_counts/weighted_outcomes.R")
support <- fread(file.path(out,"support.tsv"))[region!="center"]
kept <- readRDS(file.path(out,"retained_weights.rds"))
positions <- readRDS(file.path(out,"fixed_side_weights.rds"))$rows
samples <- fread(file.path(out,"pools.tsv"))
ids <- samples$sample_id
stopifnot(identical(ids,dna_roster$sample_id))
example_label <- "equal/complete/outer/10"

# 29dn06.1  Trace the outer flank contrast before changing filters ----
# For each summit, multiply the left and right signals by the masses
# for calling that side high. Exchange those two masses to calculate
# the low-side counterpart in the same animal. A tie cancels.
equal <- readRDS(file.path(out,"regional/equal.rds"))
choice <- kept[[example_label]]
w <- choice$w
pairs <- positions$outer[choice$keep]
left <- sample_signal(equal[pairs$left],ids)$hmc
right <- sample_signal(equal[pairs$right],ids)$hmc
stopifnot(identical(pairs$landmark,rownames(w)),all(is.finite(left+right)))
upper <- left*w[,1L]+right*w[,2L]
lower <- left*w[,2L]+right*w[,1L]
example <- data.table(pairs,left_mass=w[,1L],right_mass=w[,2L],
     left_hmc=left[,ids[9L]],right_hmc=right[,ids[9L]],first_adult_hmc_pp=100*(upper[,9L]-lower[,9L]))
print(head(example))
write_precise(example,file.path(out,"outer_contributions.tsv.gz"))
print(data.table(sample=ids,upper=100*colSums(upper),lower=100*colSums(lower),
        high_minus_low=100*colSums(upper-lower)))

# 29dn06.2  Resample whole chromosomes with the two sides together ----
# The genomic draw has a single denominator, the total mass of the
# retained pairs. Differences in library and chromosome intervals
# measure different sources of uncertainty. Save observed chromosomes
# for each comparison, then reuse the draws for all outcome channels.
draws <- mappings <- list()
for (i in seq_len(nrow(support))) {
  item <- support[i]
  use <- kept[[item$label]]$keep
  chromosome <- positions[[item$region]]$chrom[use]
  id <- paste(sort(unique(chromosome),method="radix"),collapse=",")
  if (is.null(draws[[id]])) draws[[id]] <- chromosome_panel(chromosome)$weights
  mappings[[i]] <- data.table(label=item$label,draw_key=id,chromosomes=ncol(draws[[id]]),draws=nrow(draws[[id]]))
}
keys <- rbindlist(mappings)
write_precise(keys,file.path(out,"flank_draw_keys.tsv"))
saveRDS(draws,file.path(out,"flank_chromosomes.rds"))

# 29dn06.3  Contrast mutant and control pools within sex and batch ----
# Equal-CpG and pooled-read numerators come from the same library
# and fixed site assignment. A support change affects both the sites
# that contribute and their normalized weights.
pool_estimates <- sample_estimates <- list()
for (policy in policies) {
  d <- readRDS(file.path(out,"regional",paste0(policy,".rds")))
  all_values <- sample_signal(d,ids)
  for (i in which(support$mode==policy)) {
    row <- support[i]
    selected <- kept[[row$label]]
    pair <- positions[[row$region]][selected$keep]
    weight <- selected$w
    stopifnot(identical(rownames(weight),pair$landmark),
        identical(pair$landmark,d$landmark[pair$left]),identical(pair$landmark,d$landmark[pair$right]))
    counts <- draws[[keys$draw_key[i]]]
    resample <- function(x) chromosome_totals(x,pair$chrom,counts)
    total <- as.vector(resample(rowSums(weight)))
    stopifnot(min(total)>0)
    for (mark in names(all_values)) {
      measurement <- all_values[[mark]]
      contrast <- oriented_pair(weight,measurement[pair$left,],measurement[pair$right,])
      sampled <- resample(contrast$upper-contrast$lower)/total
      result <- pool_contrasts(colSums(contrast$upper),colSums(contrast$lower),sampled,mark)
      key <- paste(row$label,mark)
      pool_estimates[[key]] <- cbind(row,result$effects)
      sample_estimates[[key]] <- cbind(row,result$samples)
      if (row$label==example_label && mark=="hmc")
        saveRDS(sampled*100,file.path(out,"outer_hmc_draws_pp.rds"))
    }
  }
  cat(policy,"flank assignments measured\n")
}
effects <- rbindlist(pool_estimates)
values <- rbindlist(sample_estimates)
print(effects[label==example_label & cohort=="adult",
      .(base,units,n,upper_change,lower_change,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"flank_effects.tsv.gz"))
write_precise(values,file.path(out,"flank_samples.tsv.gz"))
cat("Saved within-summit estimates and pool means in",out,"\n")
