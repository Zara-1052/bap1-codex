# 29_methyl/section_29mr03_readouts_by_age.R
# When age-specific selection is reversed, do H3K27me3 and RNA distinguish the same groups?
# Unit    one genotype contrast within a library panel, with genomic resampling by whole chromosome
# Inputs  29mr01 and 29mr02 pooled weights, 29l5 response matrices and 29r18 calls
# Outputs 29_methyl/tables/ methyl_groups effects, library values, event frequencies and contrast definitions
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr03_readouts_by_age.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
d <- readRDS("29_polycomb/tables/rebalance/d.rds")
profiles <- available_profiles(d,"main")
calls <- fread("29_raw/tables/precision/raw_adult_site_map30.tsv.gz",dec=".")
events <- c("new_site","gain","loss","large_gain","large_loss")
rules <- c("median","zero")
draws <- chromosome_draws(d$chrom)
saveRDS(draws,file.path(out,"chromosome_draws.rds"))
write_precise(cbind(contrast=rownames(four_comparisons),as.data.table(four_comparisons)),
              file.path(out,"comparisons.tsv"))

# 29mr03.1  Work from the individual adult libraries ----
# Weight log2(CPM + 0.25) within the four groups. Subtract
# lower-both from higher-both in each library, then compare
# mutant and control. The same operation on raw CPM gives
# a different, density-weighted estimate after taking logs.
weights <- fread(file.path(out,"methyl_groups_median_weights.tsv.gz"),dec=".")
w <- arm_weights(weights[method=="baseline" & nomination=="combined"],d$landmark)
example <- profiles$map30_adult_meanlog
levels <- arm_levels(example$values,w,d$chrom,draws,example$scale)
contrast <- levels$level[4L,]-levels$level[1L,]
print(cbind(example$meta,lower=levels$level[1L,],higher=levels$level[4L,],contrast=contrast))
computed <- arm_contrast(levels,four_comparisons["high_both_minus_low_both",])
stopifnot(max(abs(contrast-computed$value))<1e-12)
print(reference_fit(contrast,example$meta,computed$boot)$row)

# 29mr03.2  Compute both metric definitions and the age interaction ----
# A difference of differences varies K within M, then compares
# those two effects. The age interaction also subtracts the P12
# genotype contrast from its adult counterpart.
for (rule in rules) {
  prefix <- file.path(out,paste0("methyl_groups_",rule,"_"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"),dec=".")
  labels <- unique(weights[,.(method,nomination)])[order(method,nomination)]
  results <- list()
  for (i in seq_len(nrow(labels))) {
    part <- weights[labels[i],on=c("method","nomination")]
    w <- arm_weights(part,d$landmark)
    results[[i]] <- four_outcomes(d,w,profiles,draws,labels[i])
  }
  effects <- rbindlist(lapply(results,"[[","effects"))
  samples <- rbindlist(lapply(results,"[[","samples"))
  print(effects[method=="baseline" & nomination=="combined" & outcome=="adult" &
                mode=="map30" & contrast %in% primary_comparisons,.(contrast,scale,estimate,low,high)])
  write_precise(effects,paste0(prefix,"effects.tsv"))
  write_precise(samples,paste0(prefix,"samples.tsv.gz"))

  # 29mr03.3  Distinguish a count in one split from a pooled rate ----
  # A pooled site can have positive weight in several arms.
  # Report raw counts on its positive support separately.
  raw <- calls[match(d$landmark,landmark)]
  stopifnot(identical(raw$new_site,d$relative_new),sum(raw$new_site)==54L)
  y <- as.matrix(raw[,..events])*1
  first <- fread(paste0(prefix,"first_assignment.tsv.gz"),dec=".")
  frequencies <- list()
  for (age in c("P63","P78")) {
    illustration <- first[assignment==age]
    stopifnot(identical(illustration$landmark,d$landmark))
    sets <- list(illustration=1*outer(illustration$group,0:3,"=="))
    sets$illustration <- sweep(sets$illustration,2L,colSums(sets$illustration),"/")
    base <- weights[method=="baseline" & nomination==age]
    if (nrow(base)) sets$balanced <- arm_weights(base,d$landmark)
    for (choice in names(sets)) {
      a <- sets[[choice]]
      result <- arm_levels(y,a,d$chrom,draws,"frequency")
      for (j in 1:4) {
        use <- a[,j]>0
        ci <- apply(result$boot[[j]],2L,probability_limits)
        frequencies[[length(frequencies)+1L]] <- data.table(assignment=age,method=choice,
          group=four_arms[j],event=events,n_positive=sum(use),raw_events=colSums(y[use,]),
          weighted_rate=result$level[j,],chr_lo=ci[1L,],chr_hi=ci[2L,])
      }
    }
  }
  write_precise(rbindlist(frequencies),paste0(prefix,"events.tsv"))
  cat(rule,nrow(effects),"estimates saved in",out,"\n")
}
