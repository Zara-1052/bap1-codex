# 29_k36_context/section_29kc05_context_effects.R
# Is the relationship of K36 change to H3K27me3 different in the joint P21 context?
# Unit    one weighted arm per library or event, with high minus low K36 evaluated within context
# Inputs  29kc03 pooled weight matrices, 29l5 outcome profiles and 29r18 adult H3K27me3 calls
# Outputs 29_k36_context/tables/ k36_overlap effects, libraries, events and comparison coefficients
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc05_context_effects.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/context_design.R")
source("29_visibility/weighted_events.R")
source("29_methyl/outcomes.R")
out <- context_root
d <- readRDS("29_polycomb/tables/rebalance/d.rds")
weights <- fread(file.path(out,"k36_overlap_weights.tsv.gz"),dec=".")
profiles <- available_profiles(d,"main")
draws <- chromosome_draws(d$chrom)
raw <- fread("29_raw/tables/precision/raw_adult_site_map30.tsv.gz",dec=".")
calls <- raw[match(d$landmark,landmark)]
events <- c("gain","loss","new_site","above","below","untested","uncertain","large_gain")
stopifnot(identical(d$landmark,calls$landmark),sum(calls$new_site)==54L)

# 29kc05.1  Compare the two within-context differences in each library ----
# Use 29mr03's contrasts with the independent P21 status
# replacing H3K27me1. For the first example, take the mean
# log2(CPM + 0.25) in each weighted group before subtraction.
names_here <- c(context_arms,"K_in_rest","K_in_above","above_in_lowerK","above_in_higherK",
     "K_in_above_minus_rest","rest_higherK_minus_above_lowerK","above_higherK_minus_rest_lowerK",
     "K_average","above_average")
translate <- setNames(names_here,rownames(four_comparisons))
labels <- cbind(contrast=names_here,as.data.table(four_comparisons))
setnames(labels,four_arms,context_arms)
print(labels)
write_precise(labels,file.path(out,"comparison_coefficients.tsv"))
w <- as.matrix(weights[definition=="adj_joint" & method=="matched",..context_arms])
adult <- profiles$map30_adult_meanlog
measured <- arm_levels(adult$values,w,d$chrom,draws,adult$scale)
rest <- measured$level[2L,]-measured$level[1L,]
above <- measured$level[4L,]-measured$level[3L,]
print(cbind(adult$meta,rest=rest,above=above,interaction=above-rest))

# 29kc05.2  Retain all H3K27me3 and RNA outcomes ----
# Compare mean logs and ratios of means. Pair the site groups
# before taking the genotype difference, and then the adult
# minus P12 difference for outcomes measured at both ages.
fits <- rates <- list()
series <- split(weights,by=c("definition","method"))
for (i in seq_along(series)) {
  tab <- series[[i]]
  stopifnot(identical(d$landmark,tab$landmark))
  w <- as.matrix(tab[,..context_arms])
  stamp <- tab[1L,.(definition,method)]
  result <- four_outcomes(d,w,profiles,draws,stamp)
  result$effects[,contrast:=unname(translate[contrast])]
  result$samples[,contrast:=unname(translate[contrast])]
  stopifnot(!anyNA(result$effects$contrast),setequal(result$samples$contrast,context_arms))
  fits[[i]] <- result

  # 29kc05.3  Compare acquisition frequencies and event concentration ----
  # The ratio interval requires both weighted rates to be
  # positive in at least 97.5% of chromosome draws.
  for (status in c("rest","above")) {
    pair <- if (status=="rest") w[,2:1] else w[,4:3]
    for (event in events) {
      id <- cbind(stamp,group=status,event=event)
      rates[[length(rates)+1L]] <- weighted_event(d,pair,as.numeric(calls[[event]]),id,draws)$results
    }
  }
}
effects <- rbindlist(lapply(fits,"[[","effects"))
samples <- rbindlist(lapply(fits,"[[","samples"))
probability <- rbindlist(rates)
print(effects[definition=="adj_joint" & method=="matched" & outcome=="adult" &
      mode=="map30" & startsWith(contrast,"K_in_"),.(scale,contrast,estimate,low,high,chr_low,chr_high)])
print(probability[definition=="adj_joint" & method=="matched" & event=="new_site",
      .(group,high_fraction,low_fraction,diff,chr_diff_low,chr_diff_high)])
write_precise(effects,file.path(out,"k36_overlap_effects.tsv"))
write_precise(samples,file.path(out,"k36_overlap_libraries.tsv.gz"))
write_precise(probability,file.path(out,"k36_overlap_events.tsv"))
cat("Saved",nrow(effects),"contrasts and",nrow(probability),"weighted event comparisons in",out,"\n")
