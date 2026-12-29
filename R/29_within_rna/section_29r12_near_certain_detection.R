# 29_within_rna/section_29r12_near_certain_detection.R
# How can two nearly certain detection probabilities produce an unstable sign?
# Unit    A gene's expected detection difference in percentage points.
# Inputs  29r03 counts, 29r07 depth information, 29r08 detection tests,
#         29r10 refitted weights and 29r11 direction diagnostics.
# Outputs 29_within_rna/tables/expected_directions.tsv and
#         expected_direction_changes.tsv.gz. No new count threshold.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r12_near_certain_detection.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
out <- "29_within_rna/tables"
past <- "29_within_rna/historical"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
rna <- rna_input(profiles$blocks,out)
weights <- readRDS(file.path(past,"sensitivity_weights.rds"))
tests <- fread(file.path(past,"within_rna_distribution.tsv"))
contributions <- fread(file.path(past,"restriction_contributions.tsv.gz"))
unstable <- fread(file.path(out,"count_tie_records.tsv.gz"))[proven_tie==FALSE]
stopifnot(all(grepl("_at_least_",unstable$measure)))

# 29r12.1  Compute the probability of missing the threshold ----
# For observed n >= k, the detection probability is 1 - P(X < k).
# For n < k, detection is impossible. Keep the indicator and the
# lower tail separate so subtracting two ones cannot hide a difference.
log_failure <- function(x,p,k) {
  z <- vapply(seq_along(p),function(j)
      pbinom(k-1L,x[,j],p[j],lower.tail=TRUE,log.p=TRUE),numeric(nrow(x)))
  z[x<k] <- -Inf
  z
}
first <- unstable[1L]
k <- as.integer(sub(".*_","",first$measure))
depth <- if (startsWith(first$measure,"mapped")) rna$validation$mapped else rna$validation$old_assigned
x <- rna$measurements[[first$source]]
ids <- which(rna$blocks$id==first$id & rna$blocks$intron_bp>=10000L)
print(first)
print(cbind(block=rna$blocks$block[ids],log_failure(x,min(depth)/depth,k)[ids,,drop=FALSE]))

# 29r12.2  Contrast failures before restoring their numerical scale ----
# In the problematic comparisons, each contributing block has the same
# number of eligible control and mutant libraries. The unthinned event
# then cancels exactly. Scale the remaining failure terms by their
# largest value in that gene before subtracting. The sign remains
# available even for probabilities too small for a nonzero double.
adjust_expected <- function(x,p,k,arms,d,prior) {
  active <- rowSums(arms)>0
  blocks <- d[active]
  id <- match(blocks$id,prior$id)
  stopifnot(!anyNA(id),identical(unique(blocks$id),prior$id))
  g <- seq_len(nrow(prior))
  indicator <- x[active,,drop=FALSE]>=k
  delta <- rowSums(indicator[,8:14])-rowSums(indicator[,1:7])
  fixed <- tabulate(id[delta!=0],nbins=nrow(prior))==0L
  tails <- log_failure(x[active,,drop=FALSE],p,k)
  maximum <- do.call(pmax,as.data.frame(tails))
  scale <- as.numeric(tapply(maximum,factor(id,levels=g),max))
  scale[!is.finite(scale)] <- 0
  scaled <- exp(tails-scale[id])
  change <- rowSums(scaled[,8:14])-rowSums(scaled[,1:7])
  signed_weight <- arms[active,1L]-arms[active,2L]
  tail_change <- as.numeric(rowsum(signed_weight*change,id,reorder=TRUE))
  magnitude <- (-100/7)*tail_change/prior$mass
  adjusted <- copy(prior)
  adjusted[,constant_count:=fixed]
  adjusted[,direction:=sign(local_difference)]
  adjusted[,log10_absolute_pp:=log10(abs(local_difference))]
  adjusted[fixed,direction:=sign(magnitude[fixed])]
  adjusted[fixed,log10_absolute_pp:=(log(abs(magnitude[fixed]))+scale[fixed])/log(10)]
  adjusted[,corrected_pp:=direction*10^log10_absolute_pp]
  adjusted
}

# 29r12.3  Repeat for the two orientations, both depth rules and all cutoffs ----
# Leave the historical direction when the unthinned count changes in
# any block. Compare all remaining signs, whether or not the native R
# and historical fits had already agreed. Counts of gene directions
# did not enter the weighted library contrasts or intervals.
summaries <- changes <- list()
for (j in which(grepl("_at_least_",tests$measure))) {
  info <- tests[j]
  prior <- contributions[index==j]
  choices <- strsplit(info$measure,"_at_least_",fixed=TRUE)[[1L]]
  k <- as.integer(choices[2L])
  n <- rna$validation[[choices[1L]]]
  w <- weights[[paste(info$driver,info$exclude)]]
  comparison <- adjust_expected(rna$measurements[[info$source]],min(n)/n,k,w,profiles$blocks,prior)
  disputed <- unstable[index==j,id]
  stopifnot(all(disputed %in% comparison[constant_count==TRUE,id]))
  comparison[,native_disagreement:=id %in% disputed]
  comparison[,changed:=direction!=sign(local_difference)]
  tag <- info[,.(driver,exclude,source,measure)]
  summary <- comparison[,.(n=.N,constant_counts=sum(constant_count),changed=sum(changed),
          original_negative=sum(local_difference<0),original_positive=sum(local_difference>0),
          stable_negative=sum(direction<0),stable_positive=sum(direction>0),
          original_negative_mass=sum(mass[local_difference<0]),stable_negative_mass=sum(mass[direction<0]),
          disputed=sum(native_disagreement),largest_pp=max(c(0,abs(corrected_pp[changed | native_disagreement]))))]
  summaries[[length(summaries)+1L]] <- cbind(tag,summary)
  different <- comparison[changed | native_disagreement]
  if (nrow(different)) changes[[length(changes)+1L]] <- cbind(tag,different)
}
all_tests <- rbindlist(summaries)
details <- rbindlist(changes)
print(all_tests[,.(comparisons=.N,genes=sum(n),changes=sum(changed),
                   disputed=sum(disputed),largest_shift=max(largest_pp)),by=source])
write_precise(all_tests,file.path(out,"expected_directions.tsv"))
write_precise(details,file.path(out,"expected_direction_changes.tsv.gz"))
cat("Saved",nrow(details),"gene records for inspecting nearly certain detection in",out,"\n")
