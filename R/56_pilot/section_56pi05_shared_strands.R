# 56_pilot/section_56pi05_shared_strands.R
# If the same strand was observed in both mice, does the difference persist?
# Unit: one mm10 CpG on either or both strands of one control-mutant pair.
# Inputs: 56h paired pilot, WGBS, nanopore and laboratory counts, 45a roster.
# Outputs: 56_pilot/tables/shared_pair*.rds, shared_sites.tsv and saturation_check.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi05_shared_strands.R

source("56_pilot/shared_sides.R")
panel <- paired_panel()
wgbs <- paired_calls("WGBS")
pilot <- paired_calls("pilot")
nano <- paired_calls("nano")
np <- reticulate::import("numpy",convert=FALSE)
seed <- 3113L

# 1. To understand the one-strand estimator, examine a shared plus
# measurement in batch 1. This time we center a *difference* of rates
# on the other batch's genotype difference in the dyad mean.
lab <- other_adults(panel,1)
first <- pilot_pair(pilot,1,lab)
i <- head(which(first$side==1L & panel_mask(panel,"gain","12")))
print(data.frame(chrom=panel$chrom[i],pos=panel$pos[i],first$rates[i,,1],
       other_batch=lab[i,2]-lab[i,1],adjusted=first$adjusted[i],naive=first$naive[i]))
print(table(common_sides=rowSums(first$common>0)))

# 2. A change in the mean alone can move a gap toward zero. Check
# the inversion of the odds on the original PCG64 test distribution.
# The generator supplies only the 20,000 random numbers.
draws <- np$random$default_rng(seed)
p <- array_from_file(draws$uniform(0,1,size=reticulate::tuple(10000L,2L)))
k <- odds_balance(p)
reconstructed <- fixed_gap(k,rowMeans(p))
stopifnot(max(abs(reconstructed-p[,1]+p[,2]))<1e-10)
test <- do.call(rbind,lapply(c(0,.05,.5,.95,1),function(t) {
  h <- fixed_gap(k,rep(t,length(k)))
  error <- if (t>0 && t<1) abs(odds_balance(cbind(t+h/2,t-h/2))-k) else abs(h)
  stopifnot(max(error)<1e-8)
  data.frame(mean=t,draws=length(k),max_error=max(error))
}))
print(test)
write_precise(test,file.path(pilot_folder,"saturation_check.tsv"))

# 3. The He reference requires exact mapping and two strands in all
# four animals. Pool counts at seven weeks only for the smoothed odds.
# A second version uses both nanopore mice, combining technical runs.
n <- wgbs[,,,"n"]
h <- 100*wgbs[,,,"m"]/n
known <- panel$exact & minimum_count(n)>0
common <- known & panel$nano_main
young <- (h[,1,]+h[,2,])/2
old <- (h[,3,]+h[,4,])/2
age_change <- (old[,1]-young[,1])-(old[,2]-young[,2])
weekly <- (wgbs[,1,,"m"]+wgbs[,2,,"m"]+.5)/(n[,1,]+n[,2,]+1)
pore <- (nano$T[,1,]+nano$T[,2,]+.5)/(nano$n[,1,]+nano$n[,2,]+1)
weekly_k <- odds_balance(weekly)
nano_k <- odds_balance(pore)

# 4. Use the same coverage for the pair comparison and the predicted
# effects. Report two placebos that reverse when the age order reverses.
# For the separate transfer tests preserve the exact individual masks.
pair_data <- function(pair) {
  lab <- other_adults(panel,pair)
  sample <- pilot_pair(pilot,pair,lab)
  at_fixed_odds <- function(k) 100*(fixed_gap(k,lab[,2]/100)-fixed_gap(k,lab[,1]/100))
  fixed <- at_fixed_odds(weekly_k)
  fixed_nano <- at_fixed_odds(nano_k)
  placebo <- ifelse(known,2*sample$side*(rowMeans(young)-rowMeans(old)),NA_real_)
  retain <- function(keep,observed,naive,removed,pseudo7,pseudo79,coverage) {
    i <- which(keep)
    effect <- cbind(observed[i],naive[i],removed[i],age_change[i],pseudo7[i],pseudo79[i],
                    fixed[i],fixed_nano[i],coverage[i])
    colnames(effect) <- shared_outcomes
    list(site=i,response=effect,common=common[i])
  }
  measured <- retain(sample$mask$same_observed,sample$adjusted,sample$naive,
                   sample$naive-sample$adjusted,placebo,-placebo,sample$side)
  measured$eligible <- lapply(sample$mask,function(test) test[measured$site])
  # For transferred masks the historical column level_removed holds
  # the estimate centered on the lab mean. pseudo7 and pseudo79 then
  # hold errors using the other age and the lab mean respectively.
  transfer <- list()
  for (age in c("age7","age79")) for (j in 1:2) {
    label <- paste("transfer",age,c("ctrl","mut")[j],sep="_")
    original <- if (age=="age7") young else old
    opposite <- if (age=="age7") old else young
    z <- transfer_coverage(sample$depth[,j,],known,original,opposite,lab)
    transfer[[label]] <- retain(z$keep,z$age,z$middle,z$lab,z$age_error,z$lab_error,z$side)
  }
  list(observed=measured,transfer=transfer)
}
support <- list()
for (pair in 1:2) {
  measurements <- pair_data(pair)
  saveRDS(measurements,file.path(pilot_folder,paste0("shared_pair",pair,".rds")))
  sizes <- c(vapply(measurements$observed$eligible,sum,0L),
             vapply(measurements$transfer,function(z) length(z$site),0L))
  support[[pair]] <- data.frame(pair,mode=names(sizes),sites=unname(sizes))
}
counts <- do.call(rbind,support)
print(counts)
write_precise(counts,file.path(pilot_folder,"shared_sites.tsv"))
cat("Shared calls and transferred masks saved in",pilot_folder,"\n")
