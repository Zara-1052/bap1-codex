# 29_chromhmm/section_29ch15_depth_checks.R
# Does the fragment share fall in the bivalent state under alternative masks?
# Unit    one H2AK119ub library, then pooled or within-date genotype effects
# Inputs  29ch14 state counts, unfiltered, Cre-excluded and readable depths
# Outputs date effects for all 24 combinations, matched exclusions and subset sensitivities
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch15_depth_checks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dest <- file.path(out,"fragments")
samples <- fread(file.path(dest,"fragment_counts.tsv"),colClasses=list(character="date"))
samples[,number:=as.integer(sub(".*([1-6])$","\\1",public_name))]
ctrl3 <- "H2AK119ubLateCtrl3"
contrast <- function(value,genotype) log2(mean(value[genotype=="mut"])/mean(value[genotype=="ctrl"]))

# 29ch15.1  Compare pooled and date-specific bivalent fragments ----
# A single numerator bin enters the bivalent fraction once, but
# overlapping windows can give the same midpoint multiple votes.
example <- samples[,.(public_name,date,genotype,S3_seg,S3_win,tot_auto)]
example[,c("in_segments","weighted"):=list(S3_seg/tot_auto,S3_win/tot_auto)]
print(example)
print(example[,.(segment=contrast(in_segments,genotype),window=contrast(weighted,genotype)),by=date])

# 29ch15.2  Keep the two exclusion questions separate ----
# The denominator sensitivity holds the numerator fixed as in the
# original verification. The matched version also removes affected
# midpoints from the numerator. Identical results are not assumed.
grid <- CJ(state=c("S2","S3","S12","S14"),region=c("seg","win"),
           denominator=c("tot_auto","tot_nocre","tot_readable"),sorted=FALSE)
records <- list()
for (i in seq_len(nrow(grid))) {
  q <- grid[i]
  field <- paste(q$state,q$region,sep="_")
  suffix <- switch(q$denominator,tot_auto="",tot_nocre="_nocre",tot_readable="_readable")
  numerator <- samples[[field]]
  masked <- samples[[paste0(field,suffix)]]
  total <- samples[[q$denominator]]
  d <- samples[,.(public_name,genotype,date,number)]
  d[,c("state","region","denominator"):=list(q$state,q$region,q$denominator)]
  d[,c("numerator","matched","total"):=list(numerator,masked,total)]
  d[,c("share","matched_share"):=list(numerator/total,matched/total)]
  records[[i]] <- d
}
measurements <- rbindlist(records)
write_precise(measurements,file.path(dest,"library_shares.tsv"))

# 29ch15.3  Omit control 3 or use only the first four samples per group ----
# Two dates have just one animal per genotype. Keeping every
# within-date sign visible helps distinguish agreement from precision.
summaries <- dates <- list()
for (field in c("share","matched_share")) {
  data <- copy(measurements)
  data[,x:=get(field)]
  pooled <- data[,.(depth_pooled_6v6=contrast(x,genotype),
         depth_4v4=contrast(x[number<=4],genotype[number<=4]),
         depth_no_ctrl3=contrast(x[public_name!=ctrl3],genotype[public_name!=ctrl3])),
         by=.(state,region,denominator)]
  by_date <- data[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
                     estimate=contrast(x,genotype)),by=.(state,region,denominator,date)]
  setorder(by_date,state,region,denominator,date)
  dated <- by_date[,.(depth_dated_mean=mean(estimate),dates_negative=sum(estimate<0),
              dated=paste(sprintf("%s:%+.4f",date,estimate),collapse=";")),by=.(state,region,denominator)]
  summaries[[field]] <- merge(pooled,dated,by=c("state","region","denominator"))
  dates[[field]] <- by_date
}
original <- summaries$share
matched <- summaries$matched_share
print(original[state=="S3"])
print(matched[state=="S3"])
cat("Largest change in pooled estimates after applying the mask to the numerator",
    max(abs(original$depth_pooled_6v6-matched$depth_pooled_6v6)),"\n")
write_precise(original,file.path(dest,"fragment_share_effects.tsv"))
write_precise(matched,file.path(dest,"matched_exclusions.tsv"))
write_precise(rbindlist(dates,idcol="method"),file.path(dest,"fragment_dates.tsv"))
cat("Saved denominator, mask and sample-omission results in",dest,"\n")
