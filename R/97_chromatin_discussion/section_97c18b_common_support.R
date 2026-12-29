# 97_chromatin_discussion/section_97c18b_common_support.R
# Does the interaction survive matching comparable genomic regions?
# Unit    A 25 kb region in one of four extreme rank combinations.
# Inputs  97c18 windows and 34v3, 34x1–2 support, weights and chromosome draws.
# Outputs 97_chromatin_discussion/tables/k36_{support,matched}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c18b_common_support.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

source("97_chromatin_discussion/regional_changes.R")
source_dir <- "34_regional/tables"
windows <- read.delim(file.path(out,"k36_windows.tsv.gz"))
support <- read.delim(file.path(source_dir,"k36_balance_support.tsv"))
weights <- as.data.frame(readRDS(file.path(source_dir,"k36_balance_weights.rds")))
unweighted <- readRDS(file.path(source_dir,"k36_unadjusted_draws.rds"))
weighted <- readRDS(file.path(source_dir,"k36_balance_draws.rds"))
targets <- c("adult_total_response","all_CAC_diff")
steps <- c("sequence","history","changes","extended")
key <- c("chrom","start","arm")

# 1. Before looking at the matched outcomes, check that all four
# groups can share the required covariate distribution. The fuller
# adjustment failed in fifths. Thirds allow more overlap but change
# the study population. Never fill a failed match with a null effect.
attempts <- support %>% filter(mark=="pooled",balance %in% steps) %>%
   mutate(minimum_effective=pmin(ESS_HH,ESS_HL,ESS_LH,ESS_LL),
          maximum_effective=pmax(ESS_HH,ESS_HL,ESS_LH,ESS_LL))
print(select(attempts,n_quantiles,balance,status,minimum_effective,maximum_effective))
write_precise(attempts,file.path(out,"k36_support.tsv"))
extremes <- function(nq) {
  k_bins <- quantile_bins(windows$pooled,nq,FALSE)
  ub_bins <- quantile_bins(windows$ub,nq,FALSE)
  windows %>% mutate(arm=region_arm(k_bins,ub_bins,nq)) %>% filter(!is.na(arm))
}
thirds <- extremes(3)
print(count(thirds,arm))

# 2. Match means of sequence, chromosome, PC1 and baseline H2AK119ub
# first, then include additional baseline variables, shifts, and
# second moments. See 34x1 for the actual variables and optimizer.
# Retain the zero-weight bins. Missing DNA removes a region from
# the denominator only for the specific outcome being examined.
match_groups <- function(nq,step) {
  d <- extremes(nq)
  if (step=="unweighted") return(mutate(d,weight=1))
  w <- filter(weights,mark=="pooled",n_quantiles==nq,balance==step) %>%
    select(chrom,start,arm,weight)
  missing <- anti_join(d,w,by=key)
  if(nrow(missing)) {print(missing[1,]);stop("Missing weight or wrong group")}
  joined <- inner_join(d,w,by=key,relationship="one-to-one")
  stopifnot(nrow(joined)==nrow(w),all(abs(tapply(joined$weight,joined$arm,sum)-1)<1e-10))
  joined
}
example <- match_groups(3,"extended")
print(example %>% group_by(arm) %>% summarise(n=n(),positive=sum(weight>0),
   effective=1/sum(weight^2),weighted_CAC=weighted.mean(all_CAC_diff,weight,na.rm=TRUE)))

# 3. Resample chromosomes keeping the fitted weights fixed.
# 34v3 used 5,000 draws for the unweighted comparison. 34x2
# used 1,500 for the matched estimates. These ranges do not
# describe uncertainty between animals.
runs <- bind_rows(data.frame(n_quantiles=c(5,3),balance="unweighted"),
  filter(attempts,status=="ok") %>% select(n_quantiles,balance))
estimate <- function(nq,step) {
  d <- match_groups(nq,step)
  draws <- if(step=="unweighted") unweighted else weighted
  bind_rows(lapply(targets,function(name) {
    x <- regional_interaction(d,d[[name]],draws,d$weight)
    data.frame(n_quantiles=nq,balance=step,outcome=name,x)
  }))
}
estimates <- bind_rows(Map(estimate,runs$n_quantiles,runs$balance))
print(estimates %>% select(n_quantiles,balance,outcome,difference,chrom_low,chrom_high))
write_precise(estimates,file.path(out,"k36_matched.tsv"))
cat("Saved matching feasibility and interaction estimates in",out,"\n")
