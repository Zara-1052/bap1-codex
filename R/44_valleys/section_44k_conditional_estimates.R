# 44_valleys/section_44k_conditional_estimates.R
# Does adjustment leave the deficit in each of the four held-out comparisons?
# Unit: a matched population and outcome with four control assignments.
# Inputs: 44j support, split-level contrasts and chromosome refits.
# Output: 44_valleys/tables/conditional.tsv.gz
# Working directory: research/R
# Rscript 44_valleys/section_44k_conditional_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "44_valleys/tables"
read_input <- function(tag) data.table::fread(file.path(tables,paste0("conditional_",tag,".tsv.gz")),
                                           na.strings="NA",data.table=FALSE)
support <- read_input("support")
measured <- read_input("observations")
refits <- read_input("omissions")
keys <- c("panel","subset","cut","model")
ok <- c("balanced","unweighted")

# 1. Distinguish an estimate with little overlap from a stable one.
# The same summit can appear in more than one split. Average the four
# estimates directly, keeping their range visible.
quality <- support %>% group_by(across(all_of(keys))) %>%
  summarise(n=n(),ess1=min(ess1),ess0=min(ess0),
            max_error=if (all(is.na(error))) NA_real_ else max(error,na.rm=TRUE),
            weak=sum(!status %in% ok),.groups="drop")
means <- measured %>% group_by(across(all_of(c(keys,"measure")))) %>%
  summarise(splits=n(),n1_min=min(n1),n1_max=max(n1),n0_min=min(n0),n0_max=max(n0),
            high=mean(high),low=mean(low),delta=mean(difference),smallest=min(difference),
            largest=max(difference),.groups="drop")
stopifnot(all(quality$n==4L),all(means$splits==4L))
print(filter(measured,cut==30,subset=="early_only",measure=="core_total_adult",model=="DNA"))

# 2. Average within each omitted chromosome, then form the jackknife.
# Intervals are available only for early-only sites at the 30% cutoff.
long <- tidyr::pivot_longer(refits,cols=core_total_normal:last_col(),values_drop_na=TRUE,
                            names_to="measure",values_to="change")
per_chr <- long %>% group_by(across(all_of(c(keys,"measure","chrom")))) %>%
  summarise(splits=n(),delta=mean(change),flagged=sum(!status %in% ok),.groups="drop")
widths <- per_chr %>% group_by(across(all_of(c(keys,"measure")))) %>%
  summarise(autosomes=n(),width=qt(.975,18)*sqrt(18/19*sum((delta-mean(delta))^2)),
            flagged_omit=sum(flagged),.groups="drop")
stopifnot(all(per_chr$splits==4L),all(widths$autosomes==19L))
combined <- means %>% inner_join(quality,by=keys,relationship="many-to-one") %>%
  left_join(widths,by=c(keys,"measure"),relationship="one-to-one") %>%
  mutate(lo=delta-width,hi=delta+width,flagged_omit=coalesce(flagged_omit,0L)) %>%
  select(-splits,-width,-n,-autosomes)
print(combined %>% filter(cut==30,subset=="early_only",measure=="core_total_adult") %>%
        select(model,n1_min,n0_min,high,low,delta,lo,hi,weak,flagged_omit))
write_precise(combined,file.path(tables,"conditional.tsv.gz"))
cat(nrow(combined),"paired estimates saved in",tables,"\n")
