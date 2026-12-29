# 65_gst_exposure/section_65ge14_read_matched_windows.R
# Does the total modification contrast persist at sites with measured H2AK119ub gains?
# Unit    A positive-weight window per training assignment, then one group mean per assignment.
# Inputs  59j read-based ubiquitin matching, both six- and three-pair designs.
# Outputs 65_gst_exposure/tables/{exposure_means,exposure_intervals,exposure_omissions}.tsv.
# From research/R run
# Rscript 65_gst_exposure/section_65ge14_read_matched_windows.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_exposure/local_inputs.R")
source("65_gst_exposure/opportunity.R")
source_folder <- "59_masking/tables"
groups <- c("early","adult","test_sex","arm")
sets <- c(6,3)

# 1. Keep the split-specific positive weights and the measured H2AK119ub
# gain selection from 59j. The two groups are KR (H3K4me3 and RING1B gains)
# and Ac (H3K27ac loss). These windows are distinct from local GST genes.
windows <- function(pairs) {
  d <- readRDS(file.path(source_folder,paste0("rematch_ub_",pairs,"_windows.rds")))
  x <- filter(d,scenario=="read_only")
  stopifnot(all(x$lab_pos),all(x$weight>0),
            !anyDuplicated(x[c("early","adult","test_sex","site")]))
  x
}
x <- windows(6)
first <- x %>% filter(early==1,adult==1,test_sex=="F") %>%
   select(site,chrom,start,arm,weight,total_adult,lab_logFC)
print(head(first))
example <- first %>% group_by(arm) %>% summarise(n=n(),mass=sum(weight),
        amount=sum(weight*total_adult)/mass,exposure=sum(weight*lab_logFC)/mass)
print(example)

# 2. Omissions remove weight unevenly. Restore unit mass within each
# arm of each training assignment, then give all eight assignments the
# same weight. Their data overlap, so they are not eight experiments.
average <- function(d,pairs,omit) {
  one <- d %>% filter(chrom!=omit) %>% group_by(across(all_of(groups))) %>%
       summarise(n=n(),mass=sum(weight),amount=sum(weight*total_adult)/mass,
                 exposure=sum(weight*lab_logFC)/mass,.groups="drop") %>%
       mutate(pairs=pairs,omitted=omit)
  stopifnot(nrow(one)==16L,all(one$mass>0),all(table(one$arm)==8L))
  if (omit=="none") stopifnot(max(abs(one$mass-1))<1e-10)
  mean_if <- function(field,arm) mean(one[[field]][one$arm==arm])
  means <- data.frame(pairs,omitted=omit,KR=mean_if("amount","KR"),Ac=mean_if("amount","Ac"),
         KR_exposure=mean_if("exposure","KR"),Ac_exposure=mean_if("exposure","Ac"))
  means$difference <- means$KR-means$Ac
  list(means=means,assignment=one)
}
records <- samples <- list()
for (pairs in sets) {
   d <- windows(pairs)
   work <- lapply(c("none",autosomes),function(omit) average(d,pairs,omit))
   records[[as.character(pairs)]] <- bind_rows(lapply(work,"[[","means"))
   samples[[as.character(pairs)]] <- bind_rows(lapply(work,"[[","assignment"))
}
same <- filter(samples[["6"]],early==1,adult==1,test_sex=="F",omitted=="none")
stopifnot(identical(example$arm,same$arm),all(example$amount==same$amount),
          all(example$exposure==same$exposure))
deletions <- bind_rows(records)
effects <- bind_rows(lapply(records,function(d) {
  full <- d[1,]
  margin <- omit_width(d$difference[-1])
  full$lo <- full$difference-margin
  full$hi <- full$difference+margin
  full
}))
print(effects)
write_precise(bind_rows(samples),file.path(local_tables,"exposure_means.tsv"))
write_precise(deletions,file.path(local_tables,"exposure_omissions.tsv"))
write_precise(effects,file.path(local_tables,"exposure_intervals.tsv"))
cat("Saved both read-based comparisons and their 19 autosome deletions in",local_tables,"\n")
