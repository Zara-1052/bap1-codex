# 59_masking/section_59l_exposure_bins.R
# Can unequal H2AK119ub distributions explain a difference at equal mean change?
# Unit: one retained tile in one joint bin of control signal and change.
# Inputs: 59j individual window weights, DNA and H2AK119ub measurements.
# Outputs: 59_masking/tables/checked_{support,curves,estimates}.tsv.gz,
# checked_bins.rds and checked_omissions.rds
# Working directory: research/R
# Rscript 59_masking/section_59l_exposure_bins.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/bin_overlap.R")
studies <- c("ub_6","ub_3")
widths <- data.frame(adjustment=c("coarse","narrow","fine"),
                    bin_logc=c(.5,.25,.1),bin_logFC=c(.2,.1,.05))
windows <- rematched_sites("ub_6")

# 1. Inspect one assignment, showing both the bins kept and those
# lost. The change and control level both use log2(CPM + 0.25).
one <- windows %>% filter(scenario=="read_only",early==1,adult==1,test_sex=="F")
narrow <- common_mass(one,"lab",widths$bin_logc[2],widths$bin_logFC[2])
reweighted <- cbind(select(one,site,arm,weight,lab_logc,lab_logFC),narrow)
print(head(reweighted))
print(reweighted %>% group_by(arm) %>%
        summarise(before=n(),retained=sum(adjusted>0),mass=sum(adjusted)))
print(head(filter(reweighted,adjusted==0)))

# 2. Restrict the joint bin analysis to the raw-only screen. With two
# maps, neutralize any remaining imbalance on the full reference.
# Original weights in every other screen provide a direct check of 59j.
scores <- list()
for (study in studies) {
  z <- rematched_sites(study)
  for (screen in unique(z$scenario)) {
    x <- z[z$scenario==screen, ]
    variants <- data.frame(adjustment="original",axis="lab",bin_logc=0,bin_logFC=0)
    if (screen=="read_only") {
      map <- if (study=="ub_6") "lab" else "full"
      variants <- bind_rows(variants,mutate(widths,axis=map))
    }
    for (i in seq_len(nrow(variants))) {
      setting <- data.frame(tag=study,scenario=screen,variants[i, ],row.names=NULL)
      key <- paste(study,screen,setting$adjustment)
      scores[[key]] <- bin_comparison(x,setting)
    }
  }
}

# 3. The contrast is KR minus Ac within an assignment, then averaged
# over assignments. Look at the loss of matched mass together with
# the effect and the residual difference in held control chemistry.
collect <- function(field) bind_rows(lapply(scores,"[[",field))
support <- collect("support")
estimates <- collect("estimates")
print(support %>% filter(scenario=="read_only") %>% group_by(tag,adjustment) %>%
        summarise(mass=min(mass),min_effective=min(ess),.groups="drop"))
print(estimates %>% filter(scenario=="read_only",arm=="difference",
              term %in% c("total_adult","total_adult_ctrl","hmc_adult_ctrl")) %>%
        select(tag,adjustment,term,value,low,high) %>% as.data.frame())
for (name in c("support","curves","estimates"))
  write_precise(collect(name),file.path(mask_tables,paste0("checked_",name,".tsv.gz")))
for (name in c("bins","omissions"))
  saveRDS(collect(name),file.path(mask_tables,paste0("checked_",name,".rds")))
cat(nrow(estimates),"estimates and",nrow(support),"group summaries in",mask_tables,"\n")
