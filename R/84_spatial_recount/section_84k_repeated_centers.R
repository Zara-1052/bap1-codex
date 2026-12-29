# 84_spatial_recount/section_84k_repeated_centers.R
# How often does the same element contribute under a different label?
# Unit: one selected center across rotations, and one contrast per fitted model.
# Inputs: 82d main weights, 83f pre-calibration counts, 84b and 84g–j summaries.
# Outputs: 84_spatial_recount/tables/{repeated_centers.tsv.gz,group_support.tsv,
#          refit_vs_recount.tsv,refit_support.tsv,residual_support.tsv}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84k_repeated_centers.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
weights <- four_groups()
map <- read_panel_map()
recount <- read.delim(file.path(audit_tables,"recount.tsv"))
changes <- read.delim(file.path(audit_tables,"refit_differences.tsv"))
arms <- read.delim(file.path(audit_tables,"refits.tsv.gz"))
pairs <- read.delim(file.path(audit_tables,"residual_fits.tsv"))
unweighted <- read.delim("83_local_chemistry/tables/counts.tsv")
held <- read.delim(file.path(audit_tables,"holdout_by_rotation.tsv"))

# 1. A label can recur on the same interval or switch between
# selections. Neither repeat is a new DNA measurement.
centers <- weights %>% group_by(row) %>% summarise(assignments=n(),groups=n_distinct(group),
          labels=paste(sort(unique(group)),collapse=","),.groups="drop") %>%
   left_join(select(map,row,chrom,center),by="row",relationship="one-to-one")
summary <- weights %>% group_by(group) %>% summarise(entries=n(),unique_rows=n_distinct(row),.groups="drop")
print(count(centers,groups))
print(summary)
changed <- centers$row[which.max(centers$groups)]
print(filter(weights,row==changed,fold==0L))
write_precise(centers,file.path(audit_tables,"repeated_centers.tsv.gz"))
write_precise(summary,file.path(audit_tables,"group_support.tsv"))

# 2. Compare two legitimate estimates from the R chapters. One uses
# the original L-BFGS-B weights. The other fits the same balance
# problem with Newton's method. Keep the difference before printing.
active <- filter(changes,variant=="original")
selected <- filter(recount,design=="main",comparison %in% active$contrast)
fields <- list()
for (age in c("adult","P12","CAC")) for (zone_id in c("core","mid","outer")) {
  key <- if (age=="CAC") age else paste0(age,"_T")
  d <- filter(selected,zone==zone_id,outcome==key)
  stopifnot(!anyDuplicated(d$comparison),setequal(d$comparison,active$contrast))
  refit <- active[[paste(zone_id,age,sep="_")]]
  observed <- d$effect[match(active$contrast,d$comparison)]
  fields[[paste(age,zone_id)]] <- data.frame(contrast=active$contrast,stage=age,zone=zone_id,
                                              refitted=refit,observed,gap=refit-observed)
}
differences <- bind_rows(fields)
print(differences[which.max(abs(differences$gap)), ])
write_precise(differences,file.path(audit_tables,"refit_vs_recount.tsv"))

# 3. Identify the smallest effective arm and largest residual gap.
# Contrast the range across withheld collections with the counts
# that require no calibration in chapter 83.
support <- arms %>% group_by(variant) %>% summarise(ess=min(ess),largest=max(largest),.groups="drop")
limits <- pairs %>% group_by(contrast,step) %>% summarise(min_ess=min(min_ess),largest=max(largest),
                                                    max_gap=max(max_gap),.groups="drop")
print(support)
print(limits)
print(unweighted %>% filter(arm=="pre",group=="KR") %>%
         select(screen,n,cross,reverse,joint,joint_reverse,both,both_reverse))
print(held %>% filter(contrast %in% c("U_vs_neither","both_vs_A")) %>% group_by(contrast) %>%
  summarise(across(c(mid_ac,mid_ub,core_adult,mid_adult,outer_adult),list(low=min,high=max))))
write_precise(support,file.path(audit_tables,"refit_support.tsv"))
write_precise(limits,file.path(audit_tables,"residual_support.tsv"))
cat(nrow(centers),"distinct centers and",nrow(differences),"solver comparisons in",audit_tables,"\n")
