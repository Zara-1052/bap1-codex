# 83_local_chemistry/section_83e_both_sexes.R
# Which central and surrounding changes recur in both held adult sexes?
# Unit: one assigned interval from the first P12 and adult screen.
# Inputs: 83d assigned windows and 81d DNA profiles.
# Outputs: 83_local_chemistry/tables/first_screen.tsv.gz and first_screen_counts.tsv
# Working directory: research/R
# Rscript 83_local_chemistry/section_83e_both_sexes.R

suppressPackageStartupMessages(library(dplyr))
source("83_local_chemistry/window_changes.R")
tables <- "83_local_chemistry/tables"
support <- readRDS(file.path(tables,"assignment_support.rds"))
r <- support$regions
w <- filter(support$weights,startsWith(assignment,"w11"))
key <- c("comparison","group","row")

# 1. Keep the union before checking which windows both sexes retain.
# Opposite-sex control levels helped calibrate the weights. The later
# check counts windows before calibration to remove this dependence.
female <- filter(w,assignment=="w11F") %>% select(all_of(key),w11F=weight)
male <- filter(w,assignment=="w11M") %>% select(all_of(key),w11M=weight)
first <- full_join(female,male,by=key,relationship="one-to-one") %>%
   arrange(comparison,group,row) %>% left_join(r,by="row",relationship="many-to-one")
print(with(first,table(!is.na(w11F),!is.na(w11M))))
stopifnot(!anyNA(first$chrom),!anyDuplicated(first[key]))

# 2. The selected adult batch is 1. Compare both sexes in adult
# batch 2. CAC is shared across the pool comparisons.
for (band in c("core","mid","outer")) {
  x <- panel_dna(band)
  y <- x[match(first$row,x$row), ]
  stopifnot(identical(y$row,first$row))
  first[[paste0(band,"_T9")]] <- spatial_change(y,9L,"T")
  first[[paste0(band,"_CAC")]] <- spatial_change(y,9L,"CAC")
  first[[paste0(band,"_T11")]] <- spatial_change(y,11L,"T")
}
first <- first %>% mutate(core=(core_T9+core_T11)/2,outer=(outer_T9+outer_T11)/2,
       cross=core<0 & outer>0,reverse=core>0 & outer<0,
       strict_cross=core< -5 & outer>1,strict_reverse=core>5 & outer< -1,
       both=core_T9<0 & core_T11<0 & outer_T9>0 & outer_T11>0,
       both_reverse=core_T9>0 & core_T11>0 & outer_T9<0 & outer_T11<0,
       CAC_cross=core_CAC<0 & mid_CAC>0,CAC_reverse=core_CAC>0 & mid_CAC<0,
       joint=cross & CAC_cross,joint_reverse=reverse & CAC_reverse)
flags <- c("cross","reverse","strict_cross","strict_reverse","both","both_reverse",
           "CAC_cross","CAC_reverse","joint","joint_reverse")
represented <- filter(first,!is.na(w11F),!is.na(w11M))
summary <- represented %>% group_by(comparison,group) %>%
     summarise(across(all_of(flags),sum),n=n(),distinct_25kb=n_distinct(chrom,bin25),.groups="drop")
print(as.data.frame(summary))
print(head(represented %>% filter(comparison=="raw_U",group=="KR",both) %>%
   select(chrom,start,core_T9,core_T11,outer_T9,outer_T11,core_CAC,mid_CAC)))
write_precise(first,file.path(tables,"first_screen.tsv.gz"))
write_precise(summary,file.path(tables,"first_screen_counts.tsv"))
cat(nrow(first),"intervals in the union,",nrow(represented),"in both assignments, saved in",tables,"\n")
