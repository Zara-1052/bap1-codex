# 97_contact_discussion/section_97d11_detection.R
# How much does the fraction of weaker RING1B pairs depend on detection?
# Slide 29 and HTML 37. Unit is a 100 kb adult interchromosomal pair.
# Inputs from 39q4 and 39r4 are calls, endpoint membership and adult ratios.
# Outputs in 97_contact_discussion/tables are selected_pairs.tsv.gz,
# detection_groups.tsv and alternative_calls.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d11_detection.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "97_contact_discussion/tables"
trans <- "39_trans/tables"
calls <- data.table::fread(file.path(trans,"network_calls.tsv.gz"),data.table=FALSE)
selected <- data.table::fread(file.path(trans,"ring_pairs.tsv.gz"),data.table=FALSE)
key <- c("chr1","mid1","chr2","mid2")
floor_oe <- .001

# 1. Join by four coordinates in the released depth-matched adult map.
# The full list is the union of two detection tests. A duplicated row
# contributes to the shared category once, whichever had the smaller q.
chosen <- filter(calls,policy=="installed",age=="adult") %>%
  group_by(across(all_of(key))) %>%
  summarise(control=any(group=="ctrl"),mutant=any(group=="mut"),.groups="drop") %>%
  mutate(selection=case_when(control & mutant ~ "both",control ~ "control_only",
                              mutant ~ "mutant_only"))
pairs <- selected %>% filter(policy=="installed",age=="adult",valid) %>%
  select(all_of(key),oe_wt,oe_ko,count_wt,count_ko) %>%
  left_join(chosen,by=key,relationship="one-to-one")
if(anyNA(pairs$selection)) {
  print(filter(pairs,is.na(selection)) %>% head())
  stop("Adult RING1B measurement absent from the detecting maps")
}
cat(nrow(chosen),"selected pairs,",nrow(pairs),"with control RING1B at both ends\n")

# 2. Measure adult contact in the full-depth maps. The original figure
# divided after setting each observed/expected value to at least .001.
# Clipping at ±2 applied only to the chord color.
scored <- pairs %>% mutate(change=log2(pmax(oe_ko,floor_oe)/pmax(oe_wt,floor_oe)),
                            weaker=change<0,colour=pmin(2,pmax(-2,change)))
print(head(scored))
write_precise(scored,file.path(tables,"selected_pairs.tsv.gz"))
describe <- function(x) {
  x %>% summarise(n=n(),weaker=sum(weaker),stronger=sum(change>0),
    fraction_weaker=weaker/n,percent=100*fraction_weaker,
    median=median(change),log2_ratio_sums=log2(sum(oe_ko)/sum(oe_wt)),.groups="drop")
}
groups <- describe(group_by(scored,selection))
union <- mutate(describe(scored),selection="all")
stopifnot(sum(groups$n)==union$n,sum(groups$weaker)==union$weaker)
summary <- bind_rows(groups,union)
print(summary)
write_precise(summary,file.path(tables,"detection_groups.tsv"))

# 3. The earlier discarded-bias analysis and the alternative multiplicity
# corrections in chapter 39 select different pairs. Keep their counts
# separate even when the overall percentage looks similar.
alternatives <- selected %>% filter(age=="adult",valid) %>%
  group_by(policy) %>% summarise(pairs=n(),weaker=sum(ratio<0),percent=100*weaker/pairs,
     selected_by_control_only=sum(in_ctrl & !in_mut),
     selected_by_mutant_only=sum(in_mut & !in_ctrl),shared=sum(in_ctrl & in_mut),.groups="drop")
print(alternatives)
write_precise(alternatives,file.path(tables,"alternative_calls.tsv"))
cat("Saved pair identities and detection groups in",tables,"\n")
