# 54_biochemical_review/section_54b09a_tet_support.R
# How much coverage and replication underlie the TET3 comparison?
# Unit    A library by oriented hexamer, summed over genomic strands within each mask.
# Inputs  54e02 counts and chromosome QC, 54e03 replicate rates, quartets and disjoint estimates.
# Outputs tables/tet_depth.tsv, tet_eligibility.tsv, tet_repeats.tsv, tet_replicates.tsv and tet_core_changes.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b09a_tet_support.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
counts <- read_control("counts/counts.tsv")
qc <- read_control("counts/qc.tsv")
samples <- read_control("counts/totals.tsv") %>% select(gsm,assay)
mask <- "expanded_nonCGI"

# 1. A failed CG check is counted once, before island exclusions.
# Repeated observations at one genomic position are separate calls.
unassigned <- anti_join(qc,samples,by="gsm")
stopifnot(!nrow(unassigned))
eligibility <- left_join(qc,samples,by="gsm",relationship="many-to-one") %>%
  group_by(assay) %>%
  summarise(across(c(rows,boundary,non_cg,bad_flank,valid,reverse_valid,
                     non_cg_reverse,non_cg_protected),sum),.groups="drop")
stopifnot(with(eligibility,all(rows==boundary+non_cg+bad_flank+valid)))
print(eligibility)

# 2. Count the support of a single oriented word in each library.
# The WGBS and ACE triplicates are not sampled at identical times.
words <- counts %>% group_by(scope,assay,hour,rep,gsm,hexamer) %>%
  summarise(calls=sum(calls),protected=sum(protected),strands=n(),.groups="drop")
stopifnot(all(words$strands==2L),all(words$calls>0))
print(filter(words,scope==mask,hexamer=="ACCGTA"))
depth <- words %>% group_by(scope,assay) %>%
  summarise(words=n(),minimum=min(calls),median=median(calls),maximum=max(calls),
            total=sum(calls),.groups="drop")
print(depth)
stopifnot(all(depth$words==256*6))

# 3. A pair of estimates uses disjoint libraries only if both the
# early and the late replicate labels differ. Each resulting correlation
# still reuses libraries present in other correlations.
separate <- read_control("rates/disjoint.tsv")
stopifnot(all(substr(separate$pair1,1,1)!=substr(separate$pair2,1,1)),
          all(substr(separate$pair1,2,2)!=substr(separate$pair2,2,2)))
repeats <- separate %>% group_by(scope,assay) %>%
  summarise(pairs=n(),across(c(r,rc_cosine),list(min=min,median=median,max=max)),
            .groups="drop")
print(filter(repeats,scope==mask))

# 4. Compare the nine possible choices at each endpoint to the mean
# over all libraries. Report points accumulated over each 12 h window.
quartets <- read_control("rates/quartets.tsv")
library_choices <- quartets %>% filter(libraries!="mean",quartet!="all") %>%
  mutate(extra_pp=12*mean_pp_h)
replicates <- library_choices %>% group_by(scope,assay,quartet) %>%
  summarise(pairs=n(),minimum_pp=min(extra_pp),mean_pp=mean(extra_pp),
            maximum_pp=max(extra_pp),.groups="drop")
core_changes <- quartets %>%
  filter(libraries=="mean",quartet!="all") %>%
  transmute(scope,assay,quartet,n,positive,extra_pp=12*mean_pp_h) %>%
  left_join(replicates,by=c("scope","assay","quartet"),relationship="one-to-one")
stopifnot(all(core_changes$pairs==9L),max(abs(core_changes$extra_pp-core_changes$mean_pp))<1e-12)
print(filter(core_changes,scope==mask))
write_precise(eligibility,file.path(tables,"tet_eligibility.tsv"))
write_precise(depth,file.path(tables,"tet_depth.tsv"))
write_precise(repeats,file.path(tables,"tet_repeats.tsv"))
write_precise(library_choices,file.path(tables,"tet_replicates.tsv"))
write_precise(core_changes,file.path(tables,"tet_core_changes.tsv"))
cat("Saved support and replicate summaries for",nrow(depth),"assay and mask choices in",tables,"\n")
