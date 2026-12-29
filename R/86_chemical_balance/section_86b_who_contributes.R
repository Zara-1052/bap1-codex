# 86_chemical_balance/section_86b_who_contributes.R
# How many intervals have a usable share in all eight adult pools?
# Unit: one gene or H2AK119ub peak in an overlapping analysis population.
# Inputs: 86a eligibility and split components.
# Outputs: 86_chemical_balance/tables/{denominators.tsv,groups.rds,undefined.tsv.gz}
# Working directory: research/R
# Rscript 86_chemical_balance/section_86b_who_contributes.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/interval_groups.R")
genes <- read_chemistry("genes")
peaks <- read_chemistry("peaks")
data.table::setDTthreads(1L)

# 1. The total T can be measured even if M and H are both zero.
# Find such a gene after masking, before removing undefined shares.
undefined <- genes %>% filter(clean_v2,!defined)
print(head(select(undefined,row_id,gene_id,name,corrected_sites,starts_with("F"))))
print(with(peaks,table(Annotation,clean_v2,defined)))

# 2. The first report defined the 'before' count for all_clean after
# imposing share availability. Restore that display separately and
# count all eligible genes and peaks before the share filter here.
members <- list()
counts <- exclusions <- list()
for (unit in c("genes","peaks")) {
  d <- if (unit=="genes") genes else peaks
  sets <- interval_groups(d,unit)
  for (label in names(sets)) {
    id <- paste(unit,label)
    before <- sets[[label]]
    selected <- before & d$defined
    missing <- before & !d$defined
    prior <- if (label=="all_clean") selected else before
    counts[[id]] <- data.frame(unit,group=label,original_before=sum(prior),before=sum(before),
                      n=sum(selected),unavailable=sum(missing),retained=mean(d$defined[before]))
    members[[id]] <- d$row_id[selected]
    if (any(missing)) exclusions[[id]] <- data.frame(unit,group=label,
                              d[missing,c("row_id","chrom","start","end","Annotation")])
  }
}
denominators <- bind_rows(counts)
print(denominators)
saveRDS(members,file.path(chemistry_tables,"groups.rds"))
write_precise(denominators,file.path(chemistry_tables,"denominators.tsv"))
write_precise(bind_rows(exclusions),file.path(chemistry_tables,"undefined.tsv.gz"))
cat(nrow(denominators),"sets in",chemistry_tables,"\n")
