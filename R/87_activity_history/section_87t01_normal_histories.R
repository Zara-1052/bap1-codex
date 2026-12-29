# 87_activity_history/section_87t01_normal_histories.R
# Which normal reference elements can explain the opposite acetylation contrasts?
# Unit: a Frank distal DHS or a lineage atlas peak, and a matched chromatin library.
# Inputs: 41e Frank anchors, 37r normal lineage scores, 42a atlas positions,
#         20a sample identities and 22g collection labels.
# Outputs: 87_activity_history/tables/{sites.rds,library_key.tsv,panels.tsv}
# Working directory: research/R
# Rscript 87_activity_history/section_87t01_normal_histories.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
dir.create(history_tables,showWarnings=FALSE,recursive=TRUE)
frank <- readRDS("41_development/tables/frank/anchors.rds")
atlas <- readRDS("42_lineage/tables/anchors.rds")
scores <- read.delim("37_nuclear/tables/normal_lineage_scores_10g.tsv.gz")
public <- read.delim("20_fragments/tables/public_metadata.tsv")
cohorts <- read.delim("22_ubiquitin/tables/temporal/libraries.tsv")
data.table::setDTthreads(1L)

# 1. Assign Frank indices before applying the original distal and
# masking criteria. Preserve the broader label set including sites
# outside the two published extremes. The atlas has its own ID space.
f <- frank %>% mutate(source_index=row_number()-1L) %>% filter(clean,distal) %>%
   transmute(panel="frank",source_index,chrom,center,label=ac_class)
a <- scores %>% transmute(panel="lineage",source_index,chrom,center,label="atlas")
j <- a$source_index+1L
stopifnot(all(a$center==atlas$center[j]),all(a$chrom==atlas$chrom[j]))
sites <- bind_rows(f,a)
stopifnot(!anyDuplicated(sites[c("panel","source_index")]),!anyNA(sites))
panels <- count(sites,panel,label)
print(panels)
saveRDS(sites,file.path(history_tables,"sites.rds"))
write_precise(panels,file.path(history_tables,"panels.tsv"))

# 2. Trace each collection to the retained paired fragments. The
# corrected P12 ubiquitin extraction uses both pair orientations.
# P12 acetylation comes from the original complete BAM extraction.
metadata <- public %>% select(public_name,run_accession,sample_age=age,sex,collection_date)
samples <- cohorts %>% rename(sample=name) %>%
    left_join(metadata,by=c("sample"="public_name"),relationship="one-to-one") %>% arrange(sample,.locale="C")
stopifnot(all(samples$date==samples$collection_date),!anyNA(samples$run_accession),
       all(grepl("Mut",samples$sample)==(samples$genotype=="mut")),
       all(grepl("Early",samples$sample)==(samples$age=="P12")))
libraries <- samples %>% select(-collection_date) %>%
  mutate(fragment_file=case_when(age=="adult"~paste0("retained/fragments/",run_accession,".parquet"),
               mark=="ac"~paste0("retained/fragments/original/",sample,".parquet"),
               TRUE~paste0("retained/opus/fragments/",sample,".parquet")))
size <- count(libraries,mark,age,date,genotype) %>% tidyr::pivot_wider(names_from=genotype,values_from=n)
print(size)
stopifnot(all(size$ctrl==size$mut),all(file.exists(file.path(history_work,libraries$fragment_file))))
write_precise(libraries,file.path(history_tables,"library_key.tsv"))
cat(nrow(sites),"positions and",nrow(libraries),"libraries in",history_tables,"\n")
