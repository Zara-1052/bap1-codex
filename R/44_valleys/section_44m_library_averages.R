# 44_valleys/section_44m_library_averages.R
# Do early-only loci retain a chromatin difference across biological libraries?
# Unit: one assayed library summarized across four control assignments.
# Inputs: 44g/j assignments, 46c counts and 46k site membership.
# Outputs: 44_valleys/tables/{base,me1}_raw_{splits,libraries,effects}.tsv.gz
# Working directory: research/R
# Rscript 44_valleys/section_44m_library_averages.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/fragment_contrasts.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/properties.rds")
samples <- read.delim("46_ring_dna/tables/fragment_counts.tsv",na.strings="NA")
samples$count_file <- file.path("46_ring_dna/counts",paste0(samples$sample,".rds"))
sets <- summit_comparisons(sites,tables)
used <- sort(unique(unlist(lapply(sets,function(z) z$x_index+1L))))
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
if (file.exists(file.path(tables,"additional_fragments.tsv"))) {
  additional <- read.delim(file.path(tables,"additional_fragments.tsv"),na.strings="NA")
  samples <- bind_rows(samples,additional[additional$complete_set, ])
}

# 1. Estimate two marker levels in every library. The ratio is a
# difference of logs, distinct from averaging logs over individual sites.
print(count(samples,set,assay,gt,included))
first <- samples %>% filter(assay=="H3K27ac_late")
example <- peak_rates(first,sites,used,"unique")
one <- within_library(sets[["1 1 observed"]],example,first,used,"unique")
print(filter(one,window=="near",statistic=="ratio") %>% select(sample,gt,collection,value))

# 2. Repeat across filters and sites, using the total passing that
# filter as each library's CPM denominator. The four control assignments
# reuse libraries. Average their estimates before testing a genotype shift.
for (family in unique(samples$set)) {
  metadata <- samples[samples$set==family, ]
  one_filter <- function(method) {
    block <- peak_rates(metadata,sites,used,method)
    bind_rows(lapply(sets,within_library,block=block,samples=metadata,used=used,method=method))
  }
  answers <- parallel::mclapply(filters,one_filter,mc.cores=workers)
  bad <- which(!vapply(answers,is.data.frame,TRUE))
  if (length(bad)) stop(filters[bad[1]]," ",answers[[bad[1]]])
  splits <- bind_rows(answers)
  library_means <- splits %>% group_by(sample,assay,gt,collection,model,window,filter,statistic) %>%
    summarise(n=n(),min_split=min(value),max_split=max(value),value=mean(value),.groups="drop")
  stopifnot(all(library_means$n==4))
  effects <- bind_rows(lapply(split(library_means,library_means$assay),sample_comparisons))
  print(effects %>% filter(window=="near",filter=="unique",model=="observed",statistic=="ratio") %>%
    select(assay,n_ctrl,n_mut,delta,lo,hi,p_perm))
  prefix <- file.path(tables,paste0(family,"_raw_"))
  write_precise(splits,paste0(prefix,"splits.tsv.gz"))
  write_precise(library_means,paste0(prefix,"libraries.tsv.gz"))
  write_precise(effects,paste0(prefix,"effects.tsv.gz"))
  cat(family,nrow(effects),"comparisons saved in",tables,"\n")
}
