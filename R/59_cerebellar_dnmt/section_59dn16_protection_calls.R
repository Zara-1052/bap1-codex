# 59_cerebellar_dnmt/section_59dn16_protection_calls.R
# How do mapping, deduplication and modification filters select individual CG observations?
# Unit: one sequenced pair and the plus-C observations retained after resolving mate overlap.
# Inputs: 59dn14 real first-pair placements, 59dn15 known fragments and truth.
# Outputs: 59_cerebellar_dnmt/raw/{synthetic,logged}_{pairs,counts,calls}.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn16_protection_calls.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/converted_fragments.R")
known <- readRDS(file.path(dnmt_raw,"fixture.rds"))
truth <- read.delim(file.path(dnmt_raw,"expected_calls.tsv"))
logged <- readRDS(file.path(dnmt_raw,"logged_pairs.rds"))
positions <- read.delim(file.path(dnmt_raw,"first_placements.tsv"))
save_measurements <- function(data,name) {
  for (label in names(data)) write_precise(data[[label]],file.path(dnmt_raw,paste0(name,"_",label,".tsv")))
}

# 1. In the controlled example the last three pairs are a duplicate,
# incompatible mates and an ambiguous seed. Recover every expected
# CpG and the four filter categories on both physical strands.
synthetic <- call_fragments(known$pairs,known$positions,template=known$template)
print(synthetic$counts)
print(synthetic$pairs[c("fragment","aligned","distinct","run_length","ch","mch","filter")])
stopifnot(all(synthetic$counts$fragments==2L),sum(synthetic$pairs$distinct)==8L,
          nrow(synthetic$calls)==nrow(truth),all(synthetic$calls==truth))
save_measurements(synthetic,"synthetic")

# 2. The first logged read from each mate is the only available
# FASTQ observation in these four runs. Track each pair's disposition
# independently. Empty sets of placed CG observations are informative.
measurements <- lapply(unique(logged$run),function(run) {
  select <- logged$run==run
  result <- call_fragments(logged[select,],positions[positions$run==run,],fasta=mm10_complete)
  result$calls$run <- rep(run,nrow(result$calls))
  result
})
actual <- list(pairs=bind_rows(lapply(measurements,"[[","pairs")),
               counts=bind_rows(lapply(measurements,"[[","counts")),
               calls=bind_rows(lapply(measurements,"[[","calls")))
print(actual$pairs)
print(actual$calls)
save_measurements(actual,"logged")
cat("Observed",nrow(actual$calls),"CG calls from",nrow(logged),"logged pairs only in",dnmt_raw,"\n")
