# 59_cerebellar_dnmt/section_59dn17_available_mates.R
# Can the complete paired-read diagnostic run from the archived inputs?
# Unit: an aligned fragment with a filter class and zero or more CG calls.
# Inputs: 59dn13 registry, possible restored paired FASTQs or per-call files,
# 59dn15 known fragments and 59dn16 direct results.
# Outputs: 59_cerebellar_dnmt/raw/raw_availability.tsv and fixture batches.
# With all source files restored, raw/independent stores full new alignments.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn17_available_mates.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/read_batches.R")
mates <- read.delim(file.path(dnmt_raw,"registry.tsv"))
metadata <- read.delim(file.path(study_archive,"results/raw_metadata.tsv"))
recorded <- read.delim(file.path(study_archive,"results/raw_outputs.tsv"))
runs <- sort(unique(mates$run))
known <- readRDS(file.path(dnmt_raw,"fixture.rds"))
batch_size <- 250000L
test <- file.path(dnmt_raw,"batch_check")
independent <- file.path(dnmt_raw,"independent")
dir.create(test,showWarnings=FALSE)
stopifnot(length(runs)==4L,nrow(mates)==8L)

# 1. Force the duplicate to cross a batch boundary. Read matching
# headers and require the same qualities and fragment indices as
# in 16. All four categories must still have two distinct fragments.
write_mates(test,known$pairs,"fixture")
example <- read_pair_batches(mate_paths(test,"fixture"),"fixture",5L,template=known$template)
expected <- read.delim(file.path(dnmt_raw,"synthetic_counts.tsv"))
stopifnot(all(example$counts[names(expected)]==expected),
          all(example$calls==read.delim(file.path(dnmt_raw,"expected_calls.tsv"))))
write_precise(example$counts,file.path(test,"qc.tsv"))
write_precise(example$calls,file.path(test,"calls.tsv.gz"))

# 2. Use an actual run only when both mates are complete. Do not
# reclassify an example pair or a test call as a library measurement.
# A preserved set of per-CG calls can supply the downstream checks.
availability <- list()
for (run in runs) {
  rows <- mates[mates$run==run,]
  paths <- mate_paths(raw_directory,run)
  archive <- file.path(raw_directory,paste0(run,"_cg.tsv.gz"))
  source <- "summary_only"
  calls <- NA_character_
  if (all(file.exists(paths))) {
    stopifnot(all(rows$present),identical(basename(paths),rows$file),
          all(vapply(paths,file_sha,"")==rows$sha256))
    actual <- read_pair_batches(paths,run,batch_size)
    identity <- metadata[metadata$run_accession==run,]
    stopifnot(all(actual$counts$pairs==identity$read_count),all(actual$counts$bases==identity$base_count))
    dir.create(independent,showWarnings=FALSE)
    calls <- file.path(independent,paste0(run,"_cg.tsv.gz"))
    write_precise(actual$counts,file.path(independent,paste0(run,"_qc.tsv")))
    write_precise(actual$calls,calls)
    source <- "full_mates"
  } else if (file.exists(archive)) {
    stopifnot(file_sha(archive)==recorded$sha256[recorded$run==run])
    calls <- archive
    source <- "supplied_calls"
  }
  availability[[run]] <- data.frame(run,mate1=file.exists(paths[1]),mate2=file.exists(paths[2]),
              supplied_calls=file.exists(archive),source,calls)
}
status <- bind_rows(availability)
print(status)
write_precise(status,file.path(dnmt_raw,"raw_availability.tsv"))
cat(sum(status$source=="full_mates"),"full raw alignments and",sum(status$source=="supplied_calls"),
    "supplied call files. Status in",dnmt_raw,"\n")
