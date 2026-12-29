# 18_local_rna/section_18y2_rna_probes.R
# Are the zero-RNA calls supported by independent regional BAM reads?
# Unit    One site by sample, measured in the central 500 bp and surrounding 4 kb
# Inputs  18y sampled sites, 17b counts and indexed adult STAR BAMs
# Outputs 18_local_rna/audit/local_rna_L2_bam.tsv and probe_comparison.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18y2_rna_probes.R

suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("18_local_rna/indexed_reads.R")
source("17_introns/paired_alignments.R")
out <- "18_local_rna/audit"
probes <- read.delim(file.path(out,"RNA_probes.tsv")) %>% mutate(center = (start+end)%/%2L)
samples <- read.delim("18_local_rna/tables/tile_bam_qc.tsv")

# 18y2.1  Reapply the auditor's slightly different read filter
# The audit accepts a missing NH tag and does not test the two mate flags
# for mutual exclusion. Use the original query name once per window across
# strands. A skipped reference interval alone never constitutes coverage.
count_probe <- function(bam,radius) {
  raw <- fetch_local(bam,probes,radius,radius)
  keep <- bitwAnd(raw$flag,4L+8L+256L+512L+2048L) == 0 & bitwAnd(raw$flag,1L) != 0 &
          raw$mate_chrom == probes$chrom[raw$site] & raw$mapq >= 30 & (is.na(raw$NH) | raw$NH == 1L)
  reads <- raw[which(keep), ]
  blocks <- aligned_blocks(reads)
  center <- probes$center[reads$site[blocks$read]]
  hit <- blocks$read[blocks$start < center+radius & blocks$end > center-radius]
  names <- distinct(reads[hit, ],site,qname)
  tabulate(names$site,nrow(probes))
}

# 18y2.2  Compare each library separately before pooling
counts <- checks <- list()
for (i in seq_len(nrow(samples))) {
  sample <- samples$sample[i]
  bam <- samples$bam[i]
  d <- data.frame(sample,row = probes$row,kind = probes$kind,
                  core = count_probe(bam,250L),nb4kb = count_probe(bam,2000L))
  full <- readRDS(file.path("18_local_rna/tiles",paste0(sample,".rds")))
  comparison <- rowSums(full$n[probes$row+1L, ])
  counts[[sample]] <- d
  checks[[sample]] <- data.frame(d,full_scan = comparison,agree = d$core == comparison)
}
observed <- bind_rows(counts)
comparison <- bind_rows(checks)
readr::write_tsv(observed,file.path(out,"local_rna_L2_bam.tsv"),num_threads = 1)
readr::write_tsv(comparison,file.path(out,"probe_comparison.tsv"),num_threads = 1)
pooled <- observed %>% group_by(row,kind) %>% summarise(core = sum(core),nb4kb = sum(nb4kb),.groups = "drop")
print(with(pooled,table(kind,core > 0,nb4kb > 0)))
if (!all(comparison$agree)) {print(head(filter(comparison,!agree)));stop("Core counts differ")}
cat("Saved",nrow(observed),"direct library checks to",out,"\n")
