# 18_local_rna/historical/section_18h3_quoted_exons.R
# What did the quoted-only GTF parser lose before the first-exon analysis?
# Unit    One local exon and one 1 kb summit core in M10 and M25
# Inputs  18c parser fields and corrected contexts, 18h2 M25 region and count tables
# Outputs 18_local_rna/historical/{quoted_context_*,exon_parser_changes.tsv}
# From research/R in cleave run   Rscript 18_local_rna/historical/section_18h3_quoted_exons.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("18_local_rna/local_annotation.R")
out <- "18_local_rna/historical"
tables <- "18_local_rna/tables"
sites <- read.delim(file.path(tables,"sites.tsv"))
changes <- list()

# 18h3.1  Use only the originally recognized quoted attribute
# The recorded correction preceded first-exon interpretation. Reconstruct
# the old context using the same exons and retain missing numbers as missing.
for (version in c("M25","M10")) {
  annotation <- read.delim(file.path(tables,paste0("local_annotation_",version,".tsv.gz")))
  exons <- read.delim(file.path(tables,paste0("exon_parser_",version,".tsv.gz")))
  mask <- annotation$kind == "exon"
  stopifnot(identical(exons$transcript_id,annotation$transcript_id[mask]),
            identical(exons$start,annotation$start[mask]),identical(exons$end,annotation$end[mask]))
  before <- annotation
  before$exon_number[mask] <- as.integer(exons$quoted_number)
  old <- summit_context(sites,before)
  corrected <- summit_context(sites,annotation)
  affected <- old$n_first_plus != corrected$n_first_plus | old$n_first_minus != corrected$n_first_minus
  other <- setdiff(names(old),c("n_first_plus","n_first_minus"))
  stopifnot(identical(old[other],corrected[other]))
  changes[[version]] <- data.frame(version,exons = sum(mask),quoted = sum(!is.na(exons$quoted_number)),
    first_historical = sum(before$exon_number == 1,na.rm = TRUE),
    first_corrected = sum(annotation$exon_number == 1,na.rm = TRUE),
    changed_sites = sum(affected),changed_ring = sum(affected & sites$group != "TSS_control"))
  readr::write_tsv(old,file.path(out,paste0("quoted_context_",version,".tsv")),num_threads = 1)
}
changes <- bind_rows(changes)
print(changes)
readr::write_tsv(changes,file.path(out,"exon_parser_changes.tsv"),num_threads = 1)

# 18h3.2  Quantify how much signal became interpretable
# With no first exons recognized the old parser supplies no eligible
# regions. Its measurement is undefined. Reporting zero RNA would conflate
# lost annotation with an actual library count.
stopifnot(changes$first_historical[changes$version == "M25"] == 0)
pooled <- read.delim(file.path(tables,"first_exon_pooled.tsv"))
membership <- readRDS(file.path(tables,"membership.rds"))
first <- membership %>% filter(early == 1,late == 1,group == "R_gain")
sets <- list(all = pooled,primary_gains = pooled[pooled$site_id %in% paste0("r",first$row), ])
recovered <- bind_rows(lapply(sets,function(x) {
  data.frame(old_regions = 0,old_counts = NA_real_,corrected_regions = nrow(x),corrected_sites = n_distinct(x$site_id),
             as.list(colSums(x[c("first_ctrl","first_mut","first_splice_ctrl","first_splice_mut")])))
}),.id = "scope")
print(recovered)
readr::write_tsv(recovered,file.path(out,"first_exon_recovered.tsv"),num_threads = 1)
cat("Saved the parser comparison to",out,"\n")
