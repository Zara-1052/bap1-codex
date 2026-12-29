# 37_nuclear/historical/section_37i1_missing_day.R
# Why did the first Etv1-gain check stop?
# Unit  one published transcript. Inputs  14a and 37e day-8 maps
# Output  37_nuclear/historical/absent_day8.tsv.gz
# Working directory  research/R. Rscript 37_nuclear/historical/section_37i1_missing_day.R
# Historical failure only. The complete comparison is in 37i.

suppressPackageStartupMessages({ library(data.table); library(Matrix); library(GenomicRanges) })
source("37_nuclear/locus_contacts.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
loci <- fread("14_perturbations/tables/long_transcripts.tsv.gz")[group == "etv1_gain"]
ctrl <- locus_scores(network_table(out, "public_unmasked", "d8_ctrl_m6"), loci)
kd <- locus_scores(network_table(out, "public_unmasked", "d8_etv1KD"), loci)

# 37i1.1  Recover the first ineligible score comparison ---------------------
# There are contact measurements at these coordinates but no reported
# day-8 score in Extended Data 9g. Do not infer it from the day-14 column.
pairs <- data.table(tx = loci$tx, source_row = loci$source_row, ref_ctrl = loci$ctrl8, ref_kd = loci$kd8,
                    obs_ctrl = ctrl$balanced_oe_enh, obs_kd = kd$balanced_oe_enh,
                    covers_half = ctrl$support >= .5 & kd$support >= .5)
pairs[, included := covers_half & ref_ctrl > 0 & ref_kd > 0 & obs_ctrl > 0 & obs_kd > 0]
pairs[is.na(included), included := FALSE]
included <- pairs[included == TRUE]
failure <- try(score_correlation(included$ref_ctrl, included$obs_ctrl), silent = TRUE)
stopifnot(!any(pairs$included), all(is.na(pairs$ref_ctrl)), all(is.na(pairs$ref_kd)),
          inherits(failure, "try-error"))
print(failure)
print(pairs[, .(available = sum(covers_half), compared = sum(included), requested = .N)])
write_precise(pairs, "37_nuclear/historical/absent_day8.tsv.gz")
cat("Saved the unavailable comparator in 37_nuclear/historical\n")
