# 63_chromatin_identity/section_63c2_mate_quality.R
# Does testing the actual mate's mapping quality change the genotype evidence?
# Unit    A read-one template assigned to one core, flank or marker interval.
# Inputs  63c BAM paths and observed historical counts, 63b windows, 63e calibration.
# Outputs 63_chromatin_identity/corrected/{bam_counts,bigwig_calibrated,mate_exclusions}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63c2_mate_quality.R

suppressPackageStartupMessages(library(Rsamtools))
source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/track_calibration.R")
inputs <- "63_chromatin_identity/tables"
out <- Sys.getenv("BAP1_MATE_RECHECK","63_chromatin_identity/corrected")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
counts <- read.delim(file.path(inputs,"bam_counts.tsv"))
tags <- read.delim(file.path(inputs,"mate_quality.tsv"))
tracks <- read.delim(file.path(inputs,"bigwig_counts.tsv"))
libraries <- read.delim(file.path(inputs,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The published count rule refers to both mates. Section 63c only
# tested mate quality when recorded as the MQ tag, absent in these BAMs.
# Find the reciprocal primary alignment directly, keeping the same
# proper-pair screen, TLEN, midpoint, orientation and duplicate rule.
print(table(tags$padded_regions_with_MQ))
source("63_chromatin_identity/mate_quality.R")
count_strict <- function(row) {
  result <- do.call(rbind,lapply(unique(locus_windows$chrom),function(chr) both_mates(row,chr,locus_windows)))
  cat(row$library,sum(result$excluded),"mates below MAPQ 30\n")
  result
}

# 2. The permissive read-one totals must exactly recover all historical
# counts before attributing any discrepancy to the second quality test.
stopifnot(all(counts$paired))
individual <- parallel::mclapply(seq_len(nrow(counts)),function(i) count_strict(counts[i,]),
                                 mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(individual,is.data.frame,TRUE))
if (length(bad)) stop(counts$library[bad[1]]," ",individual[[bad[1]]])
audit <- do.call(rbind,individual)
write_precise(audit,file.path(out,"mate_exclusions.tsv"))
corrected <- counts
for (name in locus_order) {
  report <- aggregate(cbind(old_raw,raw,old_collapsed,collapsed)~library,
                      data=audit[audit$region==name,],FUN=sum)
  report <- report[match(counts$library,report$library),]
  stopifnot(all(report$old_raw==counts[[paste0("frag_",name)]]),
            all(report$old_collapsed==counts[[paste0("col_",name)]]))
  corrected[[paste0("frag_",name)]] <- report$raw
  corrected[[paste0("col_",name)]] <- report$collapsed
}
write_precise(corrected,file.path(out,"bam_counts.tsv"))

# 3. Refit the track conversion factors under the same historical
# five-digit input precision and propagate to every proxy-only library.
calibration <- calibrate_tracks(tracks,corrected)
write_precise(calibration,file.path(out,"calibration.tsv"))
write_precise(calibration,file.path(out,"calibration_model.tsv"),digits=5L)
factors <- conversion_factors(read.delim(file.path(out,"calibration_model.tsv")))
converted <- effective_fragments(tracks,libraries,factors)
write_precise(factors,file.path(out,"conversion_factors.tsv"))
write_precise(converted,file.path(out,"bigwig_calibrated.tsv"))
print(aggregate(cbind(old_raw,raw,excluded,old_collapsed,collapsed)~region,audit,sum))
print(factors)
cat("Saved the separate both-mate version to",out,"\n")
