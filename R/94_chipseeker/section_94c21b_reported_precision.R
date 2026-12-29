# 94_chipseeker/section_94c21b_reported_precision.R
# Can a discrepancy at the last printed digit arise from a rounded intermediate?
# Unit    A class proportion, percentage-point contrast or total variation distance.
# Inputs  94c17 counts and signed estimates, 94c18 wider and paired estimates.
# Outputs 94_chipseeker/tables/rounded_intermediates.tsv.
# From research/R run
# Rscript 94_chipseeker/section_94c21b_reported_precision.R

source("94_chipseeker/annotation_files.R")
counts <- read_summary("workbook_counts.tsv")
estimates <- read_summary("workbook_effects.tsv")
wider <- read_summary("wide_distances.tsv")

# 1. At P12 a peak is assigned to one feature. Add the numbers of
# promoter and intronic gains before dividing by all gains. Then
# contrast summing the two rounded percentages.
gains <- subset(counts,label=="P12_H3K27ac" & cls=="up" & cat %in% c("Promoter","Intron"))
stopifnot(nrow(gains)==2L,length(unique(gains$N))==1L)
combined <- 100*sum(gains$n)/unique(gains$N)
separate <- sum(round(gains$pct,1))
print(gains)
print(c(combined=combined,components_rounded=separate))

# 2. An estimate printed first to three places can land exactly on
# the halfway point at two places. Reconstruct a possible reading of
# the intermediate as a decimal followed by rounding away from zero
# at a half step. This illustrates compatibility, not authorship.
digits <- function(x,places) {
  scale <- 10^places
  sign(x)*floor(abs(x)*scale+.5)/scale
}
pick <- function(x,label,quantity) {
  d <- x[x$label==label & x$quantity==quantity,]
  stopifnot(nrow(d)==1L)
  d
}
measure <- rbind(pick(estimates,"adult_H2AK119ub","promoter down-up (pts)"),
           pick(estimates,"adult_ATAC","distal up-unchanged (pts)"),
           pick(estimates,"adult_H3K27me3","promoter down-unchanged (pts)"),
           pick(wider,"adult_H3K27me3","3C adult +-3kb TV down vs unchanged"))
# One lower interval limit was also reported at three places.
paired <- read_summary("workbook_distances.tsv")
remaining <- subset(paired,quantity=="TV adult unch vs P12 unch")
remaining$quantity <- "adult vs P12 below threshold, TV lower limit"
remaining$est <- remaining$lo
measure <- rbind(measure,remaining)
precision <- c(2L,2L,2L,3L,3L)
factor <- 10^precision
# Move the first display to integer last digits before rounding again.
# This avoids a binary representation on either side of the halfway point.
last_digits <- round(abs(measure$est)*factor*10)
double <- sign(measure$est)*floor((last_digits+5)/10)/factor
results <- data.frame(label=c("P12_H3K27ac",measure$label),
   quantity=c("promoter or intron among gains (%)",measure$quantity),
   unrounded=c(combined,measure$est),places=c(1L,precision),
   direct=c(round(combined,1),digits(measure$est,precision)),
   intermediate=c(separate,double))
results$change <- results$direct-results$intermediate
results$sign_changed <- sign(results$direct)!=sign(results$intermediate)
print(results)
write_precise(results,file.path(table_dir,"rounded_intermediates.tsv"))
cat("Saved the two arithmetic paths in",table_dir,"\n")
