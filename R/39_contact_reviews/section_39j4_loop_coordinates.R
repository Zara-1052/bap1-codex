# 39_contact_reviews/section_39j4_loop_coordinates.R
# Which downstream contact conclusions change with the BED start convention?
# Unit  one candidate pixel or directly comparable fitted contrast
# Inputs  39j1 lab and corrected loops and 39j3 summary tables
# Outputs  39_contact_reviews/tables/{loop_pixel_changes.tsv.gz,
#          loop_coordinate_effects.tsv,loop_coordinate_membership.tsv,loop_coordinate_summary.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39j4_loop_coordinates.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
corrected <- file.path(out,"loop_bed")
keys <- c("selection","panel","chrom","left","right")

# 39j4.1  Compare the actual projected pixel sets, regardless of row order
# The original lab and recalculated BED files each have their own loop
# numbers. Join pixel identities by the coordinates and selection rule.
lab <- fread(file.path(out,"short_candidates.tsv.gz"))
bed <- fread(file.path(corrected,"short_candidates.tsv.gz"))
stopifnot(!anyDuplicated(lab,by = keys), !anyDuplicated(bed,by = keys))
changes <- rbind(cbind(lab[!bed, on = keys], change = "removed"),
                 cbind(bed[!lab, on = keys], change = "added"))
print(changes[, .N, by = .(selection,panel,change)])
write_precise(changes,file.path(out,"loop_pixel_changes.tsv.gz"))
membership <- merge(fread(file.path(out,"loop_membership.tsv")),
                    fread(file.path(corrected,"loop_membership.tsv")),
                    by = c("stage","subset","feature"),suffixes = c("_lab","_bed"))
write_precise(membership,file.path(out,"loop_coordinate_membership.tsv"))

# 39j4.2  Keep shifts, intervals and assignment results for both versions -
# The same opportunity model is estimated independently of the candidate
# set. Only the numerator and corresponding expected totals can change.
compare_effects <- function(file, class) {
    old <- fread(file.path(out,file))
    new <- fread(file.path(corrected,file))
    names <- c("selection",class,"scheme","metric","comparison")
    stopifnot(!anyDuplicated(old,by = names), !anyDuplicated(new,by = names))
    both <- merge(old,new,by = names,suffixes = c("_lab","_bed"),all = TRUE)
    stopifnot(nrow(both) == nrow(new),nrow(both) == nrow(old))
    setnames(both,class,"group")
    both[, `:=`(test = file, difference = delta_log2_bed - delta_log2_lab, pct_difference = pct_bed - pct_lab,
          sign_change = sign(delta_log2_bed) != sign(delta_log2_lab),
          interval_change = (lo_lab > 0 | hi_lab < 0) != (lo_bed > 0 | hi_bed < 0),
          allocation_change = two_sided_fraction_lab != two_sided_fraction_bed)]
    both
}
summary <- rbindlist(list(compare_effects("short_loops.tsv","panel"),
                  compare_effects("loop_differences.tsv","ref")),use.names = TRUE,fill = TRUE)
issues <- summary[, .(n = .N, largest = max(abs(difference)), pct_points = max(abs(pct_difference)),
                         sign = sum(sign_change), interval = sum(interval_change),
                         allocation = sum(allocation_change,na.rm = TRUE)), by = .(test,selection)]
print(issues)
print(summary[test == "short_loops.tsv" & group == "both_PC" & scheme == "balanced" &
              comparison == "adult" & metric == "preference", .(selection,pct_lab,pct_bed,pct_difference)])
write_precise(summary,file.path(out,"loop_coordinate_effects.tsv"))
write_precise(issues,file.path(out,"loop_coordinate_summary.tsv"))
cat("Saved the effects of consistent BED conversion in",out,"\n")
