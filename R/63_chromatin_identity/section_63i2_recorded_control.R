# 63_chromatin_identity/section_63i2_recorded_control.R
# What changes when a Cre-positive, Bap1-intact control is treated as recorded?
# Unit    One per-library retention estimate and one pooled comparison per mark.
# Inputs  63h observations, PI genotype record, verified measurement equality after 63c2.
# Outputs 63_chromatin_identity/corrected/{genotype_chromatin_full,mark_levels,ctrl3_effects}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63i2_recorded_control.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
out <- "63_chromatin_identity/corrected"
historical <- "63_chromatin_identity/historical"
d <- read.delim("63_chromatin_identity/tables/observations.tsv")
old <- read.delim(file.path(historical,"genotype_chromatin_full.tsv"))
old_marks <- read.delim(file.path(historical,"mark_levels.tsv"))
mate_quality <- read.delim(file.path(out,"mate_exclusions.tsv"))
local_quality <- read.delim("63_chromatin_identity/tables/fastq_mates.tsv")
stopifnot(identical(old$library,d$library),all(mate_quality$excluded==0L),all(local_quality$excluded==0L))
recorded <- "H2AK119ubLateCtrl3"
conflict <- "H3K36me2_260221_i21_adult_ctrl4"
data.table::setDTthreads(1L)
dir.create(out,showWarnings=FALSE)

# 1. The PI recorded Ctrl3 as Bap1-intact and Cre-positive. A high Cre
# marker supports that record. It cannot corroborate a label error.
# Include its fragments in the intact Bap1 reference. Keep the positive
# control outside the Cre-negative medians and retain its raw test results.
excluded <- conflict
for (iteration in 0:7) {
  current <- screen_libraries(d,excluded,cre_excluded=union(excluded,recorded))
  current$verdict[current$library==recorded] <- "recorded_cre_positive_intact_control"
  candidate <- current$flag %in% c("control_not_intact","mutant_not_deleted") |
                 current$verdict=="MISMATCH_corroborated"
  flagged <- union(conflict,setdiff(current$library[candidate],recorded))
  cat("Iteration",iteration,"excluded",paste(sort(flagged),collapse=", "),"\n")
  if (setequal(flagged,excluded)) break
  if (iteration==7L) stop("Unstable reference set ",paste(flagged,collapse=", "))
  excluded <- flagged
}
full <- cbind(current,sensitivity_counts(d,excluded),excluded_from_reference=d$library %in% excluded)
marks <- pooled_marks(d,excluded)
print(subset(full,library==recorded | verdict=="MISMATCH_corroborated",
             c(library,retB,retB_lo,retB_hi,atoh1_call,verdict)))
write_precise(full,file.path(out,"genotype_chromatin_full.tsv"))
write_precise(marks,file.path(out,"mark_levels.tsv"))
write_precise(reference_totals(d,excluded),file.path(out,"reference_counts.tsv"))

# 2. Show the estimate, both endpoints and classification changes even
# where adding one control leaves the historical verdict unchanged.
affected <- d$group==d$group[match(recorded,d$library)]
audit <- data.frame(library=d$library[affected])
for (field in c("core_ref","flankA_ref","flankB_ref","retA","retA_lo","retA_hi","retB","retB_lo",
                "retB_hi","stateA","stateB","class2","class2_phi2","verdict","excluded_from_reference")) {
  audit[[paste0(field,"_before")]] <- old[[field]][affected]
  audit[[paste0(field,"_after")]] <- full[[field]][affected]
}
write_precise(audit,file.path(out,"ctrl3_effects.tsv"))
impact <- rbind(data.frame(reference="excluded",subset(old_marks,group=="H2AK119ub|adult|counts")),
                data.frame(reference="included",subset(marks,group=="H2AK119ub|adult|counts")))
print(impact)
write_precise(impact,file.path(out,"ctrl3_pooled.tsv"))
cat(sum(old$verdict!=full$verdict),"verdict changes and",sum(old$class2!=full$class2),
    "two-reference classification changes\n")

# 3. As a sensitivity, allow Ctrl3 into the marker medians as well.
# This reproduces putting it back in every reference using its file label.
all_markers <- cre_by_group(d,excluded)
marker_check <- cbind(d[affected,"library",drop=FALSE],all_markers[affected,])
write_precise(marker_check,file.path(out,"ctrl3_marker_included.tsv"))
cat("Marker calls with the additional control\n")
print(marker_check[c("library","atoh1_call","ins_call")])
cat("Saved the PI-recorded interpretation and reference sensitivities to",out,"\n")
