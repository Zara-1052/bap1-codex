# 63_chromatin_identity/section_63w2_fifth_control.R
# Does including the fifth adult H2A.Z control change the mutant classifications?
# Unit    One adult H2A.Z library and its remaining same-mark reference.
# Inputs  63h observations, 63i2 recorded interpretation and 63w raw BAM checks.
# Outputs 63_chromatin_identity/corrected/{z_reference_detail,z_reference_impact,z_reference_pooled}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63w2_fifth_control.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
out <- "63_chromatin_identity/corrected"
data.table::setDTthreads(1L)
d <- subset(read.delim("63_chromatin_identity/tables/observations.tsv"),group=="H2AZ|adult|counts")
reads <- read.delim("63_chromatin_identity/tables/adult_z_reads.tsv")
other <- read.delim(file.path(out,"genotype_chromatin_full.tsv"))
target <- "H2AZ_adult_ctrl5"
stopifnot(all(reads$core_any_mapq[reads$library %in% c(target,"gen1:H2AZ_ctrl_5_late")]==0L))

# 1. Restore this library only to the adult H2A.Z reference. Keep the
# score itself visible. Its genotype remains uncertain. The decision
# to set aside this library cannot alter the references of other marks.
included <- cbind(screen_libraries(d,character()),sensitivity_counts(d,character()),
                  excluded_from_reference=FALSE)
excluded <- other[match(included$library,other$library),]
stopifnot(identical(included$library,excluded$library),identical(excluded$library[excluded$excluded_from_reference],target))
print(included[included$label=="mut",c("library","core","flank_B","retB","retB_hi","class2","verdict")])
contrast <- rbind(data.frame(policy="excluded",excluded),data.frame(policy="included",included))
write_precise(contrast,file.path(out,"z_reference_detail.tsv"))

# 2. The two-reference rule uses both 95% intervals. A zero estimate
# still has a nonzero upper bound, which can cross the comparison threshold.
impact <- data.frame(library=included$library,verdict_changed=included$verdict!=excluded$verdict)
for (key in c("core_ref","flankA_ref","flankB_ref","retA_hi","retB_hi","class2","class2_phi2","verdict")) {
  impact[[paste0(key,"_excluded")]] <- excluded[[key]]
  impact[[paste0(key,"_included")]] <- included[[key]]
}
print(subset(impact,verdict_changed))
write_precise(impact,file.path(out,"z_reference_impact.tsv"))
levels <- rbind(data.frame(policy="excluded",pooled_marks(d,target)),
                data.frame(policy="included",pooled_marks(d,character())))
print(levels)
write_precise(levels,file.path(out,"z_reference_pooled.tsv"))
cat(sum(impact$verdict_changed),"labels change. Saved both versions to",out,"\n")
