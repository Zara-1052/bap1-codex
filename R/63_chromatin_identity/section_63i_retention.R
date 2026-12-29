# 63_chromatin_identity/section_63i_retention.R
# Historical analysis. Did the measured Bap1 core agree with the assumed Cre state?
# Unit    One library against pooled other controls and pooled other mutants.
# Inputs  63h observations, threshold rule and later exploratory two-reference comparison.
# Outputs 63_chromatin_identity/historical/{genotype_chromatin_full,mark_levels,reference_counts}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63i_retention.R
# Read 63i2 before interpreting the control called H2AK119ubLateCtrl3.

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
d <- read.delim("63_chromatin_identity/tables/observations.tsv")
out <- "63_chromatin_identity/historical"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
# The preparation sheet conflicts with the file name for S8, see 02c.
documented <- "H3K36me2_260221_i21_adult_ctrl4"
stopifnot(documented %in% d$library)

# 1. Start with ATAC_mut1. Excluding its own fragments matters when
# estimating the pooled mutant reference. The expected sign is lower
# retention for a deleted allele than for the controls.
totals <- reference_totals(d,documented)
example <- subset(totals,library=="ATAC_mut1")
print(example)
print(with(example,retained_odds(core,B,core_ref,flankB_ref)))
print(with(example,retained_odds(core,B,core_mut,flankB_mut)))

# 2. At each pass, flag a library on two-flank interval disagreement,
# or on a discordant core classification corroborated by the Cre marker.
# Keep all iterations so any change in the reference pool is inspectable.
excluded <- documented
for (iteration in 0:7) {
  current <- screen_libraries(d,excluded)
  candidate <- current$flag %in% c("control_not_intact","mutant_not_deleted") |
                 current$verdict=="MISMATCH_corroborated"
  flagged <- union(documented,current$library[candidate])
  cat("Iteration",iteration,"excluded",paste(sort(flagged),collapse=", "),"\n")
  write_precise(current,file.path(out,paste0("round",iteration,".tsv")))
  if (setequal(flagged,excluded)) break
  if (iteration==7L) stop("Unstable Bap1 reference pools ",paste(flagged,collapse=", "))
  excluded <- flagged
}
comparison <- reference_totals(d,excluded)
write_precise(comparison,file.path(out,"reference_counts.tsv"))
print(subset(current,library %in% flagged,
      c(library,core,flank_B,retB,retB_lo,retB_hi,vsMB,class2,atoh1_call,verdict)))

# 3. Halving effective counts tests excess dispersion. The second
# sensitivity puts repeated fragments back, preserving the final exclusions.
adjusted <- sensitivity_counts(d,excluded)
full <- cbind(current,adjusted,excluded_from_reference=d$library %in% excluded)
consistent <- subset(full,verdict=="consistent")
print(with(consistent,table(class2,class2_phi2)))
print(with(full,table(verdict,label)))
write_precise(full,file.path(out,"genotype_chromatin_full.tsv"))
write_precise(cbind(d,retention_by_library(d,excluded,phi=2)),file.path(out,"phi.tsv"))

# 4. The group summary pools all remaining libraries before division.
# Its interval is conditional on the pooled table. It cannot capture
# variation between preparations or resolve each individual mouse.
marks <- pooled_marks(d,excluded)
print(subset(marks,grepl("^ATAC|^H2AK119ub",group)))
write_precise(marks,file.path(out,"mark_levels.tsv"))
cat("Saved historical per-library and per-mark measurements to",out,"\n")
