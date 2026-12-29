# 63_chromatin_identity/section_63i3_preliminary.R
# Historical only. What changed between the early 245-library screens?
# Unit    One library before adding the three 260812 comparisons.
# Inputs  63h observations and earlier reference choices in the December 19 logs.
# Outputs 63_chromatin_identity/historical/prelim{1,2,3}.tsv and pooled summaries.
# From research/R run   Rscript 63_chromatin_identity/section_63i3_preliminary.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
out <- "63_chromatin_identity/historical"
d <- read.delim("63_chromatin_identity/tables/observations.tsv")
d <- subset(d,stage!="unknown")
data.table::setDTthreads(1L)

# 1. The first screen removed threshold-flagged controls only.
# It preceded the rule using the second, mutant reference.
excluded <- character()
for (iteration in 0:7) {
  cur <- cbind(d,retention_by_library(d,excluded))
  cur$flag <- threshold_flag(cur)
  next_set <- cur$library[cur$flag %in% "control_not_intact"]
  cat("Iteration",iteration,"flagged controls",next_set,"\n")
  if (setequal(excluded,next_set)) break
  if (iteration==7L) stop("No fixed control set")
  excluded <- next_set
}
fields <- c("library","group","label","core","flank_B","retA","retB","retB_lo","retB_hi",
            "stateA","stateB","flag")
first <- cbind(cur[fields],cre_by_group(d,excluded,same_batch=FALSE))
write_precise(first,file.path(out,"prelim1.tsv"))
write_precise(pooled_marks(d,excluded),file.path(out,"prelim1_marks.tsv"))

# 2. Add a second reference, restrict marker comparisons to the same
# batch where possible and keep the same excluded controls.
second <- cbind(cur,cre_by_group(d,excluded))
write_precise(second,file.path(out,"prelim2.tsv"))
write_precise(pooled_marks(d,excluded),file.path(out,"prelim2_marks.tsv"))

# 3. The next pass used the broader exclusion rule from 63i.
# Libraries of unknown tissue form their own groups. Their absence
# cannot change the other estimates or marker classifications.
third <- read.delim(file.path(out,"genotype_chromatin_full.tsv"))
third <- subset(third,stage!="unknown")
stopifnot(identical(third$library,d$library))
write_precise(third,file.path(out,"prelim3.tsv"))
# The third log still pooled six ATAC mutants. Its control references
# exclude flagged controls, but mutant-side removal appeared later.
control_exclusions <- third$library[third$excluded_from_reference & third$label=="ctrl"]
write_precise(pooled_marks(d,control_exclusions),file.path(out,"prelim3_marks.tsv"))
print(table(first$atoh1_call,second$atoh1_call,useNA="ifany"))
print(table(second$class2,third$class2,useNA="ifany"))
cat("Saved three historical panels in",out,"\n")
