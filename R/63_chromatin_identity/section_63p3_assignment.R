# 63_chromatin_identity/section_63p3_assignment.R
# Does testing the two suspect libraries against the apparent mark change their Bap1 state?
# Unit    One library and flank under recorded and apparent antibody identity.
# Inputs  63i2 controls and exclusions, chr19 and chr11 classifications from 63p.
# Outputs 63_chromatin_identity/profiles/{swap_retention,assignment_evidence,sex_by_replicate}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63p3_assignment.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/cre_evidence.R")
out <- "63_chromatin_identity/profiles"
first <- read.delim(file.path(out,"identity_corr.tsv"))
second <- read.delim(file.path(out,"transcript_profiles.tsv"))
full <- read.delim("63_chromatin_identity/corrected/genotype_chromatin_full.tsv")
d <- read.delim("63_chromatin_identity/tables/observations.tsv")
panel <- subset(full,stage=="P12" & startsWith(mark,"H2AZ"))
data.table::setDTthreads(1L)
stopifnot(identical(panel$library,first$library),identical(first$library,second$library))

# 1. A promoter-heavy locus suggested a possible exchange. Require
# concordant alternate identities from both independent chromosomes.
evidence <- data.frame(panel[c("library","mark","label","rep","sex_metric","sex_call_data")],
                       promoter_share=panel$prom/panel$flank_A,chr19=first$best,chr11=second$best)
suspects <- subset(evidence,mark!=chr19 & chr19==chr11)
print(subset(evidence,mark!=chr19 | mark!=chr11))
stopifnot(nrow(suspects)==2L,setequal(suspects$mark,suspects$chr19))
write_precise(evidence,file.path(out,"assignment_evidence.tsv"))

# 2. Keep the library's own core fragments. Replace only its same-mark
# reference by the four corresponding controls of the apparent mark.
tests <- list()
for (i in seq_len(nrow(suspects))) {
  id <- suspects$library[i]
  apparent <- suspects$chr19[i]
  library <- panel[panel$library==id,]
  ref <- subset(panel,mark==apparent & label=="ctrl")
  stopifnot(nrow(ref)==4L)
  for (flank in c("A","B")) {
    n <- library[[paste0("flank_",flank)]]
    N <- sum(ref[[paste0("flank_",flank)]])
    fit <- retained_odds(library$core,n,sum(ref$core),N)
    tests[[length(tests)+1L]] <- data.frame(library=id,apparent_mark=apparent,
      flank=flank,core=library$core,flank_n=n,ref_core=sum(ref$core),ref_flank=N,
      retention=fit[1],lo=fit[2],hi=fit[3],row.names=NULL)
  }
}
swapped <- do.call(rbind,tests)
print(swapped)
write_precise(swapped,file.path(out,"swap_retention.tsv"))

# 3. Recalculate every affected library with exchanged or omitted
# antibody assignments. A reciprocal assignment need not restore an
# animal match, because the replicate numbers are unverified.
original <- d[d$library %in% panel$library,]
source_calls <- list()
for (version in c("recorded","exchange","exclude")) {
  arm <- original
  altered <- match(suspects$library,arm$library)
  if (version=="exclude") arm <- arm[-altered,]
  if (version=="exchange") arm$mark[altered] <- suspects$chr19
  arm$group <- paste(arm$mark,arm$stage,"counts",sep="|")
  ref_ids <- intersect(arm$library,full$library[full$excluded_from_reference])
  outcome <- screen_libraries(arm,ref_ids)
  source_calls[[version]] <- data.frame(version,outcome)
}
all_calls <- do.call(rbind,source_calls)
write_precise(all_calls,file.path(out,"antibody_sensitivities.tsv"))
sex <- aggregate(sex_call_data~mark+label,data=evidence,
                 FUN=function(x) paste(x,collapse=","))
print(sex)
write_precise(sex,file.path(out,"sex_by_replicate.tsv"))
print(with(all_calls,table(version,verdict)))
cat("Saved antibody checks to",out,". See 19q for consequences in long genes.\n")
