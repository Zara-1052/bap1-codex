# 63_chromatin_identity/section_63o3_ring_null.R
# How often do unrelated loci give the same post hoc RING1B contrast?
# Unit    One random locus for two groups of mutant-labeled libraries.
# Inputs  63n RING1B core and flank-B counts and 63m paired Bap1 counts.
# Outputs 63_chromatin_identity/null/{ring1b_tests.tsv,ring1b_by_locus.tsv.gz}.
# From research/R run   Rscript 63_chromatin_identity/section_63o3_ring_null.R

source("shared/precision.R")
source("63_chromatin_identity/null_counts.R")
source("63_chromatin_identity/fisher_comparisons.R")
out <- "63_chromatin_identity/null"
d <- read.delim(file.path(out,"ring1b_null.tsv.gz"))
paired <- read.delim("63_chromatin_identity/tables/paired_counts.tsv")
data.table::setDTthreads(1L)
core <- null_matrix(d,"core")
flank <- null_matrix(d,"flankB")
query <- paste0("RING1B_260810_i",c(2,4),"_mut")
refs <- list(i6="RING1B_260810_i6_mut",i6_i10=c("RING1B_260810_i6_mut","RING1B_260430_i10_mut"))

# 1. Test the three 260810 libraries on their own. Adding i10
# incorporates another run. These splits were chosen after inspection.
a <- rowSums(core[,query])
b <- rowSums(flank[,query])
target <- locus_pair(paired,query,"ns","B")
reports <- rows <- list()
for (name in names(refs)) {
  ref <- locus_pair(paired,refs[[name]],"ns","B")
  c <- rowSums(core[,refs[[name]],drop=FALSE])
  e <- rowSums(flank[,refs[[name]],drop=FALSE])
  observed <- unname((target[1]/target[2])/(ref[1]/ref[2]))
  observed_p <- greater_probability(target[1],target[2],ref[1],ref[2])
  # The historical comparison smooths only null odds. Keep the
  # alternative with the same pseudocount for the observed data.
  observed_smooth <- smoothed_ratio(target[1],target[2],ref[1],ref[2])
  odds <- smoothed_ratio(a,b,c,e)
  p <- greater_probability(a,b,c,e)

  # 2. Separate the bounded count match from the one-sided floor.
  keep <- list(matched=a+b>=15 & a+b<=45 & c+e>=20 & c+e<=80,
               minimum=a+b>=15 & c+e>=20)
  rows[[name]] <- data.frame(reference=name,locus=as.integer(rownames(core)),a,b,c,e,odds,p,
                              matched=keep$matched,minimum=keep$minimum,row.names=NULL)
  for (criterion in names(keep)) {
    use <- keep[[criterion]]
    reports[[paste(name,criterion)]] <- data.frame(reference=name,criterion,n=sum(use),
      observed=observed,observed_p=observed_p,
      n_or=sum(odds[use]>=observed),n_p=sum(p[use]<=observed_p),
      frac_or=mean(odds[use]>=observed),frac_p=mean(p[use]<=observed_p),
      frac_05=mean(p[use]<=.05),median_or=median(odds[use]),
      observed_smooth=observed_smooth,frac_smooth=mean(odds[use]>=observed_smooth),row.names=NULL)
  }
}
tests <- do.call(rbind,reports)
print(tests)
write_precise(tests,file.path(out,"ring1b_tests.tsv"))
write_precise(do.call(rbind,rows),file.path(out,"ring1b_by_locus.tsv.gz"))
cat("Saved both run definitions and count choices to",out,"\n")
