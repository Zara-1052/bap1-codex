# Rscript verification/external/check_46z_aa.R
# Nine or ten digits by release. Allow 2e-9 absolute for direct vs
# cumulative averages and linear model refits. Check every membership,
# event count, cohort denominator and signed interval endpoint.
source("verification/core/compare.R")
ref <- "../investigations/ring_dna/results"
tables <- "46_ring_dna/tables"
keys <- list(reciprocal_peaks=c("index_r","index_u"),
  paired_effects=c("ring","label","center","mark"),paired_profiles=c("ring","label","mark"),
  paired_signs=c("ring","label","mark"),pilot_coverage=c("index","panel","region","mode"),
  pilot_bs=c("panel","region","mode","group"))
data.table::setDTthreads(1L)
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,if (tag=="pilot_bs") ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- keys[[tag]]
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  discrete <- c(id,"row","chrom","ring_source_row","ub_source_row","n","group","support","raw_both",
       "distance","nonoverlap","n_ref","chromosomes","median_distance","pos","neg","below","above",
       "below_both","above_both","loci","used","sites",grep("_(u|r)$",names(x),value=TRUE))
  fields <- setdiff(names(y),discrete)
  for (name in intersect(fields,c("adult","adult_lo","adult_hi","adult_chr_lo","adult_chr_hi",
                                    "pilot","pilot_lower","pilot_upper","evoC_lower","evoC_upper"))) {
    x[[paste0(name,"_sign")]] <- sign(x[[name]])
    y[[paste0(name,"_sign")]] <- sign(y[[name]])
  }
  ev[[tag]] <- compare_tables(x,y,tag,id,fields,atol=2e-9,rtol=if (startsWith(tag,"paired")) 5.1e-10 else 5.01e-9)
}
save_comparison(do.call(rbind,ev),"verification/external/46z_aa.tsv")
