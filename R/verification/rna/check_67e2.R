# From research/R   Rscript verification/rna/check_67e2.R
source("verification/rna/snp_checks.R")
lanes <- read67("subsample_lanes.tsv")
lane_log <- trimws(readLines(file.path(review67,"subsampled_flowcell_lanes.tsv")))
stopifnot(identical(lane_log,paste(lanes$lib,lanes$examples,sep="\t")))
order <- readLines(file.path(audit,"verify/logs/sort_sub.log"))
prior <- sub("^[^ ]+ ","",grep(" sorted [0-9]+$",order,value=TRUE))
stopifnot(identical(prior,paste(lanes$lib,"sorted",lanes$records)))
bases <- read67("position_pileups.tsv")
stopifnot(nrow(bases)==62L*7L,!anyDuplicated(bases[c("lib","pos1")]))
# The reference allele is determined by the full FASTA. Without
# the VCF an observed non-reference base does not itself prove ALT.
pooled <- aggregate(cbind(A,C,G,T)~pos1+ref_base,bases,sum)
pooled$observed <- apply(pooled[c("A","C","G","T")],1,function(x) paste(names(x)[x>0],collapse=","))
print(pooled)
write_precise(pooled,"verification/rna/67e2_bases.tsv")
totals <- read67("site_position_totals.tsv")
results <- list()
for (version in c("k6","s11")) {
  ref <- read.delim(file.path(review67,version,"b6nj_chr14.tsv"),skip=3,header=FALSE)
  old <- do.call(rbind,lapply(seq_along(c("ctrl","mut","wt_development")),function(k) {
    data.frame(pos1=ref[[1]],genotype=c("ctrl","mut","wt_development")[k],
               non_reference=ref[[1+k]],ref=ref[[4+k]])
  }))
  results[[version]] <- compare_sheet(totals,old,version,key=c("genotype","pos1"),atol=0,rtol=0)
}
write_checks(do.call(rbind,results),"verification/rna/67e2.tsv")
