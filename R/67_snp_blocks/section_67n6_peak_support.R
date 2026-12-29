# 67_snp_blocks/section_67n6_peak_support.R
# Do the four ATAC depth strata account for the reads outside the Cre insertion?
# Unit    A mutant library and a stratum defined by depth in the other 11 libraries.
# Inputs  67p2 k6 regional sums, insertion split and 24 peak-stratum summaries.
# Outputs 67_snp_blocks/tables/{atac_strata_counts,atac_region_totals,atac_strata_ranges}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67n6_peak_support.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
root <- "../reviews/opus_audit/snp_blocks/verify/results"
strata <- read.delim(file.path(root,"atacmut1_peak_strata.tsv"))
windows <- read.delim("67_snp_blocks/regional/k6/window_calls.tsv.gz")
split49 <- read.delim(file.path(root,"k6/window49_detail.tsv"))
mutants <- paste0("ATACmut",1:6)
data.table::setDTthreads(1L)

# 1. Include [48,69) Mb but remove [49.66,49.835). Window 49
# requires both surviving pieces. No qualifying observations are
# present in the proximal piece in this k6 release.
w <- subset(windows,lib %in% mutants & chrom=="chr8" & mb>=48 & mb<69 & mb!=49,
            select=c(lib,nalt,n))
kept <- subset(split49,lib %in% mutants & segment %in% c("49.00-49.66","49.835-50.00"))
print(kept)
parts <- data.frame(lib=kept$lib,nalt=kept$alt,n=kept$reads)
pooled <- aggregate(cbind(nalt,n)~lib,rbind(w,parts),sum)
print(pooled)
write_precise(pooled,file.path(out,"atac_region_totals.tsv"))

# 2. Infer uncapped allele counts that are compatible with the
# released fractions. For k classical strains among eleven, the
# denominator of the level is sum(depth*k)/22. Keep all possible
# integer sums that round to the displayed ratio.
constraints <- function(n,f,r) {
  choices <- 0:n
  good <- choices[as.numeric(sprintf("%.4g",choices/n))==f]
  if (length(good)!=1L) stop("ALT count ambiguous for depth ",n)
  # Narrow the search with the displayed precision before checking
  # the endpoints explicitly. k ranges from six to eleven.
  step <- 10^(floor(log10(r))-3)
  lo <- max(6*n,floor(22*good/(r+.5*step))-1)
  hi <- min(11*n,ceiling(22*good/(r-.5*step))+1)
  k_depth <- seq.int(lo,hi)
  feasible <- k_depth[as.numeric(sprintf("%.4g",22*good/k_depth))==r]
  if (!length(feasible)) stop("No compatible weighted depth for ",r)
  data.frame(alt=good,solutions=length(feasible),min_k_depth=min(feasible),max_k_depth=max(feasible))
}
bounds <- do.call(rbind,Map(constraints,strata$reads,strata$alt_frac,strata$level_vs_het))
evidence <- cbind(strata,bounds)
print(subset(evidence,lib=="ATACmut1"))
write_precise(evidence,file.path(out,"atac_strata_counts.tsv"))

# 3. The capped and raw estimates use the same stratum assignments.
# Preserve both. The cap of 20 was added after inspecting the data.
# These summaries cannot show which sites were in the top stratum.
others <- subset(evidence,lib!="ATACmut1")
ranges <- do.call(rbind,lapply(c("all",unique(others$stratum)),function(s) {
  d <- others[s=="all" | others$stratum==s,]
  data.frame(stratum=s,min_raw=min(d$level_vs_het),max_raw=max(d$level_vs_het),
             min_capped=min(d$level_vs_het_capped20),max_capped=max(d$level_vs_het_capped20))
}))
print(ranges)
write_precise(ranges,file.path(out,"atac_strata_ranges.tsv"))
cat("Saved the pooled check and conditional assignments in",out,"\n")
