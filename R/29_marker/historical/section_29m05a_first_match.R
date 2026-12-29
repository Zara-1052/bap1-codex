# 29_marker/historical/section_29m05a_first_match.R
# Historical only. Why did some comparisons of H3K27me1 losses fail?
# Unit    One tested RefSeq region in the first 150 bp peak comparison.
# Inputs  29m01 consensus audit, 29m03 unmasked peaks and 29m05 class definitions.
# Outputs 29_marker/historical/marker_calls_* and unresolved_support.tsv.
# From research/R in mariner_env run
# Rscript 29_marker/historical/section_29m05a_first_match.R

library(data.table)
setDTthreads(1L)
source("29_marker/marker_balance.R")
out <- "29_marker/historical"
audit <- fread("29_marker/tables/marker_consensus_audit.tsv")
d <- fread("29_marker/tables/marker_harmonized.tsv.gz",na.strings="NA")
panels <- c("all","unique_coding")
methods <- c("raw","context","start")

# 29m05a.1  Identify the first failed prerequisite ----
# The first version demanded two exact H3K27me3 reconstructions before
# testing any event. Neither control nor mutant passed. Its replacement
# used the 150 bp definition for a preliminary comparison in both arms.
adult <- audit[mark=="adult"]
print(adult[,.(group,reported,rebuilt,exact,identical)])
accepted <- adult[identical==TRUE]
cat("First prerequisite met in",nrow(accepted),"of two genotypes\n")
stopifnot(nrow(accepted)<2L)

# 29m05a.2  Restore unresolved bases as a numerical feature ----
# No loss region contains an N. Fitting a term with no shared support
# can produce extreme probabilities or fail convergence. Keep every
# attempted model and its failure reason separately from 29m05.
support <- d[,.(n=.N,unresolved_regions=sum(unresolved>0),
                most_unresolved=max(unresolved)),by=.(class,both_unique)]
print(support)
fits <- list()
for (arms in response_pairs) for (panel in panels) for (method in methods) {
  selection <- whole_selection(d,arms,panel,method,preliminary=TRUE)
  fits[[length(fits)+1L]] <- fit_regions(d,selection)
}
first_match <- balance_tables(fits)
print(first_match$unsupported)
write_precise(support,file.path(out,"unresolved_support.tsv"))
write_precise(first_match$weights,file.path(out,"marker_calls_weights.tsv.gz"))
write_precise(first_match$support,file.path(out,"marker_calls_support.tsv"))
write_precise(first_match$unsupported,file.path(out,"marker_calls_unsupported.tsv"))
write_precise(first_match$balance,file.path(out,"first_balance.tsv"))
cat("Saved",nrow(first_match$support),"supported and",nrow(first_match$unsupported),
    "unsupported fits in",out,"\n")
