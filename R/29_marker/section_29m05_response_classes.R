# 29_marker/section_29m05_response_classes.R
# Can measured genomic context account for the apparent enrichment?
# Unit    One reported RefSeq region in one contrast and adjustment.
# Inputs  29m04 regions and symmetric peak recovery, 29a overlap weighting.
# Outputs 29_marker/tables/marker_checked_calls_{support,unsupported,weights}
#         and context balance, exclusions and chromosome draws.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m05_response_classes.R

library(data.table)
setDTthreads(1L)
source("29_marker/marker_balance.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_recovered.tsv.gz"),na.strings="NA")
verified <- fread(file.path(out,"marker_consensus_recovery.tsv"))[chromosomes=="autosomes"]
stopifnot(nrow(verified)==8L,all(verified$missed==0L & verified$extra==0L),
          all(d$reported),!anyDuplicated(d$id))
panels <- c("all","unique_coding")
methods <- c("raw","context","start")

# 29m05.1  Compare gains to the remaining non-significant intervals ----
# Exclude losses from this first comparison. A larger span exposes
# more bases to the peak assay. Balance length and sequence, transcript
# count, coding and strand indicators, annotation multiplicity and
# chromosome. 'start' additionally balances control H3K27me1 signal.
print(d[,.(n=.N,n_unresolved=sum(unresolved>0),median_bp=median(gene_bp)),by=class])
excluded <- d[unresolved>0,.(id,M25_gene,chrom,start,end,class,unresolved,both_unique)]
write_precise(excluded,file.path(out,"unresolved_for_matching.tsv"))
choice <- whole_selection(d,c("gain","other"),"all","context")
print(head(choice$design[,1:12]))
example <- fit_regions(d,choice)
print(example$support)
print(example$balance[feature %in% c("ln_bp","ln_bp_sq","gc","hidden")])
print(example$weights[id %in% d[M25_gene %in% c("Reck","Plxnb1","Elovl2"),id]])

# 29m05.2  Change one arm, the annotation requirement or the match ----
# The first arm receives 1-p and the comparison arm p, where p is the
# fitted probability of belonging to the first arm. Normalize each to
# unit mass. Require effective size >=30 and balance within 1e-5 SD.
fits <- list()
for (arms in response_pairs) for (panel in panels) for (method in methods) {
  selected <- whole_selection(d,arms,panel,method)
  fits[[length(fits)+1L]] <- fit_regions(d,selected)
}
table_set <- balance_tables(fits)
print(table_set$support[,.(first,other,population,method,n_first,n_other,ess_first,ess_other)])
print(table_set$unsupported)
write_precise(table_set$support,file.path(out,"marker_checked_calls_support.tsv"))
write_precise(table_set$unsupported,file.path(out,"marker_checked_calls_unsupported.tsv"))
write_precise(table_set$weights,file.path(out,"marker_checked_calls_weights.tsv.gz"))
write_precise(table_set$balance,file.path(out,"context_balance.tsv"))

# 29m05.3  Preserve the actual resampled chromosome weights ----
# Use one 19-autosome multinomial sample per draw, repeated across
# the measurements to preserve shared regional variation. Each arm is
# renormalized separately. These intervals condition on selected regions.
draws <- chromosome_draws(d$chrom,seed=878839L,draws=3000L)
stopifnot(all(rowSums(draws)==19L))
print(draws[1:3,])
write_precise(as.data.table(draws),file.path(out,"chromosome_draws.tsv.gz"))
cat("Saved",nrow(table_set$weights),"arm weights and observed balance in",out,"\n")
