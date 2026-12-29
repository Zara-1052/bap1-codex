# From research/R after replay_67_boundaries.py   Rscript verification/rna/check_67p_boundary.R
source("verification/rna/snp_checks.R")
root <- "67_snp_blocks/regional"
replay <- "verification/rna/iterations/67_boundaries"
checks <- list()

# Reconstruct every binary assignment separately from the original
# BED and RNA tables. Handle two rows sharing a locus without collapsing.
x <- read67("region_membership.tsv.gz",root)
x$gene_symbol <- ifelse(x$assay=="adult_H2AK119ub",NA_character_,x$id)
y <- read67("members.tsv.gz",replay)
sort_members <- function(d) {
  i <- with(d,order(assay,chrom,start,end,gene_symbol,positive,method="radix"))
  d[i,names(y)]
}
checks$membership <- compare_sheet(sort_members(x),sort_members(y),"all interval members",atol=0,rtol=0)
a <- read67("adult_local_genes.tsv",root)
b <- read67("local.tsv",replay)
checks$gene <- compare_sheet(a[names(b)],b,"local adult identity",key=c("model","gene_id"),
                             atol=1e-12,rtol=1e-12)
z <- read67("region_results.tsv",root)
est <- read67("results.tsv",replay)
checks$tests <- compare_sheet(z,est,"interval tests",key=c("assay","rule"),
                              atol=1e-9,rtol=1e-9,hits="p")
trials <- read67("adult_boundary_tests.tsv",root)
other <- read67("alternatives.tsv",replay)
checks$adjustment <- compare_sheet(trials,other,"assignment sensitivity",
    key=c("model","assignment","background","rule"),atol=1e-9,rtol=1e-9,hits=c("p","holm_four"))
added <- subset(a,minority_core_midpoint & !initial_core_midpoint)
print(added[c("model","gene_symbol","start","end","positive","minority_core_contained")])
print(subset(trials,rule=="minority_core" & background=="genome"))
write_precise(added,"verification/rna/67p_added_genes.tsv")
write_checks(do.call(rbind,checks),"verification/rna/67p_boundary.tsv")
