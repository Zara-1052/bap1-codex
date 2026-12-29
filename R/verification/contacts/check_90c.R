# Rscript verification/contacts/check_90c.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
new <- function(f) fread(file.path("90_genotype/tables",f))
prior <- function(f) fread(file.path(study,"results",f))
other <- function(f) fread(file.path(study,"verify/results",f))
ids <- c("stage","library")
# Exact for discrete data and both reports at their stated precision.
m <- new("cre_marker_evoc.tsv")
v <- m[,.(stage,library,atoh1_mean=round(atoh1_mean,3),bg_mean=round(bg_mean,3),ratio=round(atoh1_ratio,3))]
m[,atoh1_ratio:=signif(atoh1_ratio,4)]
checks <- list(
    check_columns(new("evoc_loci.tsv"),prior("evoc/evoc_loci.tsv"),"ordered CG matches"),
    check_columns(new("evoc_counts.tsv.gz"),prior("evoc/evoc_counts.tsv.gz"),"all windows",keys=c(ids,"locus")),
    check_columns(new("evoc_sites.tsv.gz")[locus=="Bap1"],other("evoc_bap1_cpg_rows.tsv"),
                  "observed Bap1 rows",keys=c(ids,"window","pos")),
    check_columns(m,prior("cre_marker/cre_marker_evoc.tsv"),"Atoh1 coverage",keys=ids),
    check_columns(v,other("evoc_atoh1_verify.tsv"),"second Atoh1 read",keys=ids))
write_comparisons(checks,"90c.tsv")
