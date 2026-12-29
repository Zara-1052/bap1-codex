# Rscript verification/contacts/check_90d.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
counts <- fread(file.path(out,"em_deep_counts.tsv.gz"))
prior <- function(f) fread(file.path(study,"results/em_wgbs",f))
# Compare the independent verifier's reported four decimal places. All
# assigned feature and coverage counts, including zeroes, are discrete.
b <- counts[locus=="Bap1",.(pool=library,core,flank,core_rows,flank_rows,ctrl=condition=="control")]
b[,retention:=round((core/flank)/((sum(core[ctrl])-ctrl*core)/(sum(flank[ctrl])-ctrl*flank)),4)]
checks <- list(check_columns(fread(file.path(out,"em_bap1_features.tsv")),prior("em_bap1_features.tsv"),
                      "feature-level coverage",keys=c("gene_name","chr","start","end")),
               check_columns(counts,prior("em_deep_counts.tsv.gz"),"random placement and counts",
                      keys=c("locus","library")),
               check_columns(b,fread(file.path(study,"verify/results/em_recount.tsv")),
                      "independent recount",keys="pool"))
write_comparisons(checks,"90d.tsv")
