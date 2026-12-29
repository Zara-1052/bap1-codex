# Rscript verification/contacts/check_90b.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
ids <- c("stage","library")
batches <- fread(file.path(out,"batch_link.tsv"))
profiles <- fread(file.path(out,"hic_check.tsv"))
marker <- fread(file.path(out,"cre_marker_hic.tsv"))
# Four decimals in the verifier, four significant digits in the marker
# report. Test the actual printed precision and compare all counts exactly.
profiles[,c("cis_retention","trans_retention"):=list(round(cis_retention,4),round(trans_retention,4))]
for (v in c("atoh1_ends_per_kb","bg_ends_per_kb","atoh1_ratio")) set(marker,j=v,value=signif(marker[[v]],4))
checks <- list(check_columns(batches,fread(file.path(study,"results/hic/batch_link.tsv")),
                   "matched batches",keys=c("source","genotype")),
               check_columns(profiles,fread(file.path(study,"verify/results/hic_check.tsv")),
                   "cis and trans proxies",keys=ids),
               check_columns(marker,fread(file.path(study,"results/cre_marker/cre_marker_hic.tsv")),
                   "local and trans markers",keys=ids))
write_comparisons(checks,"90b.tsv")
