# Rscript verification/contacts/check_90h.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables/probes"
reg <- file.path(study,"results/rna_kmers")
v <- file.path(study,"verify/results")
checks <- list()
for (f in c("bap1_exons_vM10.tsv","bap1_kmer_map.tsv"))
    checks[[f]] <- check_columns(fread(file.path(out,f)),fread(file.path(reg,f)),f)
for (f in c("bap1_kmers.txt","cre_kmers.txt","cre_probes22.txt","cre_orf.fa")) {
    ref <- if (f %in% c("cre_probes22.txt","cre_orf.fa")) v else reg
    checks[[f]] <- check_columns(data.table(line=readLines(file.path(out,f))),
                                 data.table(line=readLines(file.path(ref,f))),f)
}
write_comparisons(checks,"90h.tsv")
