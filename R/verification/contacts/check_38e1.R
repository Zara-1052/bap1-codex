# Rscript verification/contacts/check_38e1.R
# Sample, path, file identity, counts and total assignments exact. For the
# 13-significant-digit archived correlation allow absolute 5e-13.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables"
ref <- "../investigations/gene_contacts/results"
checks <- list()
for (file in c("rna_counts_qc.tsv", "rna_bams.tsv")) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(ref, file))
    checks[[file]] <- check_columns(a, b, file, exact = setdiff(names(b), "log1p_r"), tolerance = 5e-13)
}
write_comparisons(checks, "38e1_rebin.tsv")
