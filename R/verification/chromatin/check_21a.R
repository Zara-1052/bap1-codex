# Rscript verification/chromatin/check_21a.R from research/R
# Exact bin counts, identities and ranks. A 5e-11 tolerance accommodates
# different orders of double-precision centering and dot products.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations"
compare_tables("21a_identity", file.path(out,"bam_matches.tsv"), file.path(ref,"variant/results/bam_matches.tsv"),
               c("chrom","bam","track"), "cor", 5e-11)
compare_tables("21a_splits", file.path(out,"splits.tsv"), file.path(ref,"asymmetry/results/splits.tsv"), "track")
compare_tables("21a_number_splits", file.path(out,"historical/splits.tsv"),
               file.path(ref,"asymmetry/results/number_splits/splits.tsv"), "track")
