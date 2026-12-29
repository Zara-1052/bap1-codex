# Rscript verification/contacts/check_66t1.R
# Require identical retained symbols, IDs, positions, classifications
# and six-place signal summaries from all matched genes. Use read.delim
# on both releases to preserve the same decimal decoder.
source("verification/contacts/compare.R")
prior <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream"
expected <- read.delim(file.path(prior,"data/k119ub_gene_signal.tsv"))
actual <- read.delim("66_noncg/tables/legacy86/gene_ub.tsv.gz")
write_comparisons(list(check_columns(actual,expected,"complete gene matrix")),"66t1.tsv")
