# From research/R run   Rscript verification/rna/check_37_connection.R
# Identical R outputs show the downstream results retain the same inputs.
before <- "verification/rna/iterations/37_supplied"
sha <- function(file) digest::digest(file = file,algo = "sha256")
files <- c("external_coverage.tsv.gz","external_signal.tsv.gz","gene_identity.tsv.gz","genes.tsv.gz","pc1.tsv.gz",
           "retained_alignments.tsv","sample_manifest.tsv","sample_manifest_background.tsv")
paths <- file.path(rep(c("19_long_genes/tables","16_external_rna/tables"),c(5,3)),files)
comparison <- data.frame(file = paths,
         supplied = vapply(file.path(before,files),sha,character(1),USE.NAMES = FALSE),
         connected = vapply(paths,sha,character(1),USE.NAMES = FALSE))
write.table(comparison,"verification/rna/37_connection.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
stopifnot(all(comparison$supplied == comparison$connected))
cat("All eight outputs unchanged with the 37a–b inventory, loci and external track keys\n")
