# From research/R run   Rscript verification/rna/check_16b.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna"
checks <- lapply(c("coverage_gene_annotation.tsv.gz","coverage_intervals.tsv.gz"),function(file) {
  compare_sheet(file.path(out,"tables",file),file.path(ref,file),file,atol = 0,rtol = 0)
})
paths <- list.files(file.path(out,"body_annotation"))
hash <- function(root) vapply(file.path(root,"body_annotation",paths),
                               function(f) digest::digest(file = f,algo = "sha256"),
                               character(1),USE.NAMES = FALSE)
audit <- data.frame(paths,new = hash(out),archive = hash(ref))
write.table(audit,"verification/rna/16b_annotation.tsv",row.names = FALSE,quote = FALSE,sep = "\t")
print(audit)
stopifnot(length(paths) == 4L,identical(audit$new,audit$archive))
write_checks(do.call(rbind,checks),"verification/rna/16b.tsv")
