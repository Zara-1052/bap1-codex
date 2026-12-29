# From research/R run   Rscript verification/rna/check_10f.R
# Compare all 46 fits by gene and independently check both zero and bounded
# threshold calls. Use the original review's scratch results as reference only.
source("verification/rna/check_table.R")
out <- "10_rna/equal_samples"
original <- "../reviews/final/rna"
original_fits <- "/data2/codex/work/scratch/review_rna"
checks <- lapply(c("common_counts.tsv","equal_n.tsv"), function(file) {
  compare_sheet(file.path(out,file), file.path(original,file), file)
})
files <- list.files(file.path(out,"fits"), pattern = "[.]tsv[.]gz$")
stopifnot(length(files) == 46L, setequal(files, list.files(original_fits, pattern = "[.]tsv[.]gz$")))
for (file in files) {
  cat(file,"\n")
  current <- file.path(out,"fits",file)
  previous <- file.path(original_fits,file)
  checks[[length(checks)+1L]] <- compare_sheet(current, previous, file, key = "gene_id",
    atol = 1e-9, rtol = 1e-10, hits = c("q","bounded_q"), signed = "logFC")
  x <- read.delim(current)
  y <- read.delim(previous)
  y <- y[match(x$gene_id,y$gene_id), ]
  stopifnot(identical(abs(x$logFC) > log2(1.5), abs(y$logFC) > log2(1.5)))
}
for (stage in c("early","adult")) for (model in c("adjusted","unadjusted")) {
  name <- paste0(stage,"_",model,"_full.tsv")
  x <- read.delim(file.path(out,name))
  suffix <- if (stage == "early") "p12_all_import" else "adult"
  y <- read.delim(paste0("../investigations/rna/tables/salmon_",suffix,"_",model,"_genes.tsv"))
  y <- y[y$in_model,names(x)]
  checks[[length(checks)+1L]] <- compare_sheet(x,y,name,key = "gene_id",atol = 1e-9,rtol = 1e-10)
}
write_checks(do.call(rbind,checks),"verification/rna/10f.tsv")
