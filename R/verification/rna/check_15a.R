# From research/R run   Rscript verification/rna/check_15a.R
source("verification/rna/check_table.R")
files <- c("sepp_gene_annotation.tsv.gz","sepp_pseudobulk_samples.tsv","sepp_pseudobulk_counts.tsv.gz",
           "sepp_groups.tsv","sepp_umi.tsv.gz")
checks <- lapply(files,function(file) {
  source <- if (file %in% c("sepp_groups.tsv","sepp_umi.tsv.gz")) "cell_identity" else "perturbation_rna"
  compare_sheet(file.path("15_cell_identity/tables",file),
                file.path("../investigations",source,"results",file),file,atol = 0,rtol = 0)
})
write_checks(do.call(rbind,checks),"verification/rna/15a.tsv")
