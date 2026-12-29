# From research/R run   Rscript verification/rna/check_15i.R
source("verification/rna/check_table.R")
files <- c("promoter_context.tsv.gz","locus_effects.tsv","locus_libraries.tsv.gz","locus_dna.tsv.gz",
           "dna_interactions.tsv","locus_diffbind.tsv","sorted_promoters.tsv")
checks <- lapply(files,function(file) {
  cat(file,"\n")
  key <- if (file == "promoter_context.tsv.gz") "ensembl" else NULL
  compare_sheet(file.path("15_cell_identity/tables",file),file.path("../investigations/cell_identity/results",file),
                file,key = key,atol = 1e-12,rtol = 5.01e-10,signed = "delta",hits = c("p","p_perm","FDR"))
})
write_checks(do.call(rbind,checks),"verification/rna/15i.tsv")
