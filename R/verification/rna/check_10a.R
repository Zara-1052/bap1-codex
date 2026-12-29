# From research/R run   Rscript verification/rna/check_10a.R
source("verification/rna/check_table.R")
sheets <- c("gencode_vM10_genes_bed_coordinates", "gencode_vM10_transcript_gene",
            "public_original_fastqs", "public_rnaseq_samples", "public_rnaseq_biology")
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path("10_rna/tables", file), file.path("../investigations/rna/tables", file),
                name, atol = 0, rtol = 0)
}))
write_checks(checks, "verification/rna/10a.tsv")
