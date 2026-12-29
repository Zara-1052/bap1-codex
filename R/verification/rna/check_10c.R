# From research/R run   Rscript verification/rna/check_10c.R
source("verification/rna/check_table.R")
sheets <- c("public_salmon_qc", "public_salmon_mapping_condition_summary")
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path("10_rna/tables", file), file.path("../investigations/rna/tables", file),
                name, exact = c("accession","n_transcripts","processed_pairs","mapped_pairs",
                                "archive_read_pairs","quant_sf_sha256"))
}))
write_checks(checks, "verification/rna/10c.tsv")
