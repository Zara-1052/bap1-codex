# From research/R run   Rscript verification/rna/check_14b.R
source("verification/rna/check_table.R")
sheets <- c("published_transcript_mapping.tsv.gz", "published_transcript_crosswalk.tsv.gz",
            "published_transcript_crosswalk_parent_id.tsv.gz", "published_transcript_discrepancies.tsv",
            paste0("published_gene_sets", c("","_verified","_strict","_parent_id"), ".tsv"))
checks <- do.call(rbind, lapply(sheets, function(file) {
  compare_sheet(file.path("14_perturbations/tables", file),
                file.path("../investigations/perturbation_rna/results", file), file,
                exact = c("source_row","m11_start","m11_end","paper_start","paper_end"),
                signed = c("effect","published_effect"))
}))
write_checks(checks, "verification/rna/14b.tsv")
