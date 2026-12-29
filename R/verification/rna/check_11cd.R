# From research/R run   Rscript verification/rna/check_11cd.R
source("verification/rna/check_table.R")
sheets <- c("adult_workbook_te_library_matches", "adult_workbook_salmon_library_matches",
            "p12_workbook_salmon_library_matches","public_salmon_rna_sex_checks",
            as.vector(outer(c("adult_workbook_te","adult_workbook_salmon","p12_workbook_salmon"),
                            c("_ctrl_fingerprint_correlations","_mut_fingerprint_correlations"),paste0)),
            "p12_sorted_depth_correspondence_clue","p12_mutant_depth_assignment_heuristic",
            "workbook_sex_rna_checks","p12_sex_constrained_depth_assignments",
            paste0("public_salmon_qc_", c(3:10,12,16,19,23), "_libraries"),
            paste0("p12_partial_fingerprint_", c(3,5:10), "_libraries"))
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  cat(name,"\n")
  key <- if (startsWith(name,"p12_partial_fingerprint")) c("group","historical_assignment") else NULL
  compare_sheet(file.path("11_workbooks/tables",file), file.path("../investigations/rna/tables",file),
                name, key = key)
}))
write_checks(checks, "verification/rna/11cd.tsv")
